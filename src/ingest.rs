//! FASTQ into a store without an aligner and without holding the reads. Pairs are read and placed in batches, sorted in
//! runs on disk, and merged while the store is written, so memory does not grow with the number or size of the samples.
use crate::{bam::*, convert::*, map::Index, store::*};
use rayon::prelude::*;
use std::{
    cmp::Reverse,
    collections::{BinaryHeap, VecDeque},
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

/// Bytes per compressed block of a run. One block of every run is in memory while the store is written.
const BLOCK: usize = 1 << 16;

/// Reads of a plain or gzipped FASTQ file, in batches.
struct Fastq {
    path: PathBuf,
    f: Box<dyn BufRead + Send>,
}
/// Text of some reads, and where each line ends.
struct Batch {
    text: Vec<u8>,
    ends: Vec<usize>,
}
impl Fastq {
    fn open(p: &Path) -> Self {
        let fail = |e| -> ! { panic!("{}: {e}", p.display()) };
        let mut f = BufReader::with_capacity(1 << 18, File::open(p).unwrap_or_else(|e| fail(e)));
        let gz = f.fill_buf().unwrap_or_else(|e| fail(e)).starts_with(&[31, 139]);
        let f: Box<dyn BufRead + Send> = if gz {
            Box::new(BufReader::with_capacity(1 << 18, flate2::bufread::MultiGzDecoder::new(f)))
        } else {
            Box::new(f)
        };
        Fastq { path: p.into(), f }
    }
    /// The next `n` reads, fewer at the end of the file.
    fn batch(&mut self, n: usize) -> Batch {
        let mut b = Batch { text: vec![], ends: Vec::with_capacity(4 * n) };
        while b.ends.len() < 4 * n {
            let k = self.f.read_until(b'\n', &mut b.text);
            if k.unwrap_or_else(|e| panic!("{}: {e}", self.path.display())) == 0 {
                break;
            }
            if b.text.last() != Some(&b'\n') {
                b.text.push(b'\n') // the last line may lack its line break
            }
            b.ends.push(b.text.len() - 1)
        }
        assert!(b.ends.len().is_multiple_of(4), "{}: FASTQ must have 4 lines per read", self.path.display());
        b
    }
}
impl Batch {
    fn len(&self) -> usize {
        self.ends.len() / 4
    }
    /// Line `k` of read `i`: name, bases, plus sign, qualities.
    fn line(&self, i: usize, k: usize) -> &[u8] {
        let j = 4 * i + k;
        &self.text[if j == 0 { 0 } else { self.ends[j - 1] + 1 }..self.ends[j]]
    }
}

/// Sorted runs of BAM records of one sample in a temporary file.
pub struct Runs {
    path: PathBuf,
    /// Blocks of each run that are still to be read: offset, compressed and full size.
    blocks: Vec<VecDeque<(u64, usize, usize)>>,
    /// The current block of each run and the place in it.
    now: Vec<(Vec<u8>, usize)>,
    /// The next record of each run; equal positions leave in the order of the runs, which is the order of the FASTQ.
    next: BinaryHeap<Reverse<(Key, usize)>>,
    pub bases: f64,
}
pub type Key = (u32, i32);
pub fn key(r: &[u8]) -> Key {
    (i32at(r, 0) as u32, i32at(r, 4))
}
impl Runs {
    pub fn create(path: PathBuf) -> Self {
        File::create(&path).unwrap_or_else(|e| panic!("cannot write {}: {e}", path.display()));
        Runs { path, blocks: vec![], now: vec![], next: BinaryHeap::new(), bases: 0.0 }
    }
    /// Sort these records and append them as one run.
    pub fn add(&mut self, recs: &mut Vec<Vec<u8>>) {
        if recs.is_empty() {
            return;
        }
        recs.par_sort_by_key(|r| key(r));
        self.bases += recs.iter().map(|r| i32at(r, 16) as f64).sum::<f64>();
        let mut cut = vec![0];
        let mut size = 0;
        for (i, r) in recs.iter().enumerate() {
            size += r.len() + 4;
            if size >= BLOCK || i + 1 == recs.len() {
                cut.push(i + 1);
                size = 0
            }
        }
        let fail = |e| -> ! { panic!("cannot write {}: {e}", self.path.display()) };
        let mut f = File::options().append(true).open(&self.path).unwrap_or_else(|e| fail(e));
        let mut at = f.metadata().unwrap_or_else(|e| fail(e)).len();
        let mut run = VecDeque::new();
        let ranges: Vec<_> = cut.windows(2).map(|w| w[0]..w[1]).collect();
        for part in ranges.chunks(256) {
            let z: Vec<(Vec<u8>, usize)> = part
                .par_iter()
                .map(|r| {
                    let mut b = Vec::with_capacity(BLOCK + 1024);
                    for x in &recs[r.clone()] {
                        b.extend((x.len() as u32).to_le_bytes());
                        b.extend(x)
                    }
                    (zstd::bulk::compress(&b, 1).unwrap(), b.len())
                })
                .collect();
            for (z, n) in z {
                f.write_all(&z).unwrap_or_else(|e| fail(e));
                run.push_back((at, z.len(), n));
                at += z.len() as u64
            }
        }
        self.blocks.push(run);
        recs.clear()
    }
    /// Go back to reading: load the first block of every run.
    pub fn start(mut self) -> Self {
        self.now = vec![(vec![], 0); self.blocks.len()];
        for k in 0..self.blocks.len() {
            self.queue(k)
        }
        self
    }
    /// Put the next record of run k in line.
    fn queue(&mut self, k: usize) {
        if self.now[k].1 == self.now[k].0.len() {
            let Some((at, z, n)) = self.blocks[k].pop_front() else {
                self.now[k] = (vec![], 0);
                return;
            };
            // opened for each block, so that a large cohort does not need a file handle per sample
            let read = || {
                let mut f = File::open(&self.path)?;
                f.seek(SeekFrom::Start(at))?;
                let mut b = vec![0; z];
                f.read_exact(&mut b)?;
                zstd::bulk::decompress(&b, n)
            };
            self.now[k] = (read().unwrap_or_else(|e| panic!("{}: {e}", self.path.display())), 0)
        }
        let (b, at) = &self.now[k];
        self.next.push(Reverse((key(&b[at + 4..]), k)))
    }
    pub fn record(&mut self) -> Option<Vec<u8>> {
        let Reverse((_, k)) = self.next.pop()?;
        let (b, at) = &mut self.now[k];
        let n = i32at(b, *at) as usize;
        let r = b[*at + 4..*at + 4 + n].to_vec();
        *at += 4 + n;
        self.queue(k);
        Some(r)
    }
}

/// Folder for the runs, removed at the end, also after an error.
pub struct Temp(pub PathBuf);
impl Temp {
    pub fn create(out: &Path, o: &Opts) -> Self {
        let name = out.file_name().map_or("store".into(), |n| n.to_string_lossy().to_string());
        let dir = o.temp.clone().unwrap_or_else(|| out.parent().unwrap_or(Path::new("")).into());
        let p = dir.join(format!("{name}.tmp-{}", std::process::id()));
        std::fs::create_dir_all(&p).unwrap_or_else(|e| panic!("cannot write {}: {e}", p.display()));
        Temp(p)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Raw paired FASTQ straight into a store: place each pair by syncmers, sort, encode. No aligner and no BAM on disk.
pub fn ingest(
    pairs: &[(PathBuf, PathBuf)],
    names: &[String],
    to: Target,
    o: &Opts,
) -> (Vec<(String, usize)>, usize, usize) {
    // a file that is missing should not be noticed hours later
    for p in pairs.iter().flat_map(|p| [&p.0, &p.1]) {
        Fastq::open(p);
    }
    let mut rf = to.genome();
    rf.code = vec![]; // not used for placing reads
    let ix = Index::new(&rf);
    rf.seq = vec![]; // the index has its own packed copy
    let refs: Vec<(String, u32)> =
        (0..rf.names.len()).map(|t| (rf.names[t].clone(), (rf.start[t + 1] - rf.start[t]) as u32)).collect();
    let sq: String = refs.iter().map(|r| format!("@SQ\tSN:{}\tLN:{}\n", r.0, r.1)).collect();
    let temp = Temp::create(to.store(), o);
    let n = (o.sort_bytes / 2048).clamp(256, 65536);
    let (mut placed, mut total) = (0, 0);
    let src: Vec<Source> = pairs
        .iter()
        .zip(names)
        .enumerate()
        .map(|(i, ((a, b), name))| {
            let id = name.clone();
            let (mut a, mut b) = (Fastq::open(a), Fastq::open(b));
            let mut read = || {
                let (x, y) = rayon::join(|| a.batch(n), || b.batch(n));
                assert_eq!(x.len(), y.len(), "mates differ in number");
                (x, y)
            };
            let mut runs = Runs::create(temp.0.join(i.to_string()));
            let (mut recs, mut size) = (vec![], 0);
            let mut now = read();
            while now.0.len() > 0 {
                // place one batch while the next is being read
                let (new, next) = rayon::join(
                    || -> Vec<Vec<u8>> {
                        let (x, y) = &now;
                        (0..x.len()).into_par_iter().flat_map_iter(|i| place(&ix, &rf, &id, [x, y], i)).collect()
                    },
                    &mut read,
                );
                now = next;
                total += new.len();
                placed += new.par_iter().filter(|r| u16at(r, 14) & 4 == 0).count();
                size += new.iter().map(|r| r.len() + 40).sum::<usize>(); // 40: what a vector takes besides its content
                recs.extend(new);
                if size >= o.sort_bytes {
                    runs.add(&mut recs);
                    size = 0
                }
            }
            runs.add(&mut recs);
            let header =
                format!("@HD\tVN:1.6\tSO:coordinate\n{sq}@RG\tID:{id}\tSM:{id}\n@PG\tID:seqzarr\tPN:seqzarr\n");
            Source::runs(runs.start(), Path::new(name), header, refs.clone())
        })
        .collect();
    drop(ix); // several GB for a mammal, and encoding loads the genome again
    (run(src, names, to, o), placed, total)
}
/// The BAM code of a base in a FASTQ file: one bit for each of A, C, G and T that it may be.
fn nibble(b: u8) -> u8 {
    let b = if b == b'.' { b'N' } else { b.to_ascii_uppercase() };
    LETTERS[1..]
        .iter()
        .position(|&x| x == b)
        .map_or_else(|| panic!("{:?} in a FASTQ file is not a base", b as char), |i| i as u8 + 1)
}
/// Both BAM records of pair i.
fn place(ix: &Index, rf: &Reference, id: &str, mates: [&Batch; 2], i: usize) -> Vec<Vec<u8>> {
    let read = mates.map(|b| b.line(i, 1).iter().map(|&b| nibble(b)).collect::<Vec<u8>>());
    let s = [0, 1].map(|k| read[k].iter().map(|&x| CODE[x as usize]).collect::<Vec<u8>>());
    let ql = mates.map(|b| b.line(i, 3));
    let nm = mates[0].line(i, 0)[1..].split(|b| *b == b' ').next().unwrap();
    let nm = nm.strip_suffix(b"/1").unwrap_or(nm);
    let h = ix.pair(&s[0], &s[1]);
    let loc: Vec<Option<(i32, i32, Vec<u32>, bool, u8)>> = (0..2)
        .map(|k| {
            h[k].map(|z| {
                let t = z.contig as usize;
                let l = s[k].len() as u32;
                let cg = if z.gap == 0 {
                    vec![l << 4]
                } else if z.gap > 0 {
                    vec![(z.cut as u32) << 4, (z.gap as u32) << 4 | 2, (l - z.cut as u32) << 4]
                } else {
                    let g = -z.gap as u32;
                    vec![(z.cut as u32) << 4, g << 4 | 1, (l - z.cut as u32 - g) << 4]
                };
                let p = (z.pos - rf.start[t]) as i32;
                (t as i32, p, cg, z.rev, z.mapq)
            })
        })
        .collect();
    (0..2)
        .map(|k| {
            let (me, mt) = (&loc[k], &loc[1 - k]);
            let mut fl = 1u16 | if k == 0 { 64 } else { 128 };
            if me.is_none() {
                fl |= 4
            }
            if mt.is_none() {
                fl |= 8
            }
            if me.as_ref().is_some_and(|m| m.3) {
                fl |= 16
            }
            if mt.as_ref().is_some_and(|m| m.3) {
                fl |= 32
            }
            let at = me.as_ref().or(mt.as_ref());
            let mat = mt.as_ref().or(me.as_ref());
            let (t, p) = at.map_or((-1, -1), |a| (a.0, a.1));
            let (t2, p2) = mat.map_or((-1, -1), |a| (a.0, a.1));
            let none = vec![];
            let cg = me.as_ref().map_or(&none, |m| &m.2);
            let tl = if let (Some(a), Some(b)) = (me, mt) {
                if a.0 == b.0 {
                    if a.3 != b.3 {
                        let v = tlen(a.1, &a.2, b.1, &b.2, k == 0);
                        if v.abs() < 1000 {
                            fl |= 2
                        }
                        v
                    } else {
                        tlen(a.1, &a.2, b.1, &b.2, k == 0)
                    }
                } else {
                    0
                }
            } else {
                0
            };
            let rev = fl & 16 != 0;
            let sq: Vec<u8> =
                if rev { read[k].iter().rev().map(|&x| complement(x)).collect() } else { read[k].clone() };
            let mut q: Vec<u8> = ql[k].iter().map(|b| b - 33).collect();
            if rev {
                q.reverse()
            }
            let tg: Vec<u8> = b"RGZ".iter().copied().chain(id.bytes()).chain([0]).collect();
            build(t, p, me.as_ref().map_or(0, |m| m.4), fl, t2, p2, tl, nm, cg, &sq, &q, &tg)
        })
        .collect()
}

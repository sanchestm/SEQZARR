//! Raw BAM records in and out. Records keep their exact bytes, so a round trip can be compared bit for bit.
use rayon::prelude::*;
use std::{io::Write, path::Path};
pub struct Bam {
    pub header: String,
    pub refs: Vec<(String, u32)>,
    pub recs: Vec<Vec<u8>>,
}
fn blocks(f: &[u8]) -> Vec<(usize, usize, usize)> {
    let (mut v, mut i) = (vec![], 0);
    while i + 18 <= f.len() {
        assert!(f[i] == 31 && f[i + 12] == 66 && f[i + 13] == 67, "not BGZF");
        let n = u16at(f, i + 16) as usize + 1;
        let k = i32at(f, i + n - 4) as usize;
        v.push((i + 18, i + n - 8, k));
        i += n
    }
    v
}
pub fn read(p: &Path) -> Bam {
    read_n(p, usize::MAX)
}
/// BGZF blocks are independent, so they inflate in parallel.
pub fn read_n(p: &Path, max: usize) -> Bam {
    let f = std::fs::read(p).unwrap();
    let mut bl = blocks(&f);
    if max < usize::MAX {
        bl.truncate(400)
    }
    let tot = bl.iter().map(|b| b.2).sum();
    let mut d = vec![0u8; tot];
    let mut parts = vec![];
    let mut rest = &mut d[..];
    for b in &bl {
        let (x, y) = rest.split_at_mut(b.2);
        parts.push((*b, x));
        rest = y
    }
    parts.into_par_iter().for_each_init(libdeflater::Decompressor::new, |z, ((a, e, n), o)| {
        if n > 0 {
            z.deflate_decompress(&f[a..e], o).unwrap();
            assert_eq!(libdeflater::crc32(o), u32::from_le_bytes(f[e..e + 4].try_into().unwrap()), "BGZF checksum")
        }
    });
    assert_eq!(&d[..4], b"BAM\x01");
    let u = |i: usize| i32at(&d, i) as usize;
    let n = u(4);
    let mut i = 8 + n;
    let mut h = &d[8..i];
    while h.last() == Some(&0) {
        h = &h[..h.len() - 1]
    }
    let nr = u(i);
    i += 4;
    let refs = (0..nr)
        .map(|_| {
            let n = u(i);
            let s = String::from_utf8(d[i + 4..i + 3 + n].to_vec()).unwrap();
            let l = u(i + 4 + n) as u32;
            i += 8 + n;
            (s, l)
        })
        .collect();
    let mut recs = vec![];
    while i + 4 <= d.len() && recs.len() < max {
        let n = u(i);
        if i + 4 + n > d.len() {
            assert!(max < usize::MAX, "truncated BAM");
            break;
        }
        recs.push(d[i + 4..i + 4 + n].to_vec());
        i += 4 + n
    }
    Bam { header: String::from_utf8(h.to_vec()).unwrap(), refs, recs }
}
pub fn write(p: &Path, b: &Bam) {
    let mut w = Writer::create(p, &b.header, &b.refs);
    w.push(&b.recs);
    w.finish()
}

pub fn i32at(r: &[u8], i: usize) -> i32 {
    i32::from_le_bytes(r[i..i + 4].try_into().unwrap())
}
pub fn u16at(r: &[u8], i: usize) -> u16 {
    u16::from_le_bytes(r[i..i + 2].try_into().unwrap())
}
/// Borrowed view of the fixed fields and variable blocks of one record.
pub struct View<'a> {
    pub tid: i32,
    pub pos: i32,
    pub mapq: u8,
    pub bin: u16,
    pub flag: u16,
    pub mtid: i32,
    pub mpos: i32,
    pub tlen: i32,
    pub name: &'a [u8],
    pub cigar: Vec<u32>,
    pub seq: Vec<u8>,
    pub qual: &'a [u8],
    pub tags: &'a [u8],
}
pub fn view(r: &[u8]) -> View<'_> {
    let ln = r[8] as usize;
    let nc = u16at(r, 12) as usize;
    let ls = i32at(r, 16) as usize;
    let mut o = 32;
    let name = &r[o..o + ln - 1];
    o += ln;
    let cigar = (0..nc).map(|i| i32at(r, o + 4 * i) as u32).collect();
    o += 4 * nc;
    let seq = (0..ls).map(|i| if i & 1 == 0 { r[o + i / 2] >> 4 } else { r[o + i / 2] & 15 }).collect();
    o += ls.div_ceil(2);
    View {
        tid: i32at(r, 0),
        pos: i32at(r, 4),
        mapq: r[9],
        bin: u16at(r, 10),
        flag: u16at(r, 14),
        mtid: i32at(r, 20),
        mpos: i32at(r, 24),
        tlen: i32at(r, 28),
        name,
        cigar,
        seq,
        qual: &r[o..o + ls],
        tags: &r[o + ls..],
    }
}
#[allow(clippy::too_many_arguments)]
pub fn build(
    tid: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    mtid: i32,
    mpos: i32,
    tlen: i32,
    name: &[u8],
    cigar: &[u32],
    seq: &[u8],
    qual: &[u8],
    tags: &[u8],
) -> Vec<u8> {
    let mut o = Vec::with_capacity(64 + name.len() + seq.len() * 3 / 2 + tags.len());
    o.extend(tid.to_le_bytes());
    o.extend(pos.to_le_bytes());
    o.push(name.len() as u8 + 1);
    o.push(mapq);
    o.extend(bin(pos, cigar, flag).to_le_bytes());
    o.extend((cigar.len() as u16).to_le_bytes());
    o.extend(flag.to_le_bytes());
    o.extend((seq.len() as u32).to_le_bytes());
    o.extend(mtid.to_le_bytes());
    o.extend(mpos.to_le_bytes());
    o.extend(tlen.to_le_bytes());
    o.extend(name);
    o.push(0);
    for c in cigar {
        o.extend(c.to_le_bytes())
    }
    for p in seq.chunks(2) {
        o.push(p[0] << 4 | p.get(1).copied().unwrap_or(0))
    }
    o.extend(qual);
    o.extend(tags);
    o
}
pub fn ref_span(c: &[u32]) -> i32 {
    c.iter().filter(|&&x| matches!(x & 15, 0 | 2 | 3 | 7 | 8)).map(|&x| (x >> 4) as i32).sum()
}
pub fn bin(pos: i32, c: &[u32], flag: u16) -> u16 {
    let e = pos + if flag & 4 != 0 { 1 } else { ref_span(c).max(1) } - 1;
    let b = pos;
    for (s, o) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if b >> s == e >> s {
            return (o + (b >> s)) as u16;
        }
    }
    0
}
/// Split the tag block into (tag+type, value bytes).
pub fn tags(mut t: &[u8]) -> Vec<([u8; 3], &[u8])> {
    let mut o = vec![];
    while t.len() >= 3 {
        let k = [t[0], t[1], t[2]];
        t = &t[3..];
        let n = match k[2] {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => t.iter().position(|&x| x == 0).unwrap() + 1,
            b'B' => {
                let w = match t[0] {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                5 + w * i32at(t, 1) as usize
            }
            x => panic!("tag type {x}"),
        };
        o.push((k, &t[..n]));
        t = &t[n..]
    }
    o
}

/// Coordinate-sorted BAM read one block at a time, so memory does not grow with file size.
pub struct Stream {
    f: Box<dyn std::io::Read + Send>,
    z: libdeflater::Decompressor,
    buf: Vec<u8>,
    at: usize,
    /// Blocks to inflate at once: more than one pays off when there are more cores than files.
    pub batch: usize,
    pub bytes: u64,
    pub header: String,
    pub refs: Vec<(String, u32)>,
}
impl Stream {
    pub fn open(p: &Path) -> Self {
        let link = p.to_string_lossy();
        let (f, bytes): (Box<dyn std::io::Read + Send>, u64) = if crate::remote::is_link(&link) {
            let (t, n) = crate::remote::Tail::open(&link).unwrap_or_else(|e| panic!("{e}"));
            (Box::new(std::io::BufReader::with_capacity(1 << 18, t)), n)
        } else {
            let f = std::fs::File::open(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
            let n = f.metadata().unwrap().len();
            (Box::new(std::io::BufReader::with_capacity(1 << 18, f)), n)
        };
        let mut s = Stream {
            f,
            z: libdeflater::Decompressor::new(),
            buf: vec![],
            at: 0,
            batch: 1,
            bytes,
            header: String::new(),
            refs: vec![],
        };
        assert!(s.need(12) && &s.buf[..4] == b"BAM\x01", "{} is not a BAM file", p.display());
        let n = i32at(&s.buf, 4) as usize;
        s.need(12 + n);
        let mut h = &s.buf[8..8 + n];
        while h.last() == Some(&0) {
            h = &h[..h.len() - 1]
        }
        s.header = String::from_utf8(h.to_vec()).unwrap();
        s.at = 8 + n;
        let nr = s.int();
        for _ in 0..nr {
            let n = s.int() as usize;
            s.need(n + 4);
            let name = String::from_utf8(s.buf[s.at..s.at + n - 1].to_vec()).unwrap();
            s.at += n;
            let l = s.int() as u32;
            s.refs.push((name, l))
        }
        s
    }
    fn int(&mut self) -> i32 {
        assert!(self.need(4), "truncated BAM");
        let v = i32at(&self.buf, self.at);
        self.at += 4;
        v
    }
    /// Make sure `n` unread bytes are in the buffer. Reads `batch` compressed blocks at a time and inflates them side by side.
    fn need(&mut self, n: usize) -> bool {
        while self.buf.len() - self.at < n {
            if self.at > 1 << 20 {
                self.buf.drain(..self.at);
                self.at = 0
            }
            let mut blocks: Vec<Vec<u8>> = Vec::with_capacity(self.batch);
            while blocks.len() < self.batch {
                match self.block() {
                    Some(b) => blocks.push(b),
                    None => break,
                }
            }
            if blocks.is_empty() {
                return false;
            }
            let mut a = self.buf.len();
            let size: usize = blocks.iter().map(|b| block_size(b)).sum();
            self.buf.resize(a + size, 0);
            if blocks.len() == 1 {
                inflate(&mut self.z, &blocks[0], &mut self.buf[a..]);
                continue;
            }
            let mut jobs = vec![];
            let mut rest = &mut self.buf[a..];
            for b in &blocks {
                let (x, y) = rest.split_at_mut(block_size(b));
                jobs.push((b, x));
                rest = y;
                a += block_size(b)
            }
            jobs.into_par_iter().for_each_init(libdeflater::Decompressor::new, |z, (b, o)| inflate(z, b, o))
        }
        true
    }
    /// Next compressed block without its header, or None at the end of the file.
    fn block(&mut self) -> Option<Vec<u8>> {
        use std::io::Read;
        let mut h = [0u8; 18];
        if self.f.read_exact(&mut h).is_err() {
            return None;
        }
        assert!(h[0] == 31 && h[12] == 66 && h[13] == 67, "not BGZF");
        let mut b = vec![0; u16at(&h, 16) as usize + 1 - 18];
        self.f.read_exact(&mut b).expect("truncated BAM");
        Some(b)
    }
    pub fn record(&mut self) -> Option<Vec<u8>> {
        if !self.need(4) {
            return None;
        }
        let n = self.int() as usize;
        assert!(self.need(n), "truncated BAM");
        let r = self.buf[self.at..self.at + n].to_vec();
        self.at += n;
        Some(r)
    }
}
fn block_size(b: &[u8]) -> usize {
    i32at(b, b.len() - 4) as usize
}
fn inflate(z: &mut libdeflater::Decompressor, b: &[u8], out: &mut [u8]) {
    let e = b.len() - 8;
    if !out.is_empty() {
        z.deflate_decompress(&b[..e], out).expect("damaged BGZF block");
        assert_eq!(libdeflater::crc32(out), u32::from_le_bytes(b[e..e + 4].try_into().unwrap()), "BGZF checksum")
    }
}
/// BAM written in pieces; blocks are compressed in parallel.
pub struct Writer {
    f: std::io::BufWriter<std::fs::File>,
    raw: Vec<u8>,
}
impl Writer {
    pub fn create(p: &Path, header: &str, refs: &[(String, u32)]) -> Self {
        let mut raw = b"BAM\x01".to_vec();
        raw.extend((header.len() as u32).to_le_bytes());
        raw.extend(header.as_bytes());
        raw.extend((refs.len() as u32).to_le_bytes());
        for (n, l) in refs {
            raw.extend((n.len() as u32 + 1).to_le_bytes());
            raw.extend(n.as_bytes());
            raw.push(0);
            raw.extend(l.to_le_bytes())
        }
        Writer { f: std::io::BufWriter::new(std::fs::File::create(p).unwrap()), raw }
    }
    pub fn push(&mut self, recs: &[Vec<u8>]) {
        for r in recs {
            self.raw.extend((r.len() as u32).to_le_bytes());
            self.raw.extend(r)
        }
        if self.raw.len() > 4 << 20 {
            let n = self.raw.len() / 65280 * 65280;
            self.flush(n)
        }
    }
    fn flush(&mut self, n: usize) {
        let z: Vec<Vec<u8>> = self.raw[..n]
            .par_chunks(65280)
            .map_init(
                || libdeflater::Compressor::new(libdeflater::CompressionLvl::new(4).unwrap()),
                |z, c| {
                    let mut o = vec![0; z.deflate_compress_bound(c.len()) + 26];
                    let n = z.deflate_compress(c, &mut o[18..]).unwrap();
                    o[..16].copy_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]);
                    o[16..18].copy_from_slice(&((n + 25) as u16).to_le_bytes());
                    o.truncate(18 + n);
                    o.extend(libdeflater::crc32(c).to_le_bytes());
                    o.extend((c.len() as u32).to_le_bytes());
                    o
                },
            )
            .collect();
        for b in z {
            self.f.write_all(&b).unwrap()
        }
        self.raw.drain(..n);
    }
    pub fn finish(mut self) {
        let n = self.raw.len();
        self.flush(n);
        self.f
            .write_all(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0])
            .unwrap();
        self.f.flush().unwrap()
    }
}

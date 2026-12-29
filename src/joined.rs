//! A store with everything that was appended to it. Each batch of samples is a complete set of arrays of its own, so rows
//! and samples of a batch simply follow those of the batches before it.
use crate::{bam::*, query::Rows, store::*, zarr::*};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::{
    path::Path,
    sync::{Arc, OnceLock},
};

/// Positions where some batch varies, in genome order: genome offset, second base, and the part that names the bases.
pub struct Sites {
    pub at: Vec<usize>,
    pub second: Vec<u8>,
    part: Vec<u32>,
}
#[derive(Clone)]
pub struct Joined {
    pub parts: Vec<Cohort>,
    /// First row, sample and CIGAR of every part, and the end.
    pub row: Vec<usize>,
    pub first: Vec<usize>,
    cigar: Vec<usize>,
    pub samples: Vec<String>,
    /// Longest read.
    pub cycles: usize,
    id: String,
    sites: Arc<OnceLock<Sites>>,
}
fn sums(v: impl Iterator<Item = usize>) -> Vec<usize> {
    let mut o = vec![0];
    v.for_each(|x| o.push(o[o.len() - 1] + x));
    o
}
/// Content ID of a store with batches, from those of its parts.
pub fn joined_id(parts: &[&str]) -> String {
    if parts.len() == 1 {
        return parts[0].into();
    }
    blake3::hash(parts.concat().as_bytes()).to_hex().to_string()
}
impl Joined {
    pub fn open(p: &Path, fa: Option<&Path>) -> Self {
        Self::from_reader(Reader::open(p), fa)
    }
    pub fn from_reader(mut z: Reader, fa: Option<&Path>) -> Self {
        let more = z.batches();
        let mut parts = vec![Cohort::from_reader(z, fa)];
        for z in more {
            let c = Cohort::after(z, &parts[0], &parts[parts.len() - 1]);
            assert_eq!(c.window, parts[0].window, "appended samples have another window size");
            parts.push(c)
        }
        let id = joined_id(&parts.iter().map(|c| c.content_id()).collect::<Vec<_>>());
        Joined {
            row: sums(parts.iter().map(|c| c.n_reads())),
            first: sums(parts.iter().map(|c| c.ns)),
            cigar: sums(parts.iter().map(|c| c.cigars().len())),
            samples: parts.iter().flat_map(|c| c.samples.clone()).collect(),
            cycles: parts.iter().map(|c| c.cycles()).max().unwrap(),
            sites: Default::default(),
            id,
            parts,
        }
    }
    /// Read bases as sequenced, with corrections undone.
    pub fn original(mut self, on: bool) -> Self {
        self.parts.iter_mut().for_each(|c| c.original = on);
        self
    }
    pub fn n_reads(&self) -> usize {
        self.row[self.parts.len()]
    }
    /// Names the reads: the same for every profile and chunk size. With batches it covers those of all of them.
    pub fn content_id(&self) -> &str {
        &self.id
    }
    pub fn run<T: Send>(&self, f: impl FnOnce() -> T + Send) -> T {
        self.parts[0].run(f)
    }
    /// The part that a sample is in, and its number there.
    pub fn sample(&self, s: usize) -> (&Cohort, usize) {
        assert!(s < self.samples.len(), "no sample {s}");
        let i = self.first.partition_point(|&x| x <= s) - 1;
        (&self.parts[i], s - self.first[i])
    }
    pub fn sample_named(&self, name: &str) -> usize {
        self.samples.iter().position(|x| x == name).unwrap_or_else(|| panic!("no sample {name} in this store"))
    }
    /// Rows by part, numbered as in the part. Parts without any are left out.
    pub(crate) fn split(&self, r: &[Rows]) -> Vec<(usize, Vec<Rows>)> {
        let one = |i: usize| {
            let (a, b) = (self.row[i], self.row[i + 1]);
            let r: Vec<Rows> =
                r.iter().map(|r| (r.0.max(a), r.1.min(b))).filter(|r| r.0 < r.1).map(|r| (r.0 - a, r.1 - a)).collect();
            (i, r)
        };
        (0..self.parts.len()).map(one).filter(|x| !x.1.is_empty()).collect()
    }
    /// Samples (sorted) by part, numbered as in the part.
    fn who(&self, s: &[usize]) -> Vec<(usize, Vec<usize>)> {
        let one = |i: usize| {
            let (a, b) = (self.first[i], self.first[i + 1]);
            (i, s.iter().filter(|&&s| a <= s && s < b).map(|s| s - a).collect::<Vec<_>>())
        };
        (0..self.parts.len()).map(one).filter(|x| !x.1.is_empty()).collect()
    }
    /// Row ranges of one part as rows of the whole store.
    fn lift(&self, i: usize, r: Vec<Rows>) -> impl Iterator<Item = Rows> {
        let k = self.row[i];
        r.into_iter().map(move |r| (r.0 + k, r.1 + k))
    }
    /// Values of any number of rows, read in parallel and put together. `f(part, from, to)`.
    pub fn many<T: Send + Sync + Copy>(
        &self,
        r: &[Rows],
        f: impl Fn(&Cohort, usize, usize) -> Vec<T> + Sync,
    ) -> Vec<T> {
        let mut o: Vec<Vec<T>> = self
            .split(r)
            .into_par_iter()
            .map(|(i, r)| {
                let c = &self.parts[i];
                c.many(&r, |a, b| f(c, a, b))
            })
            .collect();
        if o.len() == 1 {
            return o.pop().unwrap();
        }
        o.concat()
    }
    /// Bytes of a stored column. Batches need not have the same columns: what one lacks reads as "nothing changed" or
    /// "no value", and shorter reads are padded.
    pub fn column(&self, path: &str, r: &[Rows]) -> Vec<u8> {
        match path {
            "reads/qual" => self.many(r, |c, a, b| {
                let (q, l) = (c.z.read(path, a, b), c.cycles());
                if l == self.cycles {
                    return q;
                }
                let mut o = vec![255u8; (b - a) * self.cycles];
                o.chunks_mut(self.cycles).zip(q.chunks(l)).for_each(|(o, q)| o[..l].copy_from_slice(q));
                o
            }),
            "reads/length" => self.many(r, |c, a, b| c.lens(a, b)).into_iter().flat_map(u16::to_le_bytes).collect(),
            "reads/cigar_id" => {
                let one = |c: &Cohort, a, b| {
                    let k = self.cigar[self.parts.iter().position(|x| Arc::ptr_eq(&x.z, &c.z)).unwrap()] as u32;
                    c.z.u32s(path, a, b).into_iter().map(|x| x + k).collect()
                };
                self.many(r, one).into_iter().flat_map(u32::to_le_bytes).collect()
            }
            "corrections/count" => self
                .many(r, |c, a, b| if c.z.has(path) { c.z.u16s(path, a, b) } else { vec![0; b - a] })
                .into_iter()
                .flat_map(u16::to_le_bytes)
                .collect(),
            // these do not follow the reads
            _ if path.starts_with("selection/") => self.parts[0].many(r, |a, b| self.parts[0].z.read(path, a, b)),
            _ => self.many(r, |c, a, b| c.z.read(path, a, b)),
        }
    }
    /// Facts about the whole store that the views need, beside the metadata of its first samples.
    pub fn facts(&self) -> Value {
        let mut sets: Vec<&str> =
            self.parts.iter().flat_map(|c| &c.sets).map(|s| std::str::from_utf8(s).unwrap()).collect();
        sets.sort_unstable();
        sets.dedup();
        let len = self.parts[0].rl.filter(|l| self.parts.iter().all(|c| c.rl == Some(*l)));
        let has = |p: &str| self.parts.iter().any(|c| c.z.has(p));
        let sizes = |c: &Cohort| -> Option<u64> {
            let s = c.z.meta["attributes"]["seqzarr"]["integrity"]["sizes"].as_object()?;
            Some(s.values().filter_map(|x| x.as_u64()).sum())
        };
        // batches may differ here: a store that was too small to judge its reads at first can have grown
        let of = |k: &'static str| self.parts.iter().map(move |c| c.z.meta["attributes"]["seqzarr"][k].clone());
        let (mut policy, mut usual): (Vec<Value>, Vec<Value>) = (vec![], vec![]);
        of("quality_policy").for_each(|p| {
            if !policy.contains(&p) {
                policy.push(p)
            }
        });
        of("usual_quality").for_each(|u| usual.extend(u.as_array().into_iter().flatten().cloned()));
        let varies = has("consensus/variable_position");
        json!({"samples":self.samples,"n_reads":self.n_reads(),"read_length":len,"cycles":self.cycles,"tag_sets":sets,
            "content_id":self.id,"batches":self.parts.len(),"quality_policy":policy,"usual_quality":usual,
            "base_correction":of("base_correction").find(|c| !c.is_null()),"sites":varies,"ambiguous":has("ambiguous/read"),
            "bytes":self.parts.iter().map(sizes).sum::<Option<u64>>()})
    }
    /// Error rate by stated quality, as measured on the latest batch that was corrected.
    pub fn error_rates(&self) -> Vec<(usize, f64)> {
        let of = |c: &Cohort| -> Option<Vec<(usize, f64)>> {
            let r = c.z.meta["attributes"]["seqzarr"]["base_correction"]["measured_error_rate"].as_array()?;
            Some(r.iter().filter_map(|x| x.as_f64()).enumerate().collect())
        };
        self.parts.iter().rev().find_map(of).unwrap_or_default()
    }
    /// Tell `add(genome offset, base, reads)` what the good reads of these windows show, from at most about `depth` reads
    /// per position. Reads agree with the common base except where they are listed, so few bases need a look. The
    /// number may be negative, as a wrapped u32.
    pub fn census(&self, windows: std::ops::Range<usize>, depth: usize, add: &(dyn Fn(usize, u8, u32) + Sync)) {
        let per = depth * self.parts[0].window / self.cycles; // reads per window that are enough
        let mut jobs: Vec<(usize, usize, Rows)> = vec![];
        for w in windows {
            let r: Vec<Rows> = self.parts.iter().map(|c| (c.cell(w, 0).0, c.cell(w, c.ns - 1).1)).collect();
            let all: usize = r.iter().map(|r| r.1 - r.0).sum();
            // whole chunks, spread evenly over the samples
            let every = all.div_ceil(per.max(1)).max(1);
            for (i, (a, b)) in r.into_iter().enumerate() {
                for (k, x) in (a / RC..b.div_ceil(RC)).enumerate() {
                    if k % every == 0 {
                        jobs.push((i, w, (a.max(x * RC), b.min((x + 1) * RC))))
                    }
                }
            }
        }
        jobs.into_par_iter().filter(|j| j.2 .0 < j.2 .1).for_each(|(i, w, (a, b))| self.parts[i].census(w, a, b, add))
    }
    pub fn header(&self, s: usize) -> (String, Vec<(String, u32)>) {
        let (c, s) = self.sample(s);
        c.header(s)
    }
    /// All reads of these samples (sorted) in these windows. Rows come batch by batch, so they stay sorted.
    pub fn cell_rows(&self, windows: &[usize], samples: &[usize]) -> Vec<Rows> {
        let f = |(i, s): (usize, Vec<usize>)| self.lift(i, self.parts[i].cell_rows(windows, &s)).collect::<Vec<_>>();
        self.who(samples).into_iter().flat_map(f).collect()
    }
    /// The cell of every row, as (window, sample).
    pub fn locate(&self, r: &[Rows]) -> (Vec<u32>, Vec<u32>) {
        let (mut w, mut s) = (vec![], vec![]);
        for (i, r) in self.split(r) {
            let (x, y) = self.parts[i].locate(&r);
            w.extend(x);
            s.extend(y.into_iter().map(|y| y + self.first[i] as u32))
        }
        (w, s)
    }
    /// [window, sample] number of reads.
    pub fn depth(&self, windows: &[usize]) -> Vec<i64> {
        for c in &self.parts {
            c.ptr.warm(windows.iter().flat_map(|w| [w * c.ns, (w + 1) * c.ns]))
        }
        let row = |w: usize| self.parts.iter().flat_map(move |c| (0..c.ns).map(move |s| c.cell(w, s)));
        windows.iter().flat_map(|&w| row(w)).map(|x| (x.1 - x.0) as i64).collect()
    }
    #[allow(clippy::type_complexity)]
    pub fn estimate(&self, r: &[Rows], columns: &[String]) -> Option<Vec<(String, Vec<(String, u64)>)>> {
        let mut o: Vec<(String, Vec<(String, u64)>)> = columns.iter().map(|c| (c.clone(), vec![])).collect();
        for (i, r) in self.split(r) {
            let c = &self.parts[i];
            for (o, x) in o.iter_mut().zip(c.estimate(&r, columns)?) {
                o.1.extend(x.1.into_iter().map(|(a, n)| (format!("{}{a}", c.z.inside), n)))
            }
        }
        Some(o)
    }
    /// BAM records of the given rows, all of one sample.
    pub fn export_rows(&self, r: &[Rows], sample: usize, out: &Path) {
        let mut r = self.split(r);
        assert!(r.len() < 2, "rows of another sample");
        let (i, r) = r.pop().unwrap_or((self.first.partition_point(|&x| x <= sample) - 1, vec![]));
        assert!(self.first[i] <= sample && sample < self.first[i + 1], "rows of another sample");
        self.parts[i].export_rows(&r, sample - self.first[i], out)
    }
    /// Ambiguous bases of these rows as they were sequenced: place among the rows, offset, and the bases they allow.
    pub fn unsure(&self, r: &[Rows]) -> Vec<(usize, u16, u8)> {
        let (mut o, mut n) = (vec![], 0);
        for (i, r) in self.split(r) {
            o.extend(self.parts[i].unsure(&r).into_iter().map(|x| (x.0 + n, x.1, x.2)));
            n += r.iter().map(|r| r.1 - r.0).sum::<usize>()
        }
        o
    }
    /// Distinct CIGARs, batch by batch. One that several batches use is listed for each of them.
    pub fn cigars(&self) -> impl Iterator<Item = &Vec<u32>> {
        self.parts.iter().flat_map(|c| c.cigars())
    }
    pub fn contigs_of_rows(&self, within: &[Rows]) -> Vec<usize> {
        let mut o: Vec<usize> =
            self.split(within).into_iter().flat_map(|(i, r)| self.parts[i].contigs_of_rows(&r)).collect();
        o.sort_unstable();
        o.dedup();
        o
    }
    /// See `Cohort::select`.
    pub fn select(
        &self,
        contigs: &[usize],
        pos: Option<Rows>,
        samples: &[usize],
        overlap: bool,
        within: &[Rows],
    ) -> Vec<Rows> {
        let mut o: Vec<Rows> = vec![];
        let rows = self.split(within);
        for (i, s) in self.who(samples) {
            let Some((_, within)) = rows.iter().find(|r| r.0 == i) else { continue };
            for (x, y) in self.lift(i, self.parts[i].select(contigs, pos, &s, overlap, within)) {
                match o.last_mut() {
                    Some(l) if l.1 == x => l.1 = y,
                    _ => o.push((x, y)),
                }
            }
        }
        o
    }
    /// Every variable position of the store. The batch that knew a position first names its two bases.
    pub fn sites(&self) -> &Sites {
        self.sites.get_or_init(|| {
            let mut v: Vec<(usize, usize, u8)> = vec![];
            for (i, c) in self.parts.iter().enumerate() {
                let n =
                    if c.z.has("consensus/variable_position") { c.z.rows("consensus/variable_position") } else { 0 };
                if n > 0 {
                    let (at, second) =
                        (c.z.offsets("consensus/variable_position", 0, n), c.z.read("consensus/second_base", 0, n));
                    v.extend(at.into_iter().zip(second).map(|(p, b)| (p, i, b)))
                }
            }
            if self.parts.len() > 1 {
                v.sort_unstable();
                v.dedup_by_key(|x| x.0)
            }
            Sites {
                at: v.iter().map(|x| x.0).collect(),
                second: v.iter().map(|x| x.2).collect(),
                part: v.iter().map(|x| x.1 as u32).collect(),
            }
        })
    }
    /// The base of the published genome, or the cohort's common one, at variable sites a..b.
    pub fn site_bases(&self, a: usize, b: usize, common: bool) -> Vec<u8> {
        let k = self.sites();
        for (i, c) in self.parts.iter().enumerate() {
            let mine = (a..b).filter(|&x| k.part[x] == i as u32);
            c.rf.warm(mine.map(|x| (k.at[x], k.at[x] + 1)), true)
        }
        let one = |x: usize| {
            let rf = &self.parts[k.part[x] as usize].rf;
            if common {
                rf.common(k.at[x])
            } else {
                rf.published(k.at[x])
            }
        };
        (a..b).into_par_iter().with_min_len(4096).map(one).collect()
    }
    /// Reads per sample that show the common and the second base at variable sites s0..s1: two [site, sample] tables.
    pub fn alleles(&self, s0: usize, s1: usize, samples: &[usize], min_q: u8, min_mapq: u8) -> (Vec<u16>, Vec<u16>) {
        let (n, k) = (samples.len(), self.sites());
        let mut o = (vec![0u16; (s1 - s0) * n], vec![0u16; (s1 - s0) * n]);
        if s0 == s1 || n == 0 {
            return o;
        }
        let common = self.site_bases(s0, s1, true);
        let mut to = 0;
        for (i, s) in self.who(samples) {
            let (x, y) = self.parts[i].tally(&k.at[s0..s1], &common, &k.second[s0..s1], &s, min_q, min_mapq);
            if s.len() == n {
                return (x, y);
            }
            for (o, x) in [(&mut o.0, x), (&mut o.1, y)] {
                for (o, x) in o.chunks_mut(n).zip(x.chunks(s.len())) {
                    o[to..to + s.len()].copy_from_slice(x)
                }
            }
            to += s.len()
        }
        o
    }
    /// One read by row number: the second half of a `content_id:row` address.
    pub fn read(&self, row: usize) -> (usize, Vec<u8>) {
        assert!(row < self.n_reads(), "the store has {} reads", self.n_reads());
        let i = self.row.partition_point(|&x| x <= row) - 1;
        let (s, r) = self.parts[i].read(row - self.row[i]);
        (s + self.first[i], r)
    }
    /// Visit every record of samples s0..s1 in file order, a few windows at a time. `f(sample, records)`.
    pub fn each(&self, s0: usize, s1: usize, mut f: impl FnMut(usize, Vec<Vec<u8>>)) {
        for (i, c) in self.parts.iter().enumerate() {
            let k = self.first[i];
            let (a, b) = (s0.max(k), s1.min(self.first[i + 1]));
            if a < b {
                c.each(a - k, b - k, |s, r| f(s + k, r))
            }
        }
    }
    pub fn export(&self, s: usize) -> Bam {
        let (c, s) = self.sample(s);
        c.export(s)
    }
}

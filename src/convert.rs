//! BAMs in, one store out, window by window. Memory holds a few windows of the cohort plus the shard being written.
use crate::{
    append,
    bam::{self, *},
    codec::*,
    ingest::{key, Runs, Temp},
    joined::Joined,
    names::*,
    rans::{pack_fast, Fast},
    store::*,
    texts::*,
    zarr::*,
};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::{
    collections::{HashMap, VecDeque},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU32, Ordering::Relaxed},
};

pub struct Opts {
    pub read_len: Option<usize>,
    /// Policy came from the defaults, so it may be relaxed for cohorts too small to judge reads.
    pub auto_fallback: bool,
    pub shard_bytes: usize,
    /// FASTQ import: memory for sorting reads, and the folder for sorted runs (default: next to the store).
    pub sort_bytes: usize,
    pub temp: Option<PathBuf>,
    pub profile: Profile,
    pub window: usize,
    pub prior: bool,
    pub embed_ref: bool,
    pub consensus: bool,
    pub names: bool,
    pub quals: bool,
    pub correct: Option<f64>,
    pub undo_log: bool,
    pub policy: Quals,
    pub policy_text: String,
    pub drop_tags: Vec<String>,
    /// Leave out reads marked as duplicates.
    pub drop_duplicates: bool,
    /// Which genome this is, when it was given by name or recognised from the reads.
    pub genome: Value,
}
/// Where new samples go: into a new store, or next to those of an existing one.
#[derive(Clone, Copy)]
pub enum Target<'a> {
    New { genome: &'a Path, out: &'a Path },
    Append(&'a append::Batch<'a>),
}
impl<'a> Target<'a> {
    /// Folder that is written.
    pub fn out(&self) -> &'a Path {
        match self {
            Target::New { out, .. } => out,
            Target::Append(b) => &b.folder,
        }
    }
    /// The store as the user named it.
    pub fn store(&self) -> &'a Path {
        match self {
            Target::New { out, .. } => out,
            Target::Append(b) => b.store,
        }
    }
    pub fn known(&self) -> Option<&'a Joined> {
        match self {
            Target::New { .. } => None,
            Target::Append(b) => Some(b.known),
        }
    }
    pub fn genome(&self) -> Reference {
        match self {
            Target::New { genome, .. } => Reference::fasta(genome),
            Target::Append(b) => b.known.parts[b.known.parts.len() - 1].rf.reference(),
        }
    }
}

enum From {
    Bam(Stream),
    Sorted(Runs),
}
/// Reads of one rat in coordinate order, from a BAM or from sorted runs of placed FASTQ reads.
pub struct Source {
    s: From,
    q: VecDeque<Vec<u8>>,
    /// The file, for messages.
    name: String,
    pub header: String,
    refs: Vec<(String, u32)>,
    bases: f64,
    /// Leave out reads marked as duplicates, and count them.
    skip: bool,
    skipped: u64,
}
impl Source {
    pub fn bam(p: &Path, batch: usize, skip: bool) -> Self {
        let mut s = Stream::open(p);
        s.batch = batch;
        let (header, refs, bases) = (std::mem::take(&mut s.header), std::mem::take(&mut s.refs), s.bytes as f64 / 0.67);
        Source { s: From::Bam(s), q: VecDeque::new(), name: shown(p), header, refs, bases, skip, skipped: 0 }
    }
    pub fn runs(r: Runs, name: &Path, header: String, refs: Vec<(String, u32)>) -> Self {
        Source {
            bases: r.bases,
            s: From::Sorted(r),
            q: VecDeque::new(),
            name: shown(name),
            header,
            refs,
            skip: false,
            skipped: 0,
        }
    }
    fn more(&mut self) -> bool {
        let r = loop {
            let r = match &mut self.s {
                From::Bam(s) => s.record(),
                From::Sorted(s) => s.record(),
            };
            match &r {
                Some(r) if self.skip && u16at(r, 14) & 0x400 != 0 => self.skipped += 1,
                _ => break r,
            }
        };
        match r {
            Some(r) => {
                self.q.push_back(r);
                true
            }
            None => false,
        }
    }
    fn probe(&mut self, n: usize) {
        while self.q.len() < n && self.more() {}
    }
    /// Whether the first reads and the header agree that the file is sorted by position. A header that names no order is
    /// not enough to doubt it.
    fn sorted(&mut self) -> bool {
        self.probe(2000);
        let order = self.header.lines().next().filter(|l| l.starts_with("@HD")).and_then(|l| l.split("\tSO:").nth(1));
        let order = order.map_or("", |o| o.split('\t').next().unwrap());
        self.q.iter().is_sorted_by_key(|r| key(r)) && !matches!(order, "queryname" | "unsorted")
    }
    /// The same reads by position, sorted on disk.
    fn sort(mut self, at: PathBuf, bytes: usize) -> Self {
        let mut runs = Runs::create(at);
        let (mut recs, mut size) = (vec![], 0);
        while !self.q.is_empty() || self.more() {
            let r = self.q.pop_front().unwrap();
            size += r.len() + 40; // 40: what a vector takes besides its content
            recs.push(r);
            if size >= bytes {
                runs.add(&mut recs);
                size = 0
            }
        }
        runs.add(&mut recs);
        let (first, rest) = self.header.split_once('\n').unwrap_or((&self.header, ""));
        let header = if first.starts_with("@HD") {
            let kept = first.split('\t').filter(|f| !["SO:", "GO:", "SS:"].iter().any(|x| f.starts_with(x)));
            format!("{}\tSO:coordinate\n{rest}", kept.collect::<Vec<_>>().join("\t"))
        } else {
            format!("@HD\tVN:1.6\tSO:coordinate\n{}", self.header)
        };
        Source { s: From::Sorted(runs.start()), header, ..self }
    }
    fn window(&mut self, w: usize, of: &(dyn Fn(&[u8]) -> usize + Sync)) -> Vec<Vec<u8>> {
        let mut o: Vec<Vec<u8>> = vec![];
        loop {
            if self.q.is_empty() && !self.more() {
                return o;
            }
            let r = self.q.front().unwrap();
            let k = of(r);
            assert!(
                k >= w && o.last().is_none_or(|p| k > w || i32at(p, 0) < 0 || i32at(p, 4) <= i32at(r, 4)),
                "{} looks sorted by position at first, but is not. Sort it, then convert again:\n{}",
                self.name,
                sort_commands(&[&self.name])
            );
            if k > w {
                return o;
            }
            o.push(self.q.pop_front().unwrap())
        }
    }
    /// Reads without a position, which come last: about `n` at a time, with mates that lie side by side kept together.
    /// Also tells whether these are the last ones.
    fn rest(&mut self, n: usize) -> (Vec<Vec<u8>>, bool) {
        let mut o: Vec<Vec<u8>> = vec![];
        let mut plain = true;
        loop {
            if self.q.is_empty() && !self.more() {
                return (o, true);
            }
            let r = self.q.front().unwrap();
            assert!(
                i32at(r, 0) < 0,
                "{} has reads with a position after reads without one. Sort it, then convert again:\n{}",
                self.name,
                sort_commands(&[&self.name])
            );
            if o.len() >= n && plain && view(r).name != view(&o[o.len() - 1]).name {
                return (o, false);
            }
            plain &= i32at(r, 4) == -1; // others are put in order within their piece, so that must be the last one
            o.push(self.q.pop_front().unwrap())
        }
    }
}
/// Records of consecutive samples that are encoded together.
struct Step {
    /// The sample of the first of them.
    first: usize,
    recs: Vec<Vec<Vec<u8>>>,
    /// More reads of the last of these samples follow in the next step.
    open: bool,
    /// Nothing follows.
    end: bool,
}
/// Reads without a position, for a few samples at a time. There can be many, so they are never in memory together.
#[derive(Default)]
struct Rest {
    ready: VecDeque<(Vec<Vec<u8>>, bool)>,
    /// The sample at the front of `ready`.
    first: usize,
    asked: usize,
}
impl Rest {
    /// Reads of one sample per piece. Fixed, so that the store does not depend on the computer.
    const PIECE: usize = 1 << 16;
    fn next(&mut self, src: &mut [Source]) -> Step {
        if self.ready.is_empty() {
            let to = (self.asked + rayon::current_num_threads().clamp(1, 16)).min(src.len());
            let new: Vec<_> = src[self.asked..to].par_iter_mut().map(|s| s.rest(Self::PIECE)).collect();
            self.ready.extend(new);
            self.asked = to
        }
        let mut step = Step { first: self.first, recs: vec![], open: false, end: false };
        while let Some((r, done)) = self.ready.pop_front() {
            step.recs.push(r);
            if !done {
                self.ready.push_front(src[self.first].rest(Self::PIECE));
                step.open = true;
                return step;
            }
            self.first += 1
        }
        step.end = self.first == src.len();
        step
    }
}

/// The commonest good quality (20 or more) among the first reads of each sample and of all samples together: 37 on many
/// NovaSeq runs, other values elsewhere. Samples from different machines may be mixed.
fn usual_quality(src: &[Source]) -> (Vec<u8>, u8) {
    let count = |s: &Source| {
        let mut n = [0u64; 94];
        for r in &s.q {
            view(r).qual.iter().filter(|q| (20..94).contains(*q)).for_each(|&q| n[q as usize] += 1)
        }
        n
    };
    let top = |n: &[u64; 94]| (20..94).max_by_key(|&q| n[q as usize]).filter(|&q| n[q as usize] > 0);
    let n: Vec<[u64; 94]> = src.iter().map(count).collect();
    let all = top(&std::array::from_fn(|q| n.iter().map(|x| x[q]).sum())).unwrap_or(37);
    (n.iter().map(|x| top(x).unwrap_or(all)).collect(), all)
}

/// Which layout of positions and flags takes less space, tried on the first reads: one entry per fragment, or one per read.
/// Fragments win unless many of them share both ends, as with restriction enzymes.
fn fragments_are_smaller(src: &[Source], dist: i64) -> bool {
    let (mut by_fragment, mut by_read): ([Vec<u8>; 8], [Vec<u8>; 4]) = Default::default();
    let mut add = |c: &[View]| {
        let (pos, flag): (Vec<i32>, Vec<u16>) = c.iter().map(|v| (v.pos, v.flag)).unzip();
        let mut mate = vec![0u32; c.len()];
        let mut seen = HashMap::new();
        for (i, v) in c.iter().enumerate().filter(|x| x.1.flag & 0x901 == 1) {
            match seen.remove(v.name) {
                Some(j) => mate[j] = (i - j) as u32,
                None => drop(seen.insert(v.name, i)),
            }
        }
        for (i, code) in pair_codes(&pos, &flag, &mate, dist).into_iter().enumerate() {
            by_read[0].extend(pos[i].to_le_bytes());
            by_read[1].push(code);
            if code == 255 {
                by_read[2].extend(flag[i].to_le_bytes());
                by_read[3].extend(mate[i].to_le_bytes())
            }
        }
        let p = Place::encode(&pos, &flag, &mate, true).unwrap_or_else(|| Place::listed(pos, flag, mate));
        for (o, d) in by_fragment.iter_mut().zip(p.columns()) {
            o.extend(d)
        }
    };
    for s in src.iter().step_by(src.len().div_ceil(64)) {
        let v: Vec<View> = s.q.iter().map(|r| view(r)).collect();
        v.chunk_by(|a, b| a.tid == b.tid).for_each(&mut add)
    }
    let size = |d: &[Vec<u8>], width: &[usize]| -> usize {
        let one = |(d, &w): (&Vec<u8>, &usize)| d.chunks(WC * w).map(|c| pack_fast(c, w).len()).sum::<usize>();
        d.iter().zip(width).map(one).sum()
    };
    size(&by_fragment, &Place::WIDTHS) <= size(&by_read, &[4, 1, 2, 4])
}

/// Base counts of the whole cohort for the stretch of genome being worked on. Nothing is assumed about which positions
/// vary, or whether the reference base is the common one.
#[derive(Default)]
pub struct Pile {
    g0: usize,
    c: Vec<AtomicU32>,
}
impl Pile {
    fn get(&self, g: usize, b: usize) -> u32 {
        if g < self.g0 {
            return 0;
        }
        self.c.get((g - self.g0) * 4 + b).map_or(0, |x| x.load(Relaxed))
    }
    fn forget(&mut self, g: usize) {
        if g > self.g0 {
            let n = ((g - self.g0) * 4).min(self.c.len());
            self.c.drain(..n);
            self.g0 = g
        }
    }
    fn add(&mut self, recs: &[Vec<Vec<u8>>], rf: &Reference, end: usize) {
        let n = (end.max(self.g0) - self.g0) * 4;
        if self.c.len() < n {
            self.c.resize_with(n, || AtomicU32::new(0))
        }
        let (c, g0) = (&self.c, self.g0);
        recs.par_iter().for_each(|f| {
            for r in f {
                let v = view(r);
                if v.flag & 0xF04 != 0 || v.mapq < 20 || v.qual.first() == Some(&255) {
                    continue;
                }
                let (mut rp, mut qp) = (rf.start[v.tid as usize] + v.pos as usize - g0, 0usize);
                for &x in &v.cigar {
                    let m = (x >> 4) as usize;
                    match x & 15 {
                        0 | 7 | 8 => {
                            for k in 0..m {
                                let b = CODE[v.seq[qp + k] as usize];
                                if b < 4 && v.qual[qp + k] >= 20 {
                                    if let Some(c) = c.get((rp + k) * 4 + b as usize) {
                                        c.fetch_add(1, Relaxed);
                                    }
                                }
                            }
                            rp += m;
                            qp += m
                        }
                        1 | 4 => qp += m,
                        2 | 3 => rp += m,
                        _ => {}
                    }
                }
            }
        })
    }
    /// Count what some of the stored reads of these windows show, so that new ones are judged with them.
    fn recall(&mut self, known: &Joined, windows: std::ops::Range<usize>, end: usize) {
        let n = (end.max(self.g0) - self.g0) * 4;
        if self.c.len() < n {
            self.c.resize_with(n, || AtomicU32::new(0))
        }
        let (c, g0) = (&self.c, self.g0);
        known.census(windows, KNOWN_DEPTH, &|g, b, n| {
            if let Some(c) = g.checked_sub(g0).and_then(|g| c.get(g * 4 + b as usize)) {
                c.fetch_add(n, Relaxed); // wraps for a negative number
            }
        })
    }
    /// Patches (position, most common base) and positions where reads disagree, for genome offsets a..b. `known` tells
    /// which positions are already recorded as varying.
    fn call(
        &self,
        rf: &Reference,
        a: usize,
        b: usize,
        min: u32,
        known: &[u64],
    ) -> Vec<(usize, Option<u8>, Option<u8>)> {
        (a..b)
            .into_par_iter()
            .filter(|p| known.is_empty() || known[p / 64] >> (p % 64) & 1 == 0)
            .filter_map(|p| {
                let k: [u32; 4] = std::array::from_fn(|b| self.get(p, b));
                let d: u32 = k.iter().sum();
                if d < 2 {
                    return None;
                }
                let mut top = 0;
                for b in 1..4 {
                    if k[b] > k[top] {
                        top = b
                    }
                }
                let r = rf.code[p] as usize;
                if r < 4 && (k[r] == k[top] || r != rf.seq[p] as usize) {
                    top = r // also when an earlier batch has replaced the published base already
                }
                let alt = (0..4).filter(|&b| b != top).max_by_key(|&b| k[b]).unwrap();
                let patch = if top != r && k[top] >= 3 { Some(top as u8) } else { None };
                let vary = if k[alt] >= min.max(d / 100) { Some(alt as u8) } else { None };
                if patch.is_some() || vary.is_some() {
                    Some((p, patch, vary))
                } else {
                    None
                }
            })
            .collect()
    }
}

/// Sequencing-error correction. A read base is replaced by the cohort's base only where the cohort does not vary, and only
/// when the evidence says "error" with at least `min_p` probability. Every change is logged so it can be undone.
pub struct Fix {
    pile: Pile,
    /// Positions where the cohort varies, one bit per genome base, and the second base there in two more bits.
    vary: Vec<u64>,
    alt: [Vec<u64>; 2],
    seen: Vec<[u64; 2]>,
    err: [f64; 94],
    /// The cohort's commonest good quality, which stands for the reads that support a base.
    usual: u8,
    min_p: f64,
    on: bool,
    pub log: bool,
}
/// How many stored reads per position are looked at when samples are appended. More take longer and change little.
const KNOWN_DEPTH: usize = 60;
const PRIOR: f64 = 0.002; // chance that a given base differs from the cohort's common base for a real reason
impl Fix {
    fn varies(&mut self, p: usize, alt: u8) {
        self.vary[p / 64] |= 1 << (p % 64);
        self.alt[0][p / 64] |= (alt as u64 & 1) << (p % 64);
        self.alt[1][p / 64] |= (alt as u64 >> 1) << (p % 64);
    }
    /// Call `f(offset, second base)` for every varying position in genome range a..b.
    #[inline]
    fn crossings(&self, a: usize, b: usize, mut f: impl FnMut(usize, u8)) {
        let mut g = a;
        while g < b {
            let w = self.vary[g / 64] >> (g % 64);
            if w == 0 {
                g = (g / 64 + 1) * 64;
                continue;
            }
            g += w.trailing_zeros() as usize;
            if g < b {
                f(g, (self.alt[0][g / 64] >> (g % 64) & 1 | (self.alt[1][g / 64] >> (g % 64) & 1) << 1) as u8)
            }
            g += 1
        }
    }
    /// Error rate of each quality value, measured on this cohort at positions that do not vary (not taken from the instrument).
    fn calibrate(&mut self, recs: &[Vec<Vec<u8>>], rf: &Reference) {
        let t = recs
            .par_iter()
            .map(|f| {
                let mut n = vec![[0u64; 2]; 94];
                for r in f.iter().step_by(4) {
                    let v = view(r);
                    if v.flag & 0xF04 != 0 || v.mapq < 20 || v.qual.first() == Some(&255) {
                        continue;
                    }
                    let (mut rp, mut qp) = (rf.start[v.tid as usize] + v.pos as usize, 0usize);
                    for &x in &v.cigar {
                        let m = (x >> 4) as usize;
                        match x & 15 {
                            0 | 7 | 8 => {
                                for k in 0..m {
                                    let g = rp + k;
                                    let b = CODE[v.seq[qp + k] as usize];
                                    if b < 4 && self.vary[g / 64] >> (g % 64) & 1 == 0 {
                                        let c = &mut n[(v.qual[qp + k] as usize).min(93)];
                                        c[0] += 1;
                                        c[1] += (b != rf.code[g]) as u64
                                    }
                                }
                                rp += m;
                                qp += m
                            }
                            1 | 4 => qp += m,
                            2 | 3 => rp += m,
                            _ => {}
                        }
                    }
                }
                n
            })
            .reduce(
                || vec![[0u64; 2]; 94],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b) {
                        x[0] += y[0];
                        x[1] += y[1]
                    }
                    a
                },
            );
        for (x, y) in self.seen.iter_mut().zip(t) {
            x[0] += y[0];
            x[1] += y[1]
        }
        let t = &self.seen;
        for q in 0..94 {
            let stated = 10f64.powf(-(q as f64) / 10.0).min(0.75);
            self.err[q] = (t[q][1] as f64 + 100.0 * stated) / (t[q][0] as f64 + 100.0)
        }
    }
    /// Probability that base `b` of quality `q`, seen at genome offset `g`, is a sequencing error. `set` has one bit for
    /// each base that the read allows there: all four for N, two for R.
    fn p_error(&self, g: usize, b: u8, set: u8, q: u8, common: u8) -> f64 {
        if !self.on || common > 3 || self.vary[g / 64] >> (g % 64) & 1 == 1 {
            return 0.0;
        }
        let c = |b: usize| self.pile.get(g, b) as f64;
        if b > 3 {
            // an uncertain base takes the common one only when it allows that base and other reads show it
            return (set >> common & 1 == 1 && (0..4).map(c).sum::<f64>() >= 3.0) as u8 as f64;
        }
        let own = (q >= 20) as u8 as f64;
        let s = (c(b as usize) - own).max(0.0);
        let d = (0..4).map(c).sum::<f64>() - own;
        if d < 3.0 {
            return 0.0;
        }
        let e = self.err[(q as usize).min(93)];
        let mut v = PRIOR * (s + 0.5) / (d + 1.0);
        if s > 0.0 {
            v *= (1.0 / (d * self.err[self.usual as usize].max(1e-4))).max(1.0).powf(s.min(2.0))
        }
        (e / 3.0) / (e / 3.0 + v)
    }
}

/// Wall time and processor time per stage; printed when SEQZARR_TIME is set. Their ratio is the number of busy cores.
struct Clock {
    on: bool,
    t: std::time::Instant,
    cpu: f64,
    laps: Vec<(&'static str, f64, f64)>,
}
impl Clock {
    fn cpu() -> f64 {
        // user + system time of the whole process, in 1/100 s ticks (Linux only; 0 elsewhere)
        let s = std::fs::read_to_string("/proc/self/stat");
        s.ok()
            .and_then(|s| {
                let f: Vec<f64> =
                    s.rsplit(')').next()?.split_whitespace().skip(11).take(2).filter_map(|x| x.parse().ok()).collect();
                Some(f.iter().sum::<f64>() / 100.0)
            })
            .unwrap_or(0.0)
    }
    fn new() -> Self {
        let on = std::env::var_os("SEQZARR_TIME").is_some();
        Clock { on, t: std::time::Instant::now(), cpu: if on { Self::cpu() } else { 0.0 }, laps: vec![] }
    }
    fn lap(&mut self, name: &'static str) {
        if !self.on {
            return;
        }
        let (w, c) = (self.t.elapsed().as_secs_f64(), Self::cpu());
        let i = self.laps.iter().position(|x| x.0 == name).unwrap_or_else(|| {
            self.laps.push((name, 0.0, 0.0));
            self.laps.len() - 1
        });
        self.laps[i].1 += w;
        self.laps[i].2 += c - self.cpu;
        self.t = std::time::Instant::now();
        self.cpu = c
    }
    fn report(&self) {
        for (n, w, c) in &self.laps {
            eprintln!("{w:7.2} s wall {c:7.2} s cpu  {n}")
        }
    }
}

const H: usize = 50;
const HOT: [&str; H] = [
    "reads/pos",
    "reads/flag",
    "reads/mapq",
    "reads/length",
    "reads/cigar_id",
    "reads/n_sub",
    "reads/qual",
    "reads/mate_fwd",
    "reads/tag_set",
    "reads/derived",
    "sub/off",
    "sub/base",
    "lit/base",
    "mate/contig",
    "mate/pos",
    "mate/tlen",
    "mate/fragment",
    "templates/run_id",
    "templates/lane",
    "templates/tile",
    "templates/x",
    "templates/y",
    "templates/name_len",
    "templates/name_bytes",
    "#lit",
    "#tmpl",
    "#name",
    "corrections/count",
    "corrections/off",
    "corrections/base",
    "corrections/qual",
    "reads/pair_code",
    "pairs/flag",
    "pairs/mate_fwd",
    "fragments/start",
    "fragments/insert",
    "fragments/second_first",
    "singles/pos",
    "singles/flag",
    "singles/mate_fwd",
    "order/row",
    "order/shift",
    "reads/n_extra",
    "extra/off",
    "extra/base",
    "branch/allele",
    "templates/source",
    "ambiguous/read",
    "ambiguous/offset",
    "ambiguous/code",
];
#[derive(Default)]
struct Cell {
    links: Vec<(Vec<u8>, u32)>,
    names: Taken,
    cig: Dict<Vec<u32>, u32>,
    set: Dict<Vec<u8>, u16>,
    pre: Dict<Vec<u8>, u16>,
    n: usize,
    nt: u32,
    hot: Vec<Vec<u8>>,
    int: Vec<([u8; 2], Vec<i32>)>,
    rag: Vec<([u8; 2], Column)>,
}
type Dict<K, V> = (HashMap<K, V>, Vec<K>);
const NEW: u64 = 1 << 63; // a fragment that starts in this cell; its final number is known after the cells are joined
/// Columns of one rat in one window, with their own dictionaries, so rats need no shared state.
impl Cell {
    #[allow(clippy::too_many_arguments)]
    fn build(
        recs: &[Vec<u8>],
        rf: &Reference,
        from: &mut Sources,
        o: &Opts,
        policy: &Quals,
        fix: Option<&Fix>,
        graph: Option<&Fix>,
        l: usize,
        usual: u8,
        dist: i64,
        by_fragment: bool,
        old: &HashMap<Vec<u8>, u64>,
        taken: bool,
        primers: bool,
    ) -> Cell {
        let mut sq: Vec<u8> = vec![];
        let mut sig: Vec<u8> = vec![];
        let mut frag: HashMap<&[u8], u64> = HashMap::new();
        let vs: Vec<View> = recs.iter().map(|r| view(r)).collect();
        let mut e = Cell { n: vs.len(), hot: vec![vec![]; H], ..Default::default() };
        e.hot[6].reserve(vs.len() * l);
        let mut mate = vec![0i32; vs.len()];
        let mut source = vec![0u16; vs.len()];
        let mut seen: HashMap<&[u8], usize> = HashMap::with_capacity(vs.len());
        for (i, v) in vs.iter().enumerate() {
            if v.flag & 0x901 == 1 {
                if let Some(j) = seen.remove(v.name) {
                    mate[j] = (i - j) as i32;
                    mate[i] = -((i - j) as i32)
                } else {
                    seen.insert(v.name, i);
                }
            }
        }
        for (i, v) in vs.iter().enumerate() {
            assert!(
                v.seq.len() <= l,
                "a read of {} bases is longer than expected: convert again with --read-length={}",
                v.seq.len(),
                v.seq.len()
            );
            let h = &mut e.hot;
            let rev = v.flag & 16 != 0;
            let mut der = 0u8;
            h[0].extend(v.pos.to_le_bytes());
            h[1].extend(v.flag.to_le_bytes());
            h[2].push(v.mapq);
            h[3].extend((v.seq.len() as u16).to_le_bytes());
            let id = match e.cig.0.get(&v.cigar) {
                Some(&x) => x,
                None => {
                    let x = e.cig.1.len() as u32;
                    e.cig.0.insert(v.cigar.clone(), x);
                    e.cig.1.push(v.cigar.clone());
                    x
                }
            };
            h[4].extend(id.to_le_bytes());
            assert!(
                v.cigar.is_empty()
                    || v.cigar.iter().filter(|&&x| matches!(x & 15, 0 | 1 | 4 | 7 | 8)).map(|&x| x >> 4).sum::<u32>()
                        as usize
                        == v.seq.len()
            );
            sq.clear();
            for (k, &x) in v.seq.iter().enumerate() {
                let c = CODE[x as usize];
                if NIB[c as usize] != x {
                    // R, Y and so on count as N, and which bases they allow is listed
                    h[47].extend((i as u64).to_le_bytes());
                    h[48].extend((k as u16).to_le_bytes());
                    h[49].push(x)
                }
                sq.push(c)
            }
            let seen = if fix.is_some() { sq.clone() } else { vec![] }; // tags describe the read as the aligner saw it
            if let Some(f) = fix {
                let mut nfix = 0u16;
                if v.flag & 4 == 0 && !v.cigar.is_empty() && v.qual.first() != Some(&255) {
                    let at = h[28].len();
                    let mut odd = 0;
                    let (mut rp, mut qp) = (rf.start[v.tid as usize] + v.pos as usize, 0usize);
                    for &x in &v.cigar {
                        let n = (x >> 4) as usize;
                        match x & 15 {
                            0 | 7 | 8 => {
                                for k in 0..n {
                                    let (g, b) = (rp + k, sq[qp + k]);
                                    let c = rf.code[g];
                                    if b != c {
                                        odd += (b < 4) as u32;
                                        if f.p_error(g, b, v.seq[qp + k], v.qual[qp + k], c) >= f.min_p {
                                            nfix += 1;
                                            h[28].extend(((qp + k) as u16).to_le_bytes());
                                            h[29].push(b);
                                            h[30].push(v.qual[qp + k]);
                                            sq[qp + k] = c
                                        }
                                    }
                                }
                                rp += n;
                                qp += n
                            }
                            1 | 4 => qp += n,
                            2 | 3 => rp += n,
                            _ => {}
                        }
                    }
                    if odd > 2 + v.seq.len() as u32 / 15 {
                        sq.copy_from_slice(&seen);
                        nfix = 0;
                        h[28].truncate(at);
                        h[29].truncate(at / 2);
                        h[30].truncate(at / 2)
                    }
                } // too many differences: probably the wrong place, not errors
                h[27].extend(nfix.to_le_bytes());
                if !f.log {
                    h[28].clear();
                    h[29].clear();
                    h[30].clear()
                }
            }
            let mut nsub = 0u16;
            let mut nextra = 0u16;
            let l0 = h[12].len();
            if v.tid < 0 || v.cigar.is_empty() {
                h[12].extend(&sq)
            } else {
                let (mut rp, mut qp) = (v.pos as usize, 0usize);
                let base = rf.start[v.tid as usize];
                for &x in &v.cigar {
                    let n = (x >> 4) as usize;
                    match x & 15 {
                        0 | 7 | 8 => {
                            let q = &sq[qp..qp + n];
                            let r = rf
                                .code
                                .get(base + rp..(base + rp + n).min(rf.start[v.tid as usize + 1]))
                                .unwrap_or(&[]);
                            if r != q {
                                for k in 0..n {
                                    let b = r.get(k).copied().unwrap_or(4);
                                    if b != q[k] {
                                        nsub += 1;
                                        h[10].extend(((qp + k) as u16).to_le_bytes());
                                        h[11].push(q[k]);
                                        // the second base of a varying position is a branch, anything else is listed
                                        if let Some(f) = graph {
                                            let mut branch = false;
                                            f.crossings(base + rp + k, base + rp + k + 1, |_, alt| {
                                                branch = alt == q[k]
                                            });
                                            if !branch {
                                                nextra += 1;
                                                h[43].extend(((qp + k) as u16).to_le_bytes());
                                                h[44].push(q[k])
                                            }
                                        }
                                    }
                                }
                            }
                            if let Some(f) = graph {
                                let branch = &mut h[45];
                                f.crossings(base + rp, base + rp + r.len(), |g, alt| {
                                    branch.push((q[g - base - rp] == alt) as u8)
                                })
                            }
                            rp += n;
                            qp += n
                        }
                        1 | 4 => {
                            h[12].extend(&sq[qp..qp + n]);
                            qp += n
                        }
                        2 | 3 => rp += n,
                        _ => {}
                    }
                }
            }
            h[5].extend(nsub.to_le_bytes());
            if graph.is_some() {
                h[42].extend(nextra.to_le_bytes())
            }
            let nl = (h[12].len() - l0) as u32;
            h[24].extend(nl.to_le_bytes());
            if o.quals {
                let at = h[6].len();
                h[6].resize(at + l, PAD);
                if v.qual.first() == Some(&255) {
                    der |= D_NOQ
                } else {
                    let q = &mut h[6][at..at + v.qual.len()];
                    q.copy_from_slice(v.qual);
                    match policy {
                        Quals::Exact | Quals::Auto { .. } => {}
                        Quals::Bins(m) => {
                            for x in q.iter_mut() {
                                *x = m[*x as usize]
                            }
                        }
                        Quals::Sites { keep, below } => {
                            if v.flag & 4 == 0 {
                                let (mut rp, mut qp) = (rf.start[v.tid as usize] + v.pos as usize, 0usize);
                                for &x in &v.cigar {
                                    let n = (x >> 4) as usize;
                                    match x & 15 {
                                        0 | 7 | 8 => {
                                            for k in 0..n {
                                                let g = rp + k;
                                                if q[qp + k] >= *below
                                                    && sq[qp + k] == rf.code[g]
                                                    && keep[g / 64] >> (g % 64) & 1 == 0
                                                {
                                                    q[qp + k] = usual // everything unremarkable reads as one good value
                                                }
                                            }
                                            rp += n;
                                            qp += n
                                        }
                                        1 | 4 => qp += n,
                                        2 | 3 => rp += n,
                                        _ => {}
                                    }
                                }
                            }
                        }
                    }
                    if rev {
                        q.reverse()
                    }
                }
            }
            let m = if mate[i] != 0 { Some(&vs[(i as i32 + mate[i]) as usize]) } else { None };
            h[7].extend((mate[i].max(0) as u32).to_le_bytes());
            let me = NEW | e.nt as u64;
            if let Some(m) = m {
                let mt = if v.flag & 12 != 0 { 0 } else { tlen(v.pos, &v.cigar, m.pos, &m.cigar, v.flag & 64 != 0) };
                let split = !o.names && mate[i] > 0 && (frag.contains_key(v.name) || old.contains_key(v.name));
                if !split && m.tid == v.tid && v.mtid == m.tid && v.mpos == m.pos && v.tlen == mt {
                    der |= D_MATE
                }
            }
            if der & D_MATE == 0 {
                h[13].extend(v.mtid.to_le_bytes());
                h[14].extend(v.mpos.to_le_bytes());
                h[15].extend(v.tlen.to_le_bytes());
                if !o.names {
                    h[16].extend(old.get(v.name).or(frag.get(v.name)).copied().unwrap_or(me).to_le_bytes())
                }
            }
            h[25].push((mate[i] >= 0) as u8);
            let mut raw = 0u16;
            if mate[i] >= 0 {
                if !o.names {
                    frag.entry(v.name).or_insert(me); // remember only reads whose partner or other alignments may still come
                    if (mate[i] == 0 && v.flag & 1 == 1
                        || v.flag & 0x900 != 0
                        || v.tags.windows(3).any(|t| t == b"SAZ"))
                        && !old.contains_key(v.name)
                        && !e.links.iter().any(|x| x.0 == v.name)
                    {
                        e.links.push((v.name.to_vec(), e.nt))
                    }
                }
                e.nt += 1;
                let parts = parts(v.name);
                let rg = if o.drop_tags.iter().any(|d| d == "RG") { None } else { group(v.tags) };
                source[i] = from.number(parts.as_ref().map(|p| (p.run, p.lane)), rg);
                h[46].extend(source[i].to_le_bytes());
                let rest = parts.as_ref().map_or(v.name, |p| p.rest);
                let (pi, lane, tile, x, y) = match parts {
                    Some(Parts { run: q, lane, tile, x, y, .. }) => (
                        match e.pre.0.get(q) {
                            Some(&z) => z,
                            None => {
                                let z = e.pre.1.len() as u16;
                                assert!(z < u16::MAX);
                                e.pre.0.insert(q.to_vec(), z);
                                e.pre.1.push(q.to_vec());
                                z
                            }
                        },
                        lane,
                        tile,
                        x,
                        y,
                    ),
                    None => (u16::MAX, 0, 0, 0, 0),
                };
                h[17].extend(pi.to_le_bytes());
                h[18].push(lane);
                if o.names {
                    raw = rest.len() as u16;
                    h[23].extend(rest);
                    if taken {
                        let near = |v: &View| before(rf, v.tid, v.pos, &v.cigar, v.flag);
                        let mate = if primers && mate[i] > 0 { near(&vs[i + mate[i] as usize]) } else { 0 };
                        e.names.add(rest, if primers { both(near(v), v.flag, mate) } else { [0; 2] })
                    }
                    h[22].extend(raw.to_le_bytes());
                    h[19].extend(tile.to_le_bytes());
                    h[20].extend(x.to_le_bytes());
                    h[21].extend(y.to_le_bytes())
                }
            }
            if mate[i] < 0 {
                source[i] = source[(i as i32 + mate[i]) as usize]
            }
            h[26].extend(raw.to_le_bytes());
            let mut calc = None;
            sig.clear();
            for (k, val) in bam::tags(v.tags) {
                if o.drop_tags.iter().any(|d| d.as_bytes() == &k[..2]) {
                    continue;
                }
                sig.extend(k);
                let mapped = v.flag & 4 == 0 && !v.cigar.is_empty();
                let z = &val[..val.len() - 1];
                let t = [k[0], k[1]];
                if &t == b"MD"
                    && k[2] == b'Z'
                    && mapped
                    && calc
                        .get_or_insert_with(|| {
                            md_nm(rf, v.tid, v.pos, &v.cigar, if fix.is_some() { &seen } else { &sq })
                        })
                        .0
                        == z
                {
                    der |= D_MD;
                    continue;
                }
                if &t == b"NM"
                    && isint(k[2])
                    && mapped
                    && calc
                        .get_or_insert_with(|| {
                            md_nm(rf, v.tid, v.pos, &v.cigar, if fix.is_some() { &seen } else { &sq })
                        })
                        .1 as i64
                        == num(&k, val)
                {
                    der |= D_NM;
                    continue;
                }
                if &t == b"MC" && k[2] == b'Z' && m.is_some_and(|m| cigar_str(&m.cigar) == z) {
                    der |= D_MC;
                    continue;
                }
                if k == *b"RGZ" && from.group(source[i]) == Some(val) {
                    der |= D_RG;
                    continue;
                }
                if &t == b"AS"
                    && isint(k[2])
                    && mapped
                    && score(rf, v.tid, v.pos, &v.cigar, if fix.is_some() { &seen } else { &sq }) == num(&k, val)
                {
                    der |= D_AS;
                    continue;
                }
                if &t == b"MQ" && isint(k[2]) && m.is_some_and(|m| m.mapq as i64 == num(&k, val)) {
                    der |= D_MQ;
                    continue;
                }
                if isint(k[2]) {
                    let j = e.int.iter().position(|x| x.0 == t).unwrap_or_else(|| {
                        e.int.push((t, vec![]));
                        e.int.len() - 1
                    });
                    let c = &mut e.int[j].1;
                    c.resize(i, i32::MIN);
                    c.push(num(&k, val) as i32)
                } else {
                    let j = e.rag.iter().position(|x| x.0 == t).unwrap_or_else(|| {
                        e.rag.push((t, Column::default()));
                        e.rag.len() - 1
                    });
                    let c = &mut e.rag[j].1;
                    c.0.resize(i, 0);
                    c.0.push(val.len() as u32);
                    c.1.extend(val)
                }
            }
            let si = match e.set.0.get(&sig) {
                Some(&x) => x,
                None => {
                    let x = e.set.1.len() as u16;
                    e.set.0.insert(sig.clone(), x);
                    e.set.1.push(sig.clone());
                    x
                }
            };
            e.hot[8].extend(si.to_le_bytes());
            e.hot[9].push(der);
        }
        for x in &mut e.int {
            x.1.resize(e.n, i32::MIN)
        }
        for x in &mut e.rag {
            x.1 .0.resize(e.n, 0)
        }
        let (mut ps, mut fs, mut ms) = (vec![], vec![], vec![]);
        for i in 0..e.n {
            ps.push(i32at(&e.hot[0], 4 * i));
            fs.push(u16at(&e.hot[1], 2 * i));
            ms.push(i32at(&e.hot[7], 4 * i) as u32)
        }
        if by_fragment {
            let p = Place::encode(&ps, &fs, &ms, recs.first().is_none_or(|r| i32at(r, 0) >= 0))
                .unwrap_or_else(|| Place::listed(ps, fs, ms));
            for (o, d) in e.hot[34..42].iter_mut().zip(p.columns()) {
                *o = d
            }
        } else {
            let c = pair_codes(&ps, &fs, &ms, dist);
            for i in 0..e.n {
                if c[i] == 255 {
                    e.hot[32].extend(fs[i].to_le_bytes());
                    e.hot[33].extend(ms[i].to_le_bytes())
                }
            }
            e.hot[31] = c;
        }
        e
    }
}

/// Where a ragged column stands at every chunk edge.
#[derive(Default)]
pub(crate) struct Edge {
    pub t: u64,
    row: usize,
    pub out: Vec<u64>,
}
impl Edge {
    pub fn feed(&mut self, v: impl Iterator<Item = u64>) {
        for x in v {
            if self.row.is_multiple_of(RC) {
                self.out.push(self.t)
            }
            self.t += x;
            self.row += 1
        }
    }
}

/// A path or link for messages, without the signature of a link.
fn shown(p: &Path) -> String {
    crate::remote::public(&p.to_string_lossy()).to_string()
}
/// Shell commands that sort these files into the folder `sorted`. The file names stay, because they name the samples.
fn sort_commands(files: &[&String]) -> String {
    let quote = |s: &str| {
        let plain = |c: char| c.is_ascii_alphanumeric() || "/._-+:\\".contains(c);
        if s.chars().all(plain) {
            s.to_string()
        } else {
            format!("\"{s}\"")
        }
    };
    let one = |f: &&String| {
        let name = f.rsplit(['/', '\\']).next().unwrap();
        format!("  samtools sort -@ 4 -o {} {}", quote(&format!("sorted/{name}")), quote(f))
    };
    ["  mkdir sorted".to_string()].into_iter().chain(files.iter().map(one)).collect::<Vec<_>>().join("\n")
}
/// BAM files into a store. Files that are not sorted by position are sorted on the way, with a note.
pub fn convert(bams: &[PathBuf], to: Target, o: &Opts) -> Vec<(String, usize)> {
    let batch = (4 * rayon::current_num_threads() / bams.len().max(1)).clamp(1, 64);
    let mut src: Vec<Source> = bams.iter().map(|b| Source::bam(b, batch, o.drop_duplicates)).collect();
    let names: Vec<String> = bams.iter().map(|b| stem(b)).collect();
    let sorted: Vec<bool> = src.par_iter_mut().map(|s| s.sorted()).collect();
    let files: Vec<&String> = src.iter().zip(&sorted).filter(|x| !x.1).map(|x| &x.0.name).collect();
    if files.is_empty() {
        return run(src, &names, to, o);
    }
    let what = format!(
        "{} of {} BAM files are not sorted by position:\n  {}",
        files.len(),
        bams.len(),
        files.iter().map(|f| f.as_str()).collect::<Vec<_>>().join("\n  ")
    );
    let how = sort_commands(&files);
    assert!(!o.names, "{what}\nThe exact mode keeps the order of the reads, so sort them first:\n{how}");
    eprintln!("warning: {what}\nSorting them now. This takes extra time and disk space on every conversion. To sort them once:\n{how}");
    let temp = Temp::create(to.store(), o);
    let src = src
        .into_iter()
        .zip(sorted)
        .enumerate()
        .map(|(i, (s, ok))| if ok { s } else { s.sort(temp.0.join(i.to_string()), o.sort_bytes) })
        .collect();
    run(src, &names, to, o)
}
pub fn run(mut src: Vec<Source>, names: &[String], to: Target, o: &Opts) -> Vec<(String, usize)> {
    let mut clock = Clock::new();
    let (known, rf) = (to.known(), to.genome());
    clock.lap("load the genome");
    let ns = src.len();
    let order: Vec<(String, usize)> = src[0].refs.iter().map(|r| (r.0.clone(), r.1 as usize)).collect();
    for (i, n) in names.iter().enumerate() {
        assert!(
            !names[..i].contains(n),
            "two samples are called {n}: samples are named after their files, so rename one"
        )
    }
    for s in &src {
        assert!(
            s.refs.iter().map(|r| (&r.0, r.1 as usize)).eq(order.iter().map(|r| (&r.0, r.1))),
            "{} was aligned to another genome, or lists its contigs in another order, than {}",
            s.name,
            src[0].name
        )
    }
    if known.is_some() {
        let same = (0..rf.names.len())
            .map(|t| (&rf.names[t], rf.start[t + 1] - rf.start[t]))
            .eq(order.iter().map(|r| (&r.0, r.1)));
        assert!(
            same,
            "{} was aligned to another genome than the store, or lists its contigs in another order",
            src[0].name
        )
    }
    // reads are sorted in the order of the BAM header, so the genome follows that order
    if rf.names.iter().ne(order.iter().map(|r| &r.0)) {
        assert!(
            !matches!(o.policy, Quals::Sites { .. }),
            "--qual=sites needs a FASTA with its contigs in the same order as the BAMs"
        )
    }
    let mut rf = if known.is_some() { rf } else { rf.reorder(&order) };
    let glen = rf.seq.len();
    // genome windows, plus one last window for reads with no position
    let mut win0 = vec![0usize];
    for t in 0..rf.names.len() {
        let l = rf.start[t + 1] - rf.start[t];
        win0.push(win0[t] + l.div_ceil(o.window))
    }
    let nw = win0[rf.names.len()] + 1;
    let (w0, ow) = (win0.clone(), o.window);
    let of = move |r: &[u8]| {
        let t = i32at(r, 0);
        if t < 0 {
            nw - 1
        } else {
            w0[t as usize] + i32at(r, 4).max(0) as usize / ow
        }
    };
    let starts = rf.start.clone();
    let span = |w: usize| -> (usize, usize) {
        if w >= nw - 1 {
            return (glen, glen);
        }
        let t = win0.partition_point(|&x| x <= w) - 1;
        let a = starts[t] + (w - win0[t]) * o.window;
        (a, (a + o.window).min(starts[t + 1]))
    };
    src.par_iter_mut().for_each(|s| s.probe(2000));
    let l = o.read_len.unwrap_or_else(|| {
        let v: Vec<usize> = src.iter().flat_map(|s| &s.q).map(|r| i32at(r, 16) as usize).collect();
        let (lo, hi) = (*v.iter().min().expect("no reads"), *v.iter().max().unwrap());
        if lo == hi {
            hi
        } else {
            hi + hi / 10 + 8
        }
    });
    // reads of varying length got headroom above
    assert!(l <= 1000, "only short reads (up to 1,000 bases) are supported");
    let dist = {
        let mut d: Vec<i32> = src
            .iter()
            .flat_map(|s| &s.q)
            .filter(|r| matches!(u16at(r, 14), 99 | 163))
            .map(|r| i32at(r, 24) - i32at(r, 4))
            .collect();
        d.sort_unstable();
        d.get(d.len() / 2).copied().unwrap_or(0) as i64
    };
    let frags = o.profile != Profile::Open && fragments_are_smaller(&src, dist);
    let (usual, common) = usual_quality(&src);
    // the cohort can only judge its own reads when enough of them overlap
    let stored = known.map_or(0.0, |k| (k.n_reads() * k.cycles) as f64);
    let depth = (src.iter().map(|s| s.bases).sum::<f64>() + stored) / glen as f64;
    let small = o.auto_fallback && depth < 10.0;
    if small {
        eprintln!("note: only about {depth:.0} pooled reads per position, so all qualities are kept and no bases are corrected (ask for --qual=auto or --correct to override)")
    }
    let exact = Quals::Exact;
    let asked = if small { &exact } else { &o.policy };
    let policy_text = if small { "exact".to_string() } else { o.policy_text.clone() };
    let correct = if small { None } else { o.correct };
    let (auto, min, below) = if let Quals::Auto { min, below } = asked { (true, *min, *below) } else { (false, 3, 0) };
    let pass = o.consensus || correct.is_some() || auto;
    let bits = if pass { glen / 64 + 1 } else { 0 };
    let mut fix = Fix {
        pile: Pile::default(),
        vary: vec![0u64; bits],
        alt: [vec![0u64; bits], vec![0u64; bits]],
        seen: vec![[0; 2]; 94],
        err: [0.0; 94],
        usual: common,
        min_p: correct.unwrap_or(2.0),
        on: correct.is_some(),
        log: o.undo_log,
    };
    if let Some(known) = known.filter(|_| pass) {
        // positions that are known to vary stay so, with the same second base
        let k = known.sites();
        for (&p, &alt) in k.at.iter().zip(&k.second) {
            fix.varies(p, alt)
        }
        for (q, rate) in known.error_rates() {
            fix.seen[q] = [1 << 20, (rate * (1u64 << 20) as f64) as u64]
        }
    }
    // the same positions, for telling them from new ones
    let old = if known.is_some() { fix.vary.clone() } else { vec![] };
    let mut keep = Quals::Sites { keep: if auto { fix.vary.clone() } else { vec![] }, below };
    let (mut patch, mut sites): (Vec<(usize, u8)>, Vec<usize>) = (vec![], vec![]);
    let mut alts: Vec<u8> = vec![];
    // ---- arrays ----
    let mut st = Store::create(to.out(), o.profile);
    st.shard_bytes = o.shard_bytes;
    let none = json!({});
    let coded = o.profile != Profile::Open;
    // where the cohort varies, a read stores the branch it takes; its position already says which sites it crosses
    let graph = coded && pass;
    let mut arrs: Vec<Option<Arr>> = HOT
        .iter()
        .map(|k| {
            if k.starts_with('#') {
                return None;
            }
            let (g, n) = k.split_once('/').unwrap();
            if *k == "reads/qual" {
                let mut a = Arr::new(
                    k,
                    "uint8",
                    Some(l),
                    RC,
                    Kind::Qual,
                    json!(255),
                    &["read", "cycle"],
                    json!({"long_name":"base quality in sequencing order","missing_value":255}),
                );
                a.hold = o.profile == Profile::Fast || (o.profile == Profile::Archive && o.prior);
                return Some(a);
            }
            let (dt, ch, dim) = match (g, n) {
                ("reads", "pos") => ("int32", WC, "read"),
                ("mate", "fragment") => ("uint64", WC, "mate_exception"),
                ("mate", _) => ("int32", WC, "mate_exception"),
                ("reads", "cigar_id" | "mate_fwd") => ("uint32", WC, "read"),
                ("reads", "mapq" | "derived" | "pair_code") => ("uint8", WC, "read"),
                ("reads", _) => ("uint16", WC, "read"),
                ("pairs", "flag") => ("uint16", WC, "pair_exception"),
                ("pairs", _) => ("uint32", WC, "pair_exception"),
                // neighbouring fragments of a deep sample share few patterns here, and small chunks adapt better
                ("templates", "run_id") => ("uint16", RC, "template"),
                ("templates", "x" | "y") => ("uint32", WC, "template"),
                ("templates", "lane") => ("uint8", WC, "template"),
                ("templates", "name_bytes") => ("uint8", EC, "name_byte"),
                ("templates", _) => ("uint16", WC, "template"),
                ("corrections", "count") => ("uint16", WC, "read"),
                ("corrections", "off") => ("uint16", EC, "correction"),
                ("corrections", _) => ("uint8", EC, "correction"),
                ("sub", "off") => ("uint16", EC, "substitution"),
                ("sub", _) => ("uint8", EC, "substitution"),
                ("fragments", "start") => ("int32", WC, "fragment"),
                ("fragments", "insert") => ("uint16", WC, "fragment"),
                ("fragments", _) => ("uint8", WC, "fragment"),
                ("extra", "off") => ("uint16", EC, "extra"),
                ("extra", _) => ("uint8", EC, "extra"),
                ("branch", _) => ("uint8", EC, "crossing"),
                ("singles", "pos") => ("int32", WC, "single"),
                ("singles", "flag") => ("uint16", WC, "single"),
                ("singles", _) => ("uint32", WC, "single"),
                ("order", "row") => ("uint32", WC, "reordered"),
                ("order", _) => ("uint16", WC, "reordered"),
                ("ambiguous", "read") => ("uint64", WC, "ambiguous_base"),
                ("ambiguous", "offset") => ("uint16", WC, "ambiguous_base"),
                ("ambiguous", _) => ("uint8", WC, "ambiguous_base"),
                _ => ("uint8", EC, "literal_base"),
            };
            let mut a = Arr::new(k, dt, None, ch, Kind::Plain, json!(0), &[dim], none.clone());
            if matches!(*k, "reads/flag" | "reads/mate_fwd") {
                a.stored = !coded
            }
            if *k == "reads/pos" {
                a.stored = !frags
            }
            if matches!(*k, "reads/pair_code" | "pairs/flag" | "pairs/mate_fwd") {
                a.stored = coded && !frags;
                a.hashed = false
            }
            if matches!(*k, "reads/n_sub" | "sub/off" | "sub/base") {
                a.stored = !graph
            }
            if matches!(*k, "reads/n_extra" | "extra/off" | "extra/base" | "branch/allele") {
                a.stored = graph;
                a.hashed = false
            }
            // run, lane and read group in one number; stock tools also find run and lane by themselves in the open profile
            if matches!(*k, "templates/run_id" | "templates/lane") {
                a.stored = !coded
            }
            if *k == "templates/source" {
                a.hashed = false
            }
            // stored in a smaller form by `Names`
            if matches!(k.strip_prefix("templates/"), Some("tile" | "x" | "y" | "name_len" | "name_bytes")) {
                a.stored = !coded
            }
            if matches!(g, "fragments" | "singles" | "order") {
                a.stored = frags;
                a.hashed = false
            }
            Some(a)
        })
        .collect();
    let ix = |n: &str| HOT.iter().position(|x| *x == n).unwrap();
    let mut ints: Vec<([u8; 2], Arr)> = vec![];
    let mut texts: Vec<Text> = vec![];
    let mut few: Vec<([u8; 2], Arr, Edge)> = vec![];
    let mut sizes: Vec<(String, usize)> = vec![];
    let mut edges: Vec<(&str, usize, Edge)> = [
        if graph { ("extra", ix("reads/n_extra")) } else { ("sub", ix("reads/n_sub")) },
        ("lit", ix("#lit")),
        ("template", ix("#tmpl")),
        ("mate", ix("reads/derived")),
        ("name", ix("#name")),
        ("fix", ix("corrections/count")),
        ("pair", ix("reads/pair_code")),
    ]
    .into_iter()
    .map(|(n, i)| (n, i, Edge::default()))
    .collect();
    let (mut cdict, mut sdict, mut pdict): (Dict<Vec<u32>, u32>, Dict<Vec<u8>, u16>, Dict<Vec<u8>, u16>) =
        Default::default();
    let mut links: Vec<HashMap<Vec<u8>, u64>> = vec![HashMap::new(); ns];
    let rgs: Vec<Vec<u8>> = src
        .iter()
        .map(|b| {
            b.header
                .split("\tID:")
                .nth(1)
                .map_or(vec![], |x| x.split(['\t', '\n']).next().unwrap().bytes().chain([0]).collect())
        })
        .collect();
    let use_groups = !o.drop_tags.iter().any(|d| d == "RG");
    let mut sources: Vec<Sources> =
        src.iter().map(|s| Sources::new(s.q.iter().map(|r| view(r)).map(|v| (v.name, v.tags)), use_groups)).collect();
    let mut called = (o.names && coded).then(|| {
        let first: Vec<Vec<View>> = src.iter().map(|s| s.q.iter().map(|r| view(r)).collect()).collect();
        Names::new(&rf, &first)
    });
    let primers = called.as_ref().is_some_and(|n| n.like.iter().any(|&x| x > 0));
    let mut ends = false; // a name of the open profile has a run and more than the usual fields
    let mut read_ptr = vec![0u64];
    let mut cellp: [Vec<u64>; 3] = [vec![0], vec![0], vec![0]];
    let mut cellt = [0u64; 3];
    let (mut branches, mut crossed) = (vec![0u64], 0u64);
    let (mut nread, mut nt) = (0u64, 0u64);
    let mut ahead: VecDeque<Vec<Vec<Vec<u8>>>> = VecDeque::new();
    let (mut loaded, mut piled, mut done) = (0usize, 0usize, 0usize);
    let load = |src: &mut Vec<Source>, w: usize| -> Vec<Vec<Vec<u8>>> {
        src.par_iter_mut().map(|s| s.window(w, &of)).collect()
    };
    let reach = |rf: &Reference, r: &[Vec<Vec<u8>>]| -> usize {
        r.par_iter()
            .flat_map_iter(|f| f.iter())
            .filter(|r| i32at(r, 0) >= 0)
            .map(|r| {
                let v = view(r);
                (rf.start[v.tid as usize] + (v.pos.max(0) + ref_span(&v.cigar)) as usize)
                    .min(rf.start[v.tid as usize + 1])
            })
            .max()
            .unwrap_or(0)
    };
    clock.lap("probe the files");
    let mut rest = Rest::default();
    let mut soon: Option<Step> = None;
    let mut w = 0;
    loop {
        while loaded <= w && w < nw - 1 {
            let r = load(&mut src, loaded);
            ahead.push_back(r);
            loaded += 1
        }
        if pass && w < nw - 1 {
            // look ahead until every position these reads touch has been seen by the whole cohort
            fix.pile.forget(span(w).0);
            let end = reach(&rf, &ahead[0]).max(span(w).1);
            loop {
                while piled < loaded {
                    let r = &ahead[piled - w];
                    let e = reach(&rf, r).max(span(piled).1);
                    fix.pile.add(r, &rf, e);
                    if let Some(k) = known.filter(|_| piled < nw - 1) {
                        fix.pile.recall(k, piled..piled + 1, e)
                    }
                    piled += 1
                }
                if loaded == nw - 1 || span(loaded - 1).1 >= end {
                    break;
                }
                let r = load(&mut src, loaded);
                ahead.push_back(r);
                loaded += 1
            }
            let to = span(loaded - 1).1.max(done);
            for (p, b, vary) in fix.pile.call(&rf, done, to, min, &old) {
                if let Some(b) = b {
                    patch.push((p, b));
                    rf.code[p] = b
                }
                if let Some(alt) = vary {
                    sites.push(p);
                    alts.push(alt);
                    fix.varies(p, alt);
                    if let Quals::Sites { keep, .. } = &mut keep {
                        if auto {
                            keep[p / 64] |= 1 << (p % 64)
                        }
                    }
                }
            }
            done = to;
            if fix.on {
                fix.calibrate(&ahead[0], &rf)
            }
        }
        clock.lap("study the cohort");
        let tail = w == nw - 1;
        let Step { first, recs, open, end } = if tail {
            soon.take().unwrap_or_else(|| rest.next(&mut src))
        } else {
            Step { first: 0, recs: ahead.pop_front().unwrap(), open: false, end: false }
        };
        if piled <= w {
            piled = w + 1
        }
        let policy = if auto { &keep } else { asked };
        let fx = if fix.on { Some(&fix) } else { None };
        let mut cells: Vec<Cell> = recs
            .into_par_iter()
            .zip(&mut sources[first..])
            .enumerate()
            .map(|(s, (r, from))| {
                let s = first + s;
                Cell::build(
                    &r,
                    &rf,
                    from,
                    o,
                    policy,
                    fx,
                    if graph { Some(&fix) } else { None },
                    l,
                    usual[s],
                    dist,
                    frags,
                    &links[s],
                    called.is_some(),
                    primers,
                )
            })
            .collect(); // each rat's records are freed on the thread that used them
        clock.lap("build columns");
        // join: shared dictionaries, final fragment numbers
        let maps: Vec<(Vec<u32>, Vec<u16>, Vec<u16>)> = cells
            .iter()
            .map(|c| {
                let a = c
                    .cig
                    .1
                    .iter()
                    .map(|k| match cdict.0.get(k) {
                        Some(&x) => x,
                        None => {
                            let x = cdict.1.len() as u32;
                            cdict.0.insert(k.clone(), x);
                            cdict.1.push(k.clone());
                            x
                        }
                    })
                    .collect();
                let g = |d: &mut Dict<Vec<u8>, u16>, k: &Vec<u8>| match d.0.get(k) {
                    Some(&x) => x,
                    None => {
                        let x = d.1.len() as u16;
                        d.0.insert(k.clone(), x);
                        d.1.push(k.clone());
                        x
                    }
                };
                (
                    a,
                    c.set.1.iter().map(|k| g(&mut sdict, k)).collect(),
                    c.pre.1.iter().map(|k| g(&mut pdict, k)).collect(),
                )
            })
            .collect();
        let before = nread as usize;
        let (mut t0, mut r0) = (vec![0u64; ns], vec![0u64; ns]);
        for (s, c) in cells.iter_mut().enumerate() {
            let ends = !open || s + 1 < maps.len();
            if frags {
                // `order/row` counts from the start of the cell, which may lie in an earlier piece
                let from = (nread - read_ptr[read_ptr.len() - 1]) as u32;
                if from > 0 {
                    c.hot[40] =
                        c.hot[40].chunks_exact(4).flat_map(|x| (i32at(x, 0) as u32 + from).to_le_bytes()).collect()
                }
                for ((p, t), (h, w)) in cellp.iter_mut().zip(&mut cellt).zip([(36, 1), (38, 2), (41, 2)]) {
                    *t += (c.hot[h].len() / w) as u64;
                    if ends {
                        p.push(*t)
                    }
                }
            }
            crossed += c.hot[45].len() as u64;
            if ends {
                branches.push(crossed)
            }
            t0[s] = nt;
            r0[s] = nread;
            nt += c.nt as u64;
            nread += c.n as u64;
            if ends {
                read_ptr.push(nread)
            }
            for (k, i) in &c.links {
                links[first + s].insert(k.clone(), t0[s] + *i as u64);
            }
        }
        let n = nread as usize - before;
        clock.lap("merge dictionaries (serial)");
        let mut hot: Vec<Vec<u8>> = (0..H)
            .into_par_iter()
            .map(|h| {
                let mut o = Vec::with_capacity(cells.iter().map(|c| c.hot[h].len()).sum());
                for (s, c) in cells.iter().enumerate() {
                    let d = &c.hot[h];
                    let m = &maps[s];
                    match HOT[h] {
                        "reads/cigar_id" => {
                            for x in d.chunks_exact(4) {
                                o.extend(m.0[u32::from_le_bytes(x.try_into().unwrap()) as usize].to_le_bytes())
                            }
                        }
                        "reads/tag_set" => {
                            for x in d.chunks_exact(2) {
                                o.extend(m.1[u16at(x, 0) as usize].to_le_bytes())
                            }
                        }
                        "templates/run_id" => {
                            for x in d.chunks_exact(2) {
                                let v = u16at(x, 0);
                                o.extend(if v == u16::MAX { v } else { m.2[v as usize] }.to_le_bytes())
                            }
                        }
                        "mate/fragment" => {
                            for x in d.chunks_exact(8) {
                                let v = u64::from_le_bytes(x.try_into().unwrap());
                                o.extend(if v & NEW != 0 { t0[s] + (v & !NEW) } else { v }.to_le_bytes())
                            }
                        }
                        "ambiguous/read" => {
                            for x in d.chunks_exact(8) {
                                o.extend((r0[s] + u64::from_le_bytes(x.try_into().unwrap())).to_le_bytes())
                            }
                        }
                        _ => o.extend_from_slice(d),
                    }
                }
                o
            })
            .collect();
        clock.lap("join columns");
        if let Some(names) = &mut called {
            let samples: Vec<_> = cells.iter().enumerate().map(|(s, c)| (first + s, &c.names)).collect();
            let h = |n: &str| &hot[ix(n)][..];
            let (run, tile, x, y) = (h("templates/run_id"), h("templates/tile"), h("templates/x"), h("templates/y"));
            let (len, text) = (h("templates/name_len"), h("templates/name_bytes"));
            let kept = names.push(&st, &Window { run, runs: &pdict.1, tile, x, y, len, text, samples: &samples });
            // where the text of a read starts depends on what is still kept as text
            let mut kept = kept.into_iter();
            hot[ix("#name")] =
                h("#tmpl").iter().flat_map(|&t| if t > 0 { kept.next().unwrap() } else { 0 }.to_le_bytes()).collect();
            clock.lap("names")
        } else if o.names {
            let (run, len) = (&hot[ix("templates/run_id")], &hot[ix("templates/name_len")]);
            ends |= run.chunks_exact(2).zip(len.chunks_exact(2)).any(|(r, n)| r != [255, 255] && n != [0, 0])
        }
        edges.par_iter_mut().for_each(|(name, h, e)| {
            let d = &hot[*h];
            match *name {
                "sub" | "extra" | "name" | "fix" => e.feed(d.chunks_exact(2).map(|x| u16at(x, 0) as u64)),
                "lit" => e.feed(d.chunks_exact(4).map(|x| i32at(x, 0) as u64)),
                "template" => e.feed(d.iter().map(|&x| x as u64)),
                "mate" => e.feed(d.iter().map(|&x| (x & D_MATE == 0) as u64)),
                _ => e.feed(d.iter().map(|&x| (x == 255) as u64)),
            }
        });
        for t in cells.iter().flat_map(|c| c.int.iter().map(|x| x.0)) {
            if !ints.iter().any(|x| x.0 == t) {
                let mut a = Arr::new(
                    &format!("tags/{}", String::from_utf8_lossy(&t)),
                    "int32",
                    None,
                    RC,
                    Kind::Plain,
                    json!(i32::MIN),
                    &["read"],
                    none.clone(),
                );
                let mut k = before;
                while k > 0 {
                    let m = k.min(1 << 20);
                    a.push(&st, &i32::MIN.to_le_bytes().repeat(m));
                    k -= m
                }
                if coded {
                    a.stored = false;
                    let mut v = Arr::new(
                        &format!("tags/{}_values", String::from_utf8_lossy(&t)),
                        "uint32",
                        None,
                        RC,
                        Kind::Plain,
                        json!(0),
                        &[&format!("{}_value", String::from_utf8_lossy(&t))],
                        json!({"long_name":"signed 32-bit values, only for reads where the tag cannot be recomputed"}),
                    );
                    v.hashed = false;
                    let mut e = Edge::default();
                    e.feed(std::iter::repeat_n(0, before));
                    few.push((t, v, e))
                }
                ints.push((t, a))
            }
        }
        for t in cells.iter().flat_map(|c| c.rag.iter().map(|x| x.0)) {
            if !texts.iter().any(|x| x.tag == t) {
                texts.push(Text::new(&st, t, coded, before, &rf.names))
            }
        }
        clock.lap("index");
        // the codec tables are learned from the first reads and then fixed
        let mut pushed = false;
        let q = arrs[ix("reads/qual")].as_mut().unwrap();
        if q.hold {
            q.push(&st, &hot[ix("reads/qual")]);
            if q.raw().len() / l >= 40_000 || end {
                let nr = q.raw().len() / l;
                let step = (nr / 40_000).max(1);
                let sample: Vec<u8> = q.raw().chunks(l).step_by(step).flatten().copied().collect();
                if o.profile == Profile::Fast {
                    let f = Fast::train(&sample, l);
                    let n = st.array(
                        "models/qual_fast",
                        "uint8",
                        &f.to_bytes(),
                        None,
                        1 << 20,
                        Kind::Plain,
                        json!(0),
                        &["model_byte"],
                        json!({"codec":"seqzarr.qualfast","alphabet":f.alpha,"id":model_id(&f.to_bytes(), &f.alpha)}),
                    );
                    sizes.push(("models/qual_fast".into(), n));
                    st.fast = Some(f)
                } else {
                    let (p, a) = qual_train(&sample, l);
                    let pb = p.to_bytes();
                    let n = st.array(
                        "models/qual_prior",
                        "uint8",
                        &pb,
                        None,
                        1 << 20,
                        Kind::Plain,
                        json!(0),
                        &["model_byte"],
                        json!({"codec":"seqzarr.qual","alphabet":a,"id":model_id(&pb, &a)}),
                    );
                    sizes.push(("models/qual_prior".into(), n));
                    st.prior = Some((QualPrior::from_bytes(&pb), a))
                }
                q.hold = false
            }
            pushed = true;
        }
        // compress and write this window while the next one is being read
        let quals = &hot[ix("reads/qual")];
        let (_, next) = rayon::join(
            || {
                arrs.par_iter_mut().enumerate().for_each(|(h, a)| {
                    if let Some(a) = a {
                        if HOT[h] != "reads/qual" {
                            a.push(&st, &hot[h])
                        } else if !pushed {
                            a.push(&st, quals)
                        }
                    }
                });
                ints.par_iter_mut().for_each(|(t, a)| {
                    let mut d = Vec::with_capacity(n * 4);
                    for c in &cells {
                        match c.int.iter().find(|x| x.0 == *t) {
                            Some(x) => d.extend(x.1.iter().flat_map(|v| v.to_le_bytes())),
                            None => d.extend(i32::MIN.to_le_bytes().repeat(c.n)),
                        }
                    }
                    a.push(&st, &d)
                });
                few.par_iter_mut().for_each(|(t, a, e)| {
                    for c in &cells {
                        if let Some(x) = c.int.iter().find(|x| x.0 == *t) {
                            a.push(
                                &st,
                                &x.1.iter()
                                    .filter(|&&v| v != i32::MIN)
                                    .flat_map(|v| v.to_le_bytes())
                                    .collect::<Vec<u8>>(),
                            );
                            e.feed(x.1.iter().map(|&v| (v != i32::MIN) as u64))
                        } else {
                            e.feed(std::iter::repeat_n(0, c.n))
                        }
                    }
                });
                texts.par_iter_mut().for_each(|t| {
                    let c: Vec<_> =
                        cells.iter().map(|c| (c.n, c.rag.iter().find(|x| x.0 == t.tag).map(|x| &x.1))).collect();
                    t.push(&st, &c)
                })
            },
            // judging a window needs the one after it, so stay two ahead when the cohort is studied
            || {
                if end {
                    (None, None)
                } else if w + 1 >= nw - 1 {
                    (None, Some(rest.next(&mut src)))
                } else if loaded < nw - 1 && loaded <= w + 1 + pass as usize {
                    (Some(load(&mut src, loaded)), None)
                } else {
                    (None, None)
                }
            },
        );
        if let Some(r) = next.0 {
            ahead.push_back(r);
            loaded += 1
        }
        soon = next.1;
        cells.into_par_iter().for_each(drop);
        hot.into_par_iter().for_each(drop);
        clock.lap("compress, write, read ahead");
        if end {
            break;
        }
        w += !tail as usize
    }
    // ---- finish ----
    if o.drop_duplicates {
        match src.iter().map(|s| s.skipped).sum::<u64>() {
            0 => {
                eprintln!("note: no read is marked as a duplicate; mark them first, for example with samtools markdup")
            }
            n => eprintln!("note: left out {n} reads marked as duplicates"),
        }
    }
    let q = arrs[ix("reads/qual")].as_mut().unwrap();
    assert!(!q.hold); // a column that never changes is one attribute, not an array
    let fixed_len = arrs[ix("reads/length")].as_ref().unwrap().constant().map(|x| u16at(x, 0));
    if fixed_len.is_some() {
        arrs[ix("reads/length")] = None
    }
    // samples from a single lane and read group: the table in headers/sources says it all
    if arrs[ix("templates/source")].as_ref().unwrap().constant() == Some(&[0, 0]) {
        arrs[ix("templates/source")] = None
    }
    for a in arrs.into_iter().flatten().chain(ints.into_iter().map(|x| x.1)) {
        if let Some(p) = a.name_if_used() {
            let n = a.close(&mut st);
            if n > 0 {
                sizes.push((p, n))
            }
        }
    }
    let b64 = |v: &[u64]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
    let mut hidden = |n: String, d: &[u8]| {
        let mut a = Arr::new(&n, "uint64", None, RC, Kind::Plain, json!(0), &["read_chunk"], none.clone());
        a.hashed = false;
        a.push(&st, d);
        let k = a.close(&mut st);
        sizes.push((n, k))
    };
    let mut tail = vec![];
    for (t, a, e) in few {
        let n = a.name_if_used().unwrap_or_else(|| {
            let _ = t;
            String::new()
        });
        if !n.is_empty() {
            hidden(format!("{n}_at"), &b64(&e.out));
            tail.push((n, a))
        }
    }
    for (n, a) in tail {
        let k = a.close(&mut st);
        sizes.push((n, k))
    }
    macro_rules! put {
        ($p:expr, $dt:expr, $d:expr, $ch:expr, $f:expr, $dim:expr, $at:expr) => {{
            let n = st.array($p, $dt, $d, None, $ch, Kind::Plain, json!($f), &[$dim], $at);
            sizes.push(($p.to_string(), n));
        }};
    }
    for t in texts {
        sizes.extend(t.close(&mut st))
    }
    let coded_names = called.is_some();
    let about_names = called.map_or(Value::Null, |n| {
        let (s, v) = n.close(&mut st, &pdict.1);
        sizes.extend(s);
        v
    });
    put!(
        "index/read_ptr",
        "uint64",
        &b64(&read_ptr),
        1024,
        0,
        "cell_edge",
        json!({"order":"window, sample","n_window":nw,"n_sample":ns})
    );
    // small helpers for readers that must not load whole columns; they follow from other arrays, so the content ID skips them
    let mut quiet = |name: &str, dt: &str, d: &[u8], chunk: usize, dim: &str, what: &str| {
        let mut a = Arr::new(name, dt, None, chunk, Kind::Plain, json!(0), &[dim], json!({"long_name":what}));
        a.hashed = false;
        a.push(&st, d);
        let n = a.close(&mut st);
        sizes.push((name.into(), n))
    };
    let every: Vec<u64> = read_ptr.iter().copied().step_by(1024).collect();
    quiet("index/read_ptr_coarse", "uint64", &b64(&every), 65536, "read_ptr_chunk", "every 1024th value of read_ptr");
    let blocks = glen.div_ceil(crate::genome::BLOCK) + 1;
    for (name, at) in [("site", sites.clone()), ("patch", patch.iter().map(|x| x.0).collect())] {
        if !at.is_empty() {
            let p: Vec<u64> =
                (0..blocks).map(|b| at.partition_point(|&p| p < b * crate::genome::BLOCK) as u64).collect();
            quiet(
                &format!("index/{name}_ptr"),
                "uint64",
                &b64(&p),
                4096,
                "genome_block_edge",
                "first entry in each block of 262,144 bases",
            )
        }
    }
    let (mut text, mut at) = (vec![], vec![0u64]);
    for b in &src {
        text.extend(b.header.bytes());
        at.push(text.len() as u64)
    }
    quiet("headers/text", "uint8", &text, 1 << 20, "header_byte", "BAM headers, one after another");
    // read groups as JSON: sample, library, platform, date
    let groups = json!(src
        .iter()
        .map(|b| b
            .header
            .lines()
            .filter(|l| l.starts_with("@RG"))
            .map(|l| l
                .split('\t')
                .skip(1)
                .filter_map(|f| f.split_once(':'))
                .flat_map(|(k, v)| {
                    let mut o = vec![(k.to_string(), json!(v))];
                    if k == "DT" {
                        if let Some(t) = epoch(v) {
                            o.push(("DT_epoch".into(), json!(t)))
                        }
                    }
                    o
                })
                .collect::<serde_json::Map<_, _>>())
            .collect::<Vec<_>>())
        .collect::<Vec<_>>());
    quiet(
        "headers/read_groups",
        "uint8",
        groups.to_string().as_bytes(),
        1 << 20,
        "json_byte",
        "read groups of every sample, as JSON text",
    );
    let run = |r: &[u8]| pdict.0.get(r).copied().unwrap_or(u16::MAX);
    let table = json!(sources.iter().map(|s| s.json(run)).collect::<Vec<_>>());
    let mut a = Arr::new(
        "headers/sources",
        "uint8",
        None,
        1 << 20,
        Kind::Plain,
        json!(0),
        &["json_byte"],
        json!({"long_name":"run number, lane and read group behind each value of templates/source, per sample, as JSON text"}),
    );
    // runs and lanes count towards the content ID by themselves; so do read groups, unless the header alone tells them
    a.hashed = sources.iter().zip(&rgs).any(|(s, g)| s.several(g));
    a.push(&st, table.to_string().as_bytes());
    let n = a.close(&mut st);
    sizes.push(("headers/sources".into(), n));
    let mut quiet = |name: &str, dt: &str, d: &[u8], chunk: usize, dim: &str, what: &str| {
        let mut a = Arr::new(name, dt, None, chunk, Kind::Plain, json!(0), &[dim], json!({"long_name":what}));
        a.hashed = false;
        a.push(&st, d);
        let n = a.close(&mut st);
        sizes.push((name.into(), n))
    };
    quiet("headers/ptr", "uint64", &b64(&at), 4096, "header_edge", "where each sample's header starts");
    for (k, _, e) in &edges {
        if e.out.is_empty() || (*k == "pair" && (!coded || frags)) {
            continue;
        }
        // pointers follow from the columns, and which ones exist depends on the profile: they are not part of the content ID
        let name = format!("index/{k}_ptr");
        let mut a = Arr::new(&name, "uint64", None, 1024, Kind::Plain, json!(0), &["read_chunk"], none.clone());
        a.hashed = false;
        a.push(&st, &b64(&e.out));
        let n = a.close(&mut st);
        sizes.push((name, n))
    }
    let mut cell_index: Vec<(&str, &Vec<u64>)> = vec![];
    if frags {
        cell_index.extend(["fragment", "single", "order"].into_iter().zip(&cellp))
    }
    if graph {
        cell_index.push(("branch", &branches))
    }
    for (n, p) in cell_index {
        {
            let mut a = Arr::new(
                &format!("index/{n}_ptr"),
                "uint64",
                None,
                1024,
                Kind::Plain,
                json!(0),
                &["cell_edge"],
                none.clone(),
            );
            a.hashed = false;
            a.push(&st, &b64(p));
            let k = a.close(&mut st);
            sizes.push((format!("index/{n}_ptr"), k))
        }
    }
    let mut cp = vec![0u64];
    let mut co = vec![];
    for x in &cdict.1 {
        co.extend(x.iter().flat_map(|y| y.to_le_bytes()));
        cp.push(co.len() as u64 / 4)
    }
    put!("dict/cigar_ptr", "uint64", &b64(&cp), 65536, 0, "cigar_edge", none.clone());
    put!("dict/cigar_op", "uint32", &co, 65536, 0, "cigar_op", none.clone());
    let contigs: Vec<Value> = (0..rf.names.len()).map(|t| json!({"name":rf.names[t],"length":rf.start[t+1]-rf.start[t],"crc32c":format!("{:08x}", crc32c::crc32c(&rf.seq[rf.start[t]..rf.start[t+1]]))})).collect();
    // genome offsets take 32 bits as long as that is enough
    let big = glen > 1 << 32;
    let offsets = |v: &mut dyn Iterator<Item = usize>| -> Vec<u8> {
        if big {
            v.flat_map(|p| (p as u64).to_le_bytes()).collect()
        } else {
            v.flat_map(|p| (p as u32).to_le_bytes()).collect()
        }
    };
    let wide = if big { "uint64" } else { "uint32" };
    if !patch.is_empty() {
        put!(
            "consensus/position",
            wide,
            &offsets(&mut patch.iter().map(|x| x.0)),
            4096,
            0,
            "patch",
            json!({"long_name":"genome offset where the cohort's most common base differs from the reference"})
        );
        put!("consensus/base", "uint8", &patch.iter().map(|x| x.1).collect::<Vec<u8>>(), 4096, 0, "patch", none.clone())
    }
    if !sites.is_empty() {
        put!(
            "consensus/variable_position",
            wide,
            &offsets(&mut sites.iter().copied()),
            4096,
            0,
            "site",
            json!({"long_name":"genome offset where reads of this cohort disagree with each other"})
        );
        put!(
            "consensus/second_base",
            "uint8",
            &alts,
            4096,
            0,
            "site",
            json!({"long_name":"the base that branch 1 stands for","flag_values":[0,1,2,3],"flag_meanings":"A C G T"})
        )
    }
    if o.embed_ref && known.is_none() {
        put!(
            "reference/base",
            "uint8",
            &rf.seq,
            1 << 16,
            4,
            "ref_pos",
            json!({"flag_values":[0,1,2,3,4],"flag_meanings":"A C G T N"})
        )
    }
    for g in [
        "headers",
        "reads",
        "templates",
        "pairs",
        "sub",
        "lit",
        "mate",
        "tags",
        "fragments",
        "singles",
        "order",
        "index",
        "dict",
        "models",
        "reference",
        "consensus",
        "corrections",
        "extra",
        "branch",
        "ambiguous",
    ] {
        if st.root.join(g).is_dir() {
            st.group(g, none.clone())
        }
    }
    let text = |v: &Vec<Vec<u8>>| v.iter().map(|x| String::from_utf8_lossy(x).to_string()).collect::<Vec<_>>();
    let version = if coded_names || ends {
        NEWEST
    } else if big || st.root.join("ambiguous").is_dir() {
        BATCHES
    } else {
        VERSION
    };
    let ask =
        json!({"quality_policy":o.policy_text,"correct":o.correct,"consensus":o.consensus,"by_depth":o.auto_fallback});
    st.finish(json!({"seqzarr":{"version":version,"asked":ask,"layout":"short","read_length":fixed_len,"reads_per_chunk":RC,"window":o.window,"pair_distance":dist,"base_differences":if graph {"branches"} else {"list"},"placement":if frags {"fragments"} else if coded {"pair_codes"} else {"plain"},"contigs":contigs,"genome":o.genome,"reference":if known.is_some() {"store"} else if o.embed_ref {"embedded"} else {"external"},
        "samples":names,"headers":src.iter().map(|b| b.header.clone()).collect::<Vec<_>>(),"rg_ids":rgs.iter().map(|r| String::from_utf8_lossy(r).trim_end_matches('\0').to_string()).collect::<Vec<_>>(),"tag_sets":text(&sdict.1),"quality_policy":policy_text,"usual_quality":if auto || matches!(asked, Quals::Sites { .. }) { json!(usual) } else { Value::Null },
        "base_correction":correct.map(|p| json!({"min_probability":p,"undo_log":o.undo_log,"measured_error_rate":fix.err[..42].iter().map(|x| (x * 1e6).round() / 1e6).collect::<Vec<_>>()})),"dropped_tags":o.drop_tags,"dropped_duplicates":if o.drop_duplicates { json!(src.iter().map(|s| s.skipped).collect::<Vec<_>>()) } else { Value::Null },"read_names":if o.names {"exact"} else {"row"},"names":about_names,
        "runs":text(&pdict.1).iter().map(|t| { let f: Vec<&str> = t.split(':').collect(); json!({"instrument":f[0],"run":f.get(1),"flowcell":f.get(2)}) }).collect::<Vec<_>>(),
        "name_prefixes":text(&pdict.1)}}));
    clock.lap("finish: tables, genome, metadata");
    clock.report();
    sizes
}

/// Sample name: the file name without folder, extension and the signature of a link.
pub fn stem(p: &Path) -> String {
    let t = p.to_string_lossy();
    let t = if crate::remote::is_link(&t) { crate::remote::public(&t).to_string() } else { t.to_string() };
    Path::new(&t).file_stem().unwrap().to_string_lossy().to_string()
}

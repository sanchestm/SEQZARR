//! Read names as columns. A name such as `A00953:161:HLGVKDSXY:3:1101:6442:14779:CAAGCTTG:TTTGTGTACCCT-ACAGTTAG` is a run,
//! lane, tile and place on the flow cell, followed by anything else. What follows, or the whole name when it does not start like
//! that, is a shape that repeats and the numbers and bases in it. Names that fit no shape are kept as text.
use crate::{bam::*, genome::Bases, store::*, zarr::*};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::collections::HashMap;

/// Marks inside a shape. Names only have the printable characters 33 to 126, so a mark cannot be confused with text.
/// A number; a number with leading zeros, followed by its width; bases, followed by their number, the number of N + 1, and the
/// place + 1 of each N; a UUID in lower case.
const NUMBER: u8 = 1;
const PADDED: u8 = 2;
const BASES: u8 = 3;
const UUID: u8 = 4;
/// Longest piece of bases that is packed, and most numbers and words of 16 bases per name.
const LONGEST: usize = 32;
const COLUMNS: usize = 12;
/// In `templates/shape`: the name, or what follows the place on the flow cell, is kept as text.
const KEPT: u16 = u16::MAX;
/// Added to an x or y that is not on the grid of its run.
const OFF_GRID: u32 = 1 << 16;

/// Digits without a sign or leading zeros, so that writing the number again gives the same text.
pub(crate) fn number(s: &[u8]) -> Option<u32> {
    let plain = !s.is_empty() && s.iter().all(|c| c.is_ascii_digit()) && (s.len() == 1 || s[0] != b'0');
    std::str::from_utf8(s).ok().filter(|_| plain)?.parse().ok()
}
/// A name that starts like those of Illumina: instrument, run and flow cell in one; lane, tile, x, y; and the rest.
pub(crate) struct Parts<'a> {
    pub run: &'a [u8],
    pub lane: u8,
    pub tile: u16,
    pub x: u32,
    pub y: u32,
    pub rest: &'a [u8],
}
pub(crate) fn parts(name: &[u8]) -> Option<Parts<'_>> {
    let mut colon = name.iter().enumerate().filter(|x| *x.1 == b':').map(|x| x.0);
    let run = colon.nth(2)?;
    let (lane, tile, x) = (colon.next()?, colon.next()?, colon.next()?);
    let end = name[x + 1..].iter().position(|c| !c.is_ascii_digit()).map_or(name.len(), |k| x + 1 + k);
    let n = |a: usize, b: usize| number(&name[a + 1..b]).filter(|&v| v < 1_000_000_000);
    Some(Parts {
        run: &name[..run],
        lane: u8::try_from(n(run, lane)?).ok()?,
        tile: u16::try_from(n(lane, tile)?).ok()?,
        x: n(tile, x)?,
        y: n(x, end)?,
        rest: &name[end..],
    })
}

/// Text as a shape and the values in it.
#[derive(Default)]
struct Pieces {
    shape: Vec<u8>,
    numbers: Vec<u32>,
    /// Two bits per base with the last base lowest, a mask of the bits in use, and how many bases.
    bases: Vec<(u64, u64, usize)>,
}
impl Pieces {
    fn of(s: &[u8]) -> Option<Pieces> {
        let mut o = Pieces::default();
        o.take(s).then_some(o)
    }
    /// Replace the pieces by those of this text. False if it can only be kept as text.
    fn take(&mut self, s: &[u8]) -> bool {
        self.shape.clear();
        self.numbers.clear();
        self.bases.clear();
        if s.iter().any(|c| !(33..=126).contains(c)) {
            return false;
        }
        if let Some(n) = uuid(s) {
            self.shape.push(UUID);
            self.numbers.extend(n);
            return true;
        }
        for f in s.chunk_by(|a, b| a.is_ascii_alphanumeric() && b.is_ascii_alphanumeric()) {
            self.field(f)
        }
        let words: usize = self.bases.iter().map(|b| b.2.div_ceil(16)).sum();
        self.numbers.len() <= COLUMNS && words <= COLUMNS && self.shape.len() < 256
    }
    fn number(&mut self, d: &[u8]) {
        let v = d.iter().fold(0, |a, c| a * 10 + (c - b'0') as u32);
        if number(d).is_some() {
            self.shape.push(NUMBER)
        } else {
            self.shape.extend([PADDED, d.len() as u8])
        }
        self.numbers.push(v)
    }
    /// Letters and digits, or one other character.
    fn field(&mut self, f: &[u8]) {
        // bcl-convert writes r before a UMI that is reverse-complemented
        let b = f.strip_prefix(b"r").unwrap_or(f);
        let is_base = |c: &u8| b"ACGTN".contains(c);
        if (4..=LONGEST).contains(&b.len()) && b.iter().all(is_base) && b.iter().any(|&c| c != b'N') {
            self.shape.extend(&f[..f.len() - b.len()]);
            let unknown: Vec<u8> = (0..b.len()).filter(|&i| b[i] == b'N').map(|i| i as u8 + 1).collect();
            self.shape.extend([BASES, b.len() as u8, unknown.len() as u8 + 1]);
            self.shape.extend(unknown);
            let (mut v, mut mask) = (0u64, 0u64);
            for c in b {
                let code = b"ACGT".iter().position(|x| x == c);
                v = v << 2 | code.unwrap_or(0) as u64;
                mask = mask << 2 | if code.is_some() { 3 } else { 0 }
            }
            self.bases.push((v, mask, b.len()));
            return;
        }
        if let Some([flow, lane, column, row, tile]) = mgi(f) {
            self.shape.extend(flow);
            for (letter, d) in [(b'L', lane), (b'C', column), (b'R', row)] {
                self.shape.push(letter);
                self.number(d)
            }
            self.number(tile);
            return;
        }
        let digits = f.iter().rev().take_while(|c| c.is_ascii_digit()).count();
        let k = if digits <= 9 { f.len() - digits } else { f.len() };
        self.shape.extend(&f[..k]);
        if k < f.len() {
            self.number(&f[k..])
        }
    }
}
/// The parts of a name from an MGI machine: flow cell, L and lane, C and column, R and row, number.
fn mgi(f: &[u8]) -> Option<[&[u8]; 5]> {
    let r = f.iter().rposition(|&c| c == b'R')?;
    let tail = &f[r + 1..];
    let ok = r >= 7
        && (8..=12).contains(&tail.len())
        && (f[r - 6], f[r - 4]) == (b'L', b'C')
        && [&f[r - 5..r - 4], &f[r - 3..r], tail].iter().all(|d| d.iter().all(|c| c.is_ascii_digit()));
    ok.then(|| [&f[..r - 6], &f[r - 5..r - 4], &f[r - 3..r], &tail[..3], &tail[3..]])
}
fn uuid(s: &[u8]) -> Option<[u32; 4]> {
    if s.len() != 36 || [8, 13, 18, 23].iter().any(|&i| s[i] != b'-') {
        return None;
    }
    let mut v = 0u128;
    for (i, c) in s.iter().enumerate().filter(|x| !matches!(x.0, 8 | 13 | 18 | 23)) {
        let _ = i;
        v = v << 4 | b"0123456789abcdef".iter().position(|x| x == c)? as u128
    }
    Some([(v >> 96) as u32, (v >> 64) as u32, (v >> 32) as u32, v as u32])
}
/// Write a shape with its values filled in. `bases` gets the number of a piece of bases and its word columns.
fn fill(shape: &[u8], out: &mut Vec<u8>, mut number: impl FnMut() -> u32, mut bases: impl FnMut(usize) -> u64) {
    let mut i = 0;
    while i < shape.len() {
        let c = shape[i];
        i += 1;
        match c {
            NUMBER => out.extend(number().to_string().bytes()),
            PADDED => {
                out.extend(format!("{:0w$}", number(), w = shape[i] as usize).bytes());
                i += 1
            }
            BASES => {
                let (n, unknown) = (shape[i] as usize, shape[i + 1] as usize - 1);
                let (v, at) = (bases(n), out.len());
                out.extend((0..n).rev().map(|k| b"ACGT"[(v >> (2 * k) & 3) as usize]));
                for k in &shape[i + 2..i + 2 + unknown] {
                    out[at + *k as usize - 1] = b'N'
                }
                i += 2 + unknown
            }
            UUID => {
                let v = (0..4).fold(0u128, |a, _| a << 32 | number() as u128);
                let h = format!("{v:032x}");
                out.extend([&h[..8], &h[8..12], &h[12..16], &h[16..20], &h[20..]].join("-").bytes())
            }
            _ => out.push(c),
        }
    }
}

/// The 32 bases of the genome just before a read, in the direction of the read and with the nearest one lowest. Random primers
/// that were cut off and written into the name bound there, so their bases are mostly these.
pub(crate) fn before(rf: &impl Bases, tid: i32, pos: i32, cigar: &[u32], flag: u16) -> u64 {
    if flag & 4 != 0 || tid < 0 || cigar.is_empty() {
        return 0;
    }
    let clip = |x: Option<&u32>| x.filter(|&&x| x & 15 == 4).map_or(0, |x| (x >> 4) as i64);
    let mut b = [4u8; LONGEST];
    let two = |x: u8| if x < 4 { x as u64 } else { 0 };
    if flag & 16 == 0 {
        let end = pos as i64 - clip(cigar.first());
        let skip = (LONGEST as i64 - end).clamp(0, LONGEST as i64) as usize;
        if skip < LONGEST {
            rf.fetch(tid, (end - LONGEST as i64).max(0) as usize, &mut b[skip..])
        }
        b.iter().fold(0, |v, &x| v << 2 | two(x))
    } else {
        rf.fetch(tid, (pos as i64 + ref_span(cigar) as i64 + clip(cigar.last())) as usize, &mut b);
        // the reverse complement: the nearest base is the first one
        b.iter().rev().fold(0, |v, &x| v << 2 | if x < 4 { 3 - x as u64 } else { 0 })
    }
}
/// The bases before read 1 and before read 2 of a fragment, from the read that carries the name and from its mate.
pub(crate) fn both(own: u64, flag: u16, mate: u64) -> [u64; 2] {
    if flag & 128 != 0 {
        [mate, own]
    } else {
        [own, mate]
    }
}

/// The names of the fragments of one sample in one window, taken apart.
#[derive(Default)]
pub(crate) struct Taken {
    /// Distinct shapes in the order of first appearance, with how many numbers and pieces of bases they have.
    shapes: Vec<(Vec<u8>, usize, usize)>,
    known: HashMap<Vec<u8>, usize>,
    /// The shape of each name, None for text.
    of: Vec<Option<usize>>,
    numbers: Vec<u32>,
    bases: Vec<(u64, u64, usize)>,
    /// The genome before read 1 and before read 2 of each fragment.
    before: Vec<[u64; 2]>,
    now: Pieces,
}
impl Taken {
    pub fn add(&mut self, text: &[u8], before: [u64; 2]) {
        self.before.push(before);
        let mut p = std::mem::take(&mut self.now);
        let shape = p.take(text).then(|| {
            self.numbers.extend(&p.numbers);
            self.bases.extend(&p.bases);
            // nearly always the same as that of the name before
            if let Some(&Some(x)) = self.of.last() {
                if self.shapes[x].0 == p.shape {
                    return x;
                }
            }
            if let Some(&x) = self.known.get(&p.shape) {
                return x;
            }
            self.known.insert(p.shape.clone(), self.shapes.len());
            self.shapes.push((p.shape.clone(), p.numbers.len(), p.bases.len()));
            self.shapes.len() - 1
        });
        self.of.push(shape);
        self.now = p
    }
}

/// Clusters sit on a grid in newer machines, so x and y only take a few thousand values.
#[derive(Clone, Copy)]
struct Axis {
    origin: f64,
    pitch: f64,
}
impl Axis {
    fn step(&self, v: u32) -> Option<usize> {
        let i = ((v as f64 - self.origin) / self.pitch).round();
        (0.0..OFF_GRID as f64).contains(&i).then_some(i as usize)
    }
    fn off(&self, v: u32) -> f64 {
        let i = ((v as f64 - self.origin) / self.pitch).round();
        (v as f64 - self.origin - i * self.pitch).abs()
    }
    /// The grid behind these values, if there is one.
    fn fit(v: impl Iterator<Item = u32>) -> Option<Axis> {
        let mut u: Vec<u32> = v.collect();
        u.sort_unstable();
        u.dedup();
        if u.len() < 200 {
            return None;
        }
        let gaps: Vec<f64> = u.windows(2).map(|w| (w[1] - w[0]) as f64).filter(|&d| d < 250.0).take(2000).collect();
        let mut sorted = gaps.clone();
        sorted.sort_by(f64::total_cmp);
        let middle = *sorted.get(sorted.len() / 2)?;
        // the spacing that all gaps are multiples of
        let score = |p: f64| {
            let (s, c) = gaps.iter().fold((0.0, 0.0), |a, d| {
                let (s, c) = (d / p * std::f64::consts::TAU).sin_cos();
                (a.0 + s, a.1 + c)
            });
            f64::hypot(s, c) / gaps.len() as f64
        };
        let tries: Vec<f64> = (600..4000).map(|k| k as f64 / 100.0).filter(|p| 0.7 * p < middle).collect();
        let (s, p) = tries.into_par_iter().map(|p| (score(p), p)).max_by(|a, b| a.0.total_cmp(&b.0))?;
        if s < 0.7 {
            return None;
        }
        let mut at = 0.0;
        let mut i = vec![0.0];
        for w in u.windows(2) {
            at += ((w[1] - w[0]) as f64 / p).round();
            i.push(at)
        }
        let mut a = Axis { origin: 0.0, pitch: p };
        for _ in 0..8 {
            let n = u.len() as f64;
            let (mi, mu) = (i.iter().sum::<f64>() / n, u.iter().map(|&x| x as f64).sum::<f64>() / n);
            let (mut above, mut below) = (0.0, 0.0);
            for (i, &u) in i.iter().zip(&u) {
                above += (i - mi) * (u as f64 - mu);
                below += (i - mi) * (i - mi)
            }
            a.pitch = above / below;
            a.origin = mu - a.pitch * mi;
            for (i, &u) in i.iter_mut().zip(&u) {
                *i = ((u as f64 - a.origin) / a.pitch).round()
            }
        }
        a.origin -= (a.origin / a.pitch).floor() * a.pitch;
        let good = u.iter().filter(|&&v| a.off(v) < 1.2).count();
        (a.pitch > 5.0 && good * 50 >= u.len() * 49).then_some(a)
    }
}
/// The places of clusters on one kind of flow cell.
struct Grid {
    axes: [Axis; 2],
    /// Value of each step, 0 when it has not been seen.
    seen: [Vec<u32>; 2],
    /// On a hexagonal grid the steps of x and y add up to an even number, or always to an odd one.
    hexagonal: Option<usize>,
}
impl Grid {
    fn fit(v: &[(u32, u32)]) -> Option<Grid> {
        let axes = [Axis::fit(v.iter().map(|p| p.0))?, Axis::fit(v.iter().map(|p| p.1))?];
        let odd = v.iter().filter(|p| axes[0].step(p.0).zip(axes[1].step(p.1)).is_some_and(|s| (s.0 + s.1) & 1 == 1));
        let odd = odd.count();
        let hexagonal = if odd * 50 <= v.len() {
            Some(0)
        } else if odd * 50 >= v.len() * 49 {
            Some(1)
        } else {
            None
        };
        let g = Grid { axes, seen: Default::default(), hexagonal };
        g.fits(v).then_some(g)
    }
    fn fits(&self, v: &[(u32, u32)]) -> bool {
        let good = |p: &&(u32, u32)| {
            let step = self.axes[0].step(p.0).zip(self.axes[1].step(p.1));
            self.axes[0].off(p.0) < 1.2
                && self.axes[1].off(p.1) < 1.2
                && step.is_some_and(|s| self.hexagonal.is_none_or(|h| (s.0 + s.1) & 1 == h))
        };
        v.iter().filter(good).count() * 100 >= v.len() * 97
    }
    fn code(&mut self, x: u32, y: u32) -> (u32, u32) {
        let mut at = [0; 2];
        for (k, v) in [x, y].into_iter().enumerate() {
            let step = self.axes[k].step(v).filter(|&i| {
                let seen = &mut self.seen[k];
                if seen.len() <= i {
                    seen.resize(i + 1, 0)
                }
                if seen[i] == 0 {
                    seen[i] = v
                }
                seen[i] == v && v > 0
            });
            let Some(i) = step else { return (x + OFF_GRID, y + OFF_GRID) };
            at[k] = i
        }
        match self.hexagonal {
            None => (at[0] as u32, at[1] as u32),
            Some(h) if (at[0] + at[1]) & 1 == h => (at[0] as u32, at[1] as u32 >> 1),
            _ => (x + OFF_GRID, y + OFF_GRID),
        }
    }
}
/// The tile as two bytes: its last two digits, and the ones before. Numbers above 25,599 use the bytes that are left.
fn tile_code(t: u16) -> u16 {
    if t < 25600 {
        t / 100 << 8 | t % 100
    } else {
        (t - 25600) / 156 << 8 | (100 + (t - 25600) % 156)
    }
}
fn tile_of(c: u16) -> u16 {
    let (hi, lo) = (c >> 8, c & 255);
    if lo < 100 {
        hi * 100 + lo
    } else {
        25600 + hi * 156 + lo - 100
    }
}

/// The names of some fragments in the form that is hashed: place on the flow cell, and the rest as text.
pub(crate) struct Window<'a> {
    /// Number of the run, 65535 for a name that does not start with one, and the runs behind the numbers.
    pub run: &'a [u8],
    pub runs: &'a [Vec<u8>],
    pub tile: &'a [u8],
    pub x: &'a [u8],
    pub y: &'a [u8],
    pub len: &'a [u8],
    pub text: &'a [u8],
    /// The same names taken apart, one sample after another.
    pub samples: &'a [(usize, &'a Taken)],
}
/// What the names of one sample mostly hold, such as its barcode. Only what differs is left to store.
#[derive(Default, Clone)]
struct Usual {
    shape: u16,
    numbers: Vec<u32>,
    bases: Vec<u64>,
}
impl Usual {
    /// The usual shape is number 0, and shape 0 takes its place. The same call undoes it.
    fn swap(&self, shape: u16) -> u16 {
        match shape {
            0 => self.shape,
            x if x == self.shape => 0,
            x => x,
        }
    }
    fn number(&self, j: usize) -> u32 {
        self.numbers.get(j).copied().unwrap_or(0)
    }
    fn bases(&self, k: usize) -> u64 {
        self.bases.get(k).copied().unwrap_or(0)
    }
    fn json(&self) -> Value {
        json!([self.shape, self.numbers, self.bases])
    }
    fn read(v: &Value) -> Usual {
        let ints = |v: &Value| v.as_array().into_iter().flatten().filter_map(Value::as_u64).collect::<Vec<_>>();
        Usual {
            shape: v[0].as_u64().unwrap_or(0) as u16,
            numbers: ints(&v[1]).into_iter().map(|x| x as u32).collect(),
            bases: ints(&v[2]),
        }
    }
}
/// The commonest value, if at least half of all are the same.
fn commonest<T: Copy + Ord>(mut v: Vec<T>) -> Option<T> {
    v.sort_unstable();
    let c = v.chunk_by(|a, b| a == b).max_by_key(|c| c.len())?;
    (c.len() * 2 >= v.len()).then_some(c[0])
}
/// The columns of a store that is being written.
pub(crate) struct Names {
    grids: Vec<Grid>,
    /// The grid of each run.
    on: HashMap<Vec<u8>, Option<usize>>,
    /// What each piece of bases is compared with: 0 nothing, 1 the genome before read 1, 2 the genome before read 2.
    pub like: Vec<u8>,
    usual: Vec<Usual>,
    shapes: HashMap<Vec<u8>, u16>,
    list: Vec<u8>,
    /// Tile, x, y, shape, length of text, text.
    cols: [Arr; 6],
    numbers: Vec<Arr>,
    words: Vec<Arr>,
    n: usize,
}
fn column(path: &str, dt: &str, chunk: usize, dim: &str, what: &str) -> Arr {
    let mut a = Arr::new(path, dt, None, chunk, Kind::Plain, json!(0), &[dim], json!({"long_name":what}));
    a.hashed = false;
    a
}
impl Names {
    /// Learn from the first reads of every sample.
    pub fn new(rf: &Reference, first: &[Vec<View>]) -> Names {
        let mut by_run: Vec<(Vec<u8>, Vec<(u32, u32)>)> = vec![];
        let mut at: HashMap<&[u8], usize> = HashMap::new();
        // per piece of bases: how many there are, and how many equal the genome before read 1 and before read 2
        let mut same: Vec<[(usize, usize); 2]> = vec![];
        let mut kinds: Vec<Vec<Pieces>> = vec![];
        kinds.resize_with(first.len(), Vec::new);
        let all = first.iter().enumerate().flat_map(|(s, v)| v.iter().map(move |v| (s, v)));
        for (sample, v) in all.filter(|x| x.1.flag & 0x900 == 0) {
            let p = parts(v.name);
            if let Some(p) = &p {
                let k = *at.entry(p.run).or_insert_with(|| {
                    by_run.push((p.run.to_vec(), vec![]));
                    by_run.len() - 1
                });
                if by_run[k].1.len() < 20_000 {
                    by_run[k].1.push((p.x, p.y))
                }
            }
            let Some(pieces) = Pieces::of(p.map_or(v.name, |p| p.rest)) else { continue };
            let near = before(rf, v.tid, v.pos, &v.cigar, v.flag);
            for (i, b) in pieces.bases.iter().enumerate().filter(|_| v.flag & 4 == 0) {
                same.resize(same.len().max(i + 1), Default::default());
                let s = &mut same[i][(v.flag & 128 != 0) as usize];
                let d = (b.0 ^ near) & b.1;
                s.0 += b.1.count_ones() as usize / 2;
                s.1 += b.1.count_ones() as usize / 2 - ((d | d >> 1) & 0x5555_5555_5555_5555).count_ones() as usize
            }
            kinds[sample].push(pieces)
        }
        let like = same.iter().map(|s| {
            let share = |x: (usize, usize)| if x.0 < 800 { 0.0 } else { x.1 as f64 / x.0 as f64 };
            let s = [share(s[0]), share(s[1])];
            match s[0].max(s[1]) {
                m if m < 0.4 => 0,
                m if m == s[0] => 1,
                _ => 2,
            }
        });
        let mut o = Names {
            grids: vec![],
            on: HashMap::new(),
            like: like.collect(),
            usual: vec![],
            shapes: HashMap::new(),
            list: vec![],
            cols: [
                column(
                    "templates/tile",
                    "uint16",
                    WC,
                    "template",
                    "tile: last two digits in the low byte, the others in the high byte",
                ),
                column("templates/x", "uint32", WC, "template", "column on the grid of the run, or x"),
                column("templates/y", "uint32", WC, "template", "row on the grid of the run, or y"),
                column("templates/shape", "uint16", WC, "template", "entry of dict/name_shape, 65535 = text"),
                column("templates/name_len", "uint16", WC, "template", "length of what is kept as text"),
                column(
                    "templates/name_bytes",
                    "uint8",
                    EC,
                    "name_byte",
                    "names, or ends of names, that are kept as text",
                ),
            ],
            numbers: vec![],
            words: vec![],
            n: 0,
        };
        // runs with the most reads first, because the others may be on the same kind of flow cell
        by_run.sort_by_key(|r| std::cmp::Reverse(r.1.len()));
        for (run, v) in by_run {
            o.place(run, &v)
        }
        for k in &kinds {
            let values = |f: &dyn Fn(&Pieces, usize) -> Option<u64>| {
                (0..COLUMNS)
                    .map_while(|j| {
                        let v: Vec<u64> = k.iter().filter_map(|p| f(p, j)).collect();
                        (!v.is_empty()).then(|| commonest(v).unwrap_or(0))
                    })
                    .collect::<Vec<u64>>()
            };
            let shape = commonest(k.iter().map(|p| &p.shape[..]).collect());
            let usual = Usual {
                shape: shape.and_then(|s| o.shape(s, 64 * first.len())).unwrap_or(0),
                numbers: values(&|p, j| p.numbers.get(j).map(|&x| x as u64)).into_iter().map(|x| x as u32).collect(),
                // compared with the genome or with the sample, not with both
                bases: values(&|p, j| {
                    p.bases.get(j).map(|b| if o.like.get(j).is_some_and(|&x| x > 0) { 0 } else { b.0 })
                }),
            };
            o.usual.push(usual)
        }
        o
    }
    /// The number of a shape. Names without a pattern would fill the list with shapes that are used once, so its length is
    /// limited by the number of names so far.
    fn shape(&mut self, s: &[u8], names: usize) -> Option<u16> {
        if let Some(&x) = self.shapes.get(s) {
            return Some(x);
        }
        let x = self.shapes.len();
        if x >= (256 + names / 64).min(KEPT as usize) {
            return None;
        }
        self.shapes.insert(s.to_vec(), x as u16);
        self.list.extend(s);
        self.list.push(0);
        Some(x as u16)
    }
    fn place(&mut self, run: Vec<u8>, v: &[(u32, u32)]) {
        let g = self.grids.iter().position(|g| g.fits(v)).or_else(|| {
            self.grids.push(Grid::fit(v).filter(|_| v.len() >= 500)?);
            Some(self.grids.len() - 1)
        });
        self.on.insert(run, g);
    }
    /// Store the names of a window. Returns how many bytes of each are kept as text.
    pub fn push(&mut self, st: &Store, w: &Window) -> Vec<u16> {
        let n = w.len.len() / 2;
        let run: Vec<usize> = w.run.chunks_exact(2).map(|x| u16at(x, 0) as usize).collect();
        let val = |d: &[u8], i: usize| i32at(d, 4 * i) as u32;
        let mut at = vec![0usize];
        at.extend(w.len.chunks_exact(2).scan(0, |a, x| {
            *a += u16at(x, 0) as usize;
            Some(*a)
        }));
        // a run that none of the first reads had
        let mut new: Vec<usize> = run.iter().copied().filter(|&r| r < w.runs.len()).collect();
        new.sort_unstable();
        new.dedup();
        for r in new {
            if !self.on.contains_key(&w.runs[r]) {
                let v: Vec<_> = (0..n).filter(|&i| run[i] == r).map(|i| (val(w.x, i), val(w.y, i))).collect();
                self.place(w.runs[r].clone(), &v)
            }
        }
        let grid: Vec<Option<usize>> = w.runs.iter().map(|r| self.on.get(r).copied().flatten()).collect();
        let mut out: [Vec<u8>; 6] = Default::default();
        let mut kept = vec![0u16; n];
        let mut numbers: Vec<Vec<u32>> = vec![vec![0; n]; self.numbers.len()];
        let mut words: Vec<Vec<u32>> = vec![vec![0; n]; self.words.len()];
        for d in &mut out {
            d.reserve(4 * n)
        }
        let mut i = 0;
        for &(sample, t) in w.samples {
            let ids: Vec<Option<u16>> = t.shapes.iter().map(|s| self.shape(&s.0, self.n + i)).collect();
            let usual = &self.usual[sample];
            let (mut numbered, mut based) = (0, 0);
            for (of, before) in t.of.iter().zip(&t.before) {
                out[0].extend(tile_code(u16at(w.tile, 2 * i)).to_le_bytes());
                let (mut x, mut y) = (val(w.x, i), val(w.y, i));
                if let Some(g) = grid.get(run[i]).copied().flatten() {
                    (x, y) = self.grids[g].code(x, y)
                }
                out[1].extend(x.to_le_bytes());
                out[2].extend(y.to_le_bytes());
                let id = of.and_then(|s| ids[s]);
                let (n0, b0) = (numbered, based);
                if let Some(s) = of {
                    numbered += t.shapes[*s].1;
                    based += t.shapes[*s].2
                }
                out[3].extend(id.map_or(KEPT, |x| usual.swap(x)).to_le_bytes());
                if id.is_none() {
                    kept[i] = (at[i + 1] - at[i]) as u16;
                    out[5].extend(&w.text[at[i]..at[i + 1]])
                } else {
                    for (j, v) in t.numbers[n0..numbered].iter().enumerate() {
                        numbers.resize_with(numbers.len().max(j + 1), || vec![0; n]);
                        numbers[j][i] = *v ^ usual.number(j)
                    }
                    let mut j = 0;
                    for (k, (v, mask, len)) in t.bases[b0..based].iter().enumerate() {
                        let v = v ^ ((near(&self.like, k, before) ^ usual.bases(k)) & mask);
                        for part in 0..len.div_ceil(16) {
                            words.resize_with(words.len().max(j + 1), || vec![0; n]);
                            words[j][i] = (v >> (32 * part)) as u32;
                            j += 1
                        }
                    }
                }
                out[4].extend(kept[i].to_le_bytes());
                i += 1
            }
        }
        for (own, d, name) in [(&mut self.numbers, &numbers, "number"), (&mut self.words, &words, "bases")] {
            for j in own.len()..d.len() {
                let what = if name == "bases" { "16 bases of the name, two bits each" } else { "a number in the name" };
                let mut a = column(&format!("templates/{name}_{j}"), "uint32", WC, "template", what);
                let mut left = self.n;
                while left > 0 {
                    let k = left.min(1 << 20);
                    a.push(st, &vec![0; 4 * k]);
                    left -= k
                }
                own.push(a)
            }
        }
        let wide = |d: &Vec<u32>| d.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>();
        out.into_iter()
            .chain(numbers.iter().chain(&words).map(wide))
            .zip(self.cols.iter_mut().chain(&mut self.numbers).chain(&mut self.words))
            .collect::<Vec<_>>()
            .into_par_iter()
            .for_each(|(d, a)| a.push(st, &d));
        self.n += n;
        kept
    }
    /// Finish the columns. Returns the size of each, and what the metadata has to say about them.
    pub fn close(self, st: &mut Store, runs: &[Vec<u8>]) -> (Vec<(String, usize)>, Value) {
        let mut sizes = vec![];
        for a in self.cols.into_iter().chain(self.numbers).chain(self.words) {
            if let Some(p) = a.name_if_used() {
                sizes.push((p, a.close(st)))
            }
        }
        let mut dict = |path: &str, dt: &str, d: &[u8], what: &str| {
            let mut a = column(path, dt, 1 << 16, if dt == "uint8" { "dict_byte" } else { "grid_step" }, what);
            a.push(st, d);
            if a.name_if_used().is_some() {
                sizes.push((path.into(), a.close(st)))
            }
        };
        dict("dict/name_shape", "uint8", &self.list, "distinct shapes of names, each ending with a zero byte");
        let mut steps: Vec<u8> = vec![];
        let mut grids = vec![];
        for g in &self.grids {
            let mut cut = vec![steps.len() / 4];
            for s in &g.seen {
                steps.extend(s.iter().flat_map(|v| v.to_le_bytes()));
                cut.push(steps.len() / 4)
            }
            grids.push(json!({"steps":cut,"hexagonal":g.hexagonal}))
        }
        dict("dict/grid", "uint32", &steps, "x of each column and y of each row, one grid after another");
        let on: Vec<_> = runs.iter().map(|r| self.on.get(r).copied().flatten()).collect();
        (
            sizes,
            json!({"grids":grids,"grid_of_run":on,"bases_like":self.like,
            "usual":self.usual.iter().map(Usual::json).collect::<Vec<_>>()}),
        )
    }
}
/// What the bases of piece k are compared with.
fn near(like: &[u8], k: usize, before: &[u64; 2]) -> u64 {
    match like.get(k) {
        Some(&x @ (1 | 2)) => before[x as usize - 1],
        _ => 0,
    }
}

/// What all names of a store share.
pub(crate) struct Naming {
    shapes: Vec<Vec<u8>>,
    /// Values of the columns and rows, and the parity.
    grids: Vec<([Vec<u32>; 2], Option<u32>)>,
    on: Vec<Option<usize>>,
    like: Vec<u8>,
    usual: Vec<Usual>,
    numbers: usize,
    words: usize,
}
impl Naming {
    /// None for stores without names, or with names as they were kept before version 0.5.
    pub fn open(z: &Reader) -> Option<Naming> {
        if !z.has("templates/shape") {
            return None;
        }
        let m = &z.meta["attributes"]["seqzarr"]["names"];
        let steps = if z.has("dict/grid") { z.u32s("dict/grid", 0, z.rows("dict/grid")) } else { vec![] };
        let int = |v: &Value| v.as_u64().map(|x| x as usize);
        let grid = |g: &Value| {
            let c: Vec<usize> = g["steps"].as_array().expect("damaged grid").iter().filter_map(int).collect();
            ([steps[c[0]..c[1]].to_vec(), steps[c[1]..c[2]].to_vec()], int(&g["hexagonal"]).map(|x| x as u32))
        };
        let list = |k: &str| m[k].as_array().cloned().unwrap_or_default();
        let count = |k: &str| (0..COLUMNS).take_while(|j| z.has(&format!("templates/{k}_{j}"))).count();
        Some(Naming {
            shapes: z.all("dict/name_shape").split(|&b| b == 0).map(|x| x.to_vec()).collect(),
            grids: list("grids").iter().map(grid).collect(),
            on: list("grid_of_run").iter().map(int).collect(),
            like: list("bases_like").iter().filter_map(int).map(|x| x as u8).collect(),
            usual: list("usual").iter().map(Usual::read).collect(),
            numbers: count("number"),
            words: count("bases"),
        })
    }
    /// Does any name depend on the genome next to its reads?
    pub fn by_genome(&self) -> bool {
        self.like.iter().any(|&x| x > 0)
    }
    /// The columns of fragments a..b.
    pub fn read(&self, z: &Reader, a: usize, b: usize) -> Columns {
        let many = |k: &str, n: usize| (0..n).map(|j| z.u32s(&format!("templates/{k}_{j}"), a, b)).collect();
        Columns {
            tile: z.u16s("templates/tile", a, b),
            x: z.u32s("templates/x", a, b),
            y: z.u32s("templates/y", a, b),
            shape: z.u16s("templates/shape", a, b),
            numbers: many("number", self.numbers),
            words: many("bases", self.words),
        }
    }
    /// The name of fragment i of these. `run` is the text of the run and its number, `text` what was kept as text.
    pub fn name(
        &self,
        c: &Columns,
        i: usize,
        sample: usize,
        run: Option<(&str, usize, u8)>,
        before: [u64; 2],
        text: &[u8],
    ) -> Vec<u8> {
        let usual = &self.usual[sample];
        let mut o = vec![];
        if let Some((run, k, lane)) = run {
            let (mut x, mut y) = (c.x[i], c.y[i]);
            if let Some(g) = self.on[k] {
                if x >= OFF_GRID {
                    (x, y) = (x - OFF_GRID, y - OFF_GRID)
                } else {
                    let (steps, hexagonal) = &self.grids[g];
                    let row = hexagonal.map_or(y, |h| y << 1 | (x + h) & 1);
                    (x, y) = (steps[0][x as usize], steps[1][row as usize])
                }
            }
            o.extend(format!("{run}:{lane}:{}:{x}:{y}", tile_of(c.tile[i])).bytes())
        }
        if c.shape[i] == KEPT {
            o.extend(text);
            return o;
        }
        let (mut n, mut w, mut k) = (0, 0, 0);
        fill(
            &self.shapes[usual.swap(c.shape[i]) as usize],
            &mut o,
            || {
                n += 1;
                c.numbers[n - 1][i] ^ usual.number(n - 1)
            },
            |len| {
                let v = (0..len.div_ceil(16)).fold(0, |v, part| v | (c.words[w + part][i] as u64) << (32 * part));
                w += len.div_ceil(16);
                k += 1;
                v ^ near(&self.like, k - 1, &before) ^ usual.bases(k - 1)
            },
        );
        o
    }
}
pub(crate) struct Columns {
    tile: Vec<u16>,
    x: Vec<u32>,
    y: Vec<u32>,
    shape: Vec<u16>,
    numbers: Vec<Vec<u32>>,
    words: Vec<Vec<u32>>,
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Take a name apart and put it together again.
    fn again(name: &[u8]) -> Option<Vec<u8>> {
        let p = Pieces::of(name)?;
        let mut o = vec![];
        let (mut n, mut b) = (p.numbers.iter(), p.bases.iter());
        assert!(!p.shape.contains(&0));
        fill(&p.shape, &mut o, || *n.next().unwrap(), |_| b.next().unwrap().0);
        assert!(n.next().is_none() && b.next().is_none());
        Some(o)
    }
    #[test]
    fn names_of_all_kinds_come_back() {
        let long = "ACGT".repeat(9);
        for name in [
            "",
            "read",
            "1",
            "007",
            "0",
            "000000000",
            "4294967295",
            "99999999999",
            "SRR12345678.1",
            "ERR1.00012.2",
            ":CAAGCTTG:TTTGTGTACCCT-ACAGTTAG",
            ":TNGATGGT:GTTGATTGCATC-CTTTCCTC",
            ":ACGTACGT+TTGCAACG",
            ":rACGTACG+TTGC",
            ":NNNNNNNN",
            "_ACGTACGTAC",
            ":UMI_ACGT_TTGC",
            ":acgtacgt",
            ":",
            "::",
            "/1",
            "#ACGTAC/1",
            ":1:N:0:ACGTACGT",
            "HWUSI-EAS100R:6:73:941:1973#0/1",
            "V350012345L1C001R0010000001",
            "E100001117L1C002R01702345678",
            "L1C001R00100001",
            "m64011_190830_220126/1/ccs",
            "0b2f7a5c-1d2e-4f3a-9b8c-7d6e5f4a3b2c",
            "0B2F7A5C-1d2e-4f3a-9b8c-7d6e5f4a3b2c",
            "x_CELL_AAACCCAAGAAACACT_UMI_ACGTACGTAC",
            "!~",
            &long,
            &long[..32],
            "ACGTACGTACGTACGTACGTN",
        ] {
            assert_eq!(again(name.as_bytes()).as_deref(), Some(name.as_bytes()), "{name}")
        }
        // kept as text
        for name in ["a\tb", "é", "\x01", "a b"] {
            assert!(Pieces::of(name.as_bytes()).is_none())
        }
        assert!(Pieces::of("1:".repeat(13).as_bytes()).is_none());
        let mut seed = 7u64;
        let mut next = |n: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % n
        };
        for _ in 0..200_000 {
            let name: Vec<u8> = (0..next(40)).map(|_| b"ACGTNrLCR0019_:+-#/."[next(20)]).collect();
            assert!(again(&name).is_none_or(|n| n == name), "{}", String::from_utf8_lossy(&name))
        }
    }
    #[test]
    fn place_on_the_flow_cell() {
        let p = parts(b"A00953:161:HLGVKDSXY:3:1101:6442:14779:CAAGCTTG").unwrap();
        assert_eq!((p.run, p.lane, p.tile, p.x, p.y), (&b"A00953:161:HLGVKDSXY"[..], 3, 1101, 6442, 14779));
        assert_eq!(p.rest, b":CAAGCTTG");
        assert_eq!(parts(b"M1:2:0-A:1:1101:5:6_ACGT").unwrap().rest, b"_ACGT");
        for bad in [
            "A:1:F:300:1:1:1",
            "A:1:F:1:70000:1:1",
            "A:1:F:1:1101:01:1",
            "A:1:F:1:1101:1:01",
            "A:1:F:1:1101:1:",
            "A:1:F:1:1101:1",
            "x",
        ] {
            assert!(parts(bad.as_bytes()).is_none(), "{bad}")
        }
        for t in 0..=u16::MAX {
            assert_eq!(tile_of(tile_code(t)), t)
        }
    }
    #[test]
    fn grids_of_real_machines() {
        let mut seed = 3u64;
        let mut next = |n: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % n
        };
        // spacing and extent of a NovaSeq 6000, HiSeq 4000 and NovaSeq X
        for (px, nx, py, ny) in
            [(9.04053, 3536, 15.65735, 2304), (10.14822, 3142, 17.58369, 2745), (9.24612, 5538, 16.02223, 1797)]
        {
            for n in [1500, 60_000] {
                let v: Vec<(u32, u32)> = (0..n)
                    .map(|_| {
                        let (i, j) = (next(nx), next(ny / 2) * 2);
                        let j = j + (i & 1);
                        ((1009.03 + px * i as f64).round() as u32, (1000.11 + py * j as f64).round() as u32)
                    })
                    .collect();
                let mut g = Grid::fit(&v).expect("a grid");
                assert!(
                    (g.axes[0].pitch - px).abs() < 0.001
                        && (g.axes[1].pitch - py).abs() < 0.002
                        && g.hexagonal.is_some()
                );
                let off = v.iter().filter(|p| g.code(p.0, p.1).0 >= OFF_GRID).count();
                assert!(off * 100 < n, "{off} of {n} off the grid")
            }
        }
        // a machine without a grid
        for n in [1500, 60_000] {
            let v: Vec<(u32, u32)> = (0..n).map(|_| (1000 + next(20_000) as u32, 1000 + next(20_000) as u32)).collect();
            assert!(Grid::fit(&v).is_none())
        }
    }
    #[test]
    fn the_genome_before_a_read() {
        let seq: Vec<u8> = (0..200).map(|i| (i * i / 3 % 4) as u8).collect();
        let rf = Reference { names: vec!["c".into()], start: vec![0, 200], code: vec![], seq: seq.clone() };
        let pack = |b: &[u8]| b.iter().fold(0u64, |v, &x| v << 2 | x as u64);
        assert_eq!(before(&rf, 0, 100, &[50 << 4], 0), pack(&seq[68..100]));
        assert_eq!(before(&rf, 0, 100, &[5 << 4 | 4, 45 << 4], 0), pack(&seq[63..95]));
        let back: Vec<u8> = seq[150..182].iter().rev().map(|x| 3 - x).collect();
        assert_eq!(before(&rf, 0, 100, &[50 << 4], 16), pack(&back));
        assert_eq!(before(&rf, 0, 10, &[50 << 4], 0), pack(&seq[..10]));
        assert_eq!(before(&rf, 0, 2, &[9 << 4 | 4, 50 << 4], 0), 0);
        before(&rf, 0, 150, &[50 << 4, 40 << 4 | 4], 16); // past the end of the contig
        assert_eq!(before(&rf, 0, 100, &[50 << 4], 4), 0)
    }
}

//! The genome a reader needs, decoded piece by piece. A query touches only the pieces under its reads, so opening a store
//! costs the same for a virus and for a mammal.
use crate::{store::Reference, zarr::Reader};
use std::sync::{Arc, OnceLock};

/// Published bases by contig and position; what MD, NM and alignment scores are computed against.
pub trait Bases {
    /// 0-3 = A C G T, 4 = N or past the end.
    fn at(&self, tid: i32, p: usize) -> u8;
    /// The bases from p on, as many as fit in `out`.
    fn fetch(&self, tid: i32, p: usize, out: &mut [u8]);
}
/// How many bases callers fetch at once.
pub const RUN: usize = 256;
impl Bases for Reference {
    #[inline]
    fn at(&self, tid: i32, p: usize) -> u8 {
        Reference::at(self, tid, p)
    }
    fn fetch(&self, tid: i32, p: usize, out: &mut [u8]) {
        let end = self.start[tid as usize + 1];
        let g = (self.start[tid as usize] + p).min(end);
        let n = out.len().min(end - g);
        out[..n].copy_from_slice(&self.seq[g..g + n]);
        out[n..].fill(4)
    }
}

/// Variable sites and genome patches are indexed once per this many bases.
pub const BLOCK: usize = 1 << 18;
const PIECE: usize = 1 << 16;
const NEAR: usize = 512;

/// A sorted list of genome positions with one base each, loaded block by block.
pub struct Spots {
    store: Option<Arc<Reader>>,
    /// Names of the position, base and pointer arrays.
    names: [&'static str; 3],
    blocks: Vec<OnceLock<Arc<Block>>>,
    /// The same list of the samples stored earlier. Entries of both count, and no position is in both.
    base: Option<Arc<Spots>>,
}
pub struct Block {
    /// Relative to the start of the block, so that 32 bits serve every genome.
    pub pos: Vec<u32>,
    pub base: Vec<u8>,
    /// First entry at or after every `NEAR`th base of the block.
    near: Vec<u32>,
}
impl Block {
    fn new(b: usize, pos: &[usize], base: Vec<u8>) -> Self {
        let pos: Vec<u32> = pos.iter().map(|p| (p - b * BLOCK) as u32).collect();
        let mut j = 0;
        let near = (0..=BLOCK / NEAR)
            .map(|i| {
                while j < pos.len() && (pos[j] as usize) < i * NEAR {
                    j += 1
                }
                j as u32
            })
            .collect();
        Block { pos, base, near }
    }
    /// Both lists in one, by position.
    fn merge(&self, o: &Block) -> Block {
        let mut v: Vec<(usize, u8)> =
            [self, o].iter().flat_map(|b| b.pos.iter().map(|&p| p as usize).zip(b.base.iter().copied())).collect();
        v.sort_unstable();
        let (pos, base): (Vec<usize>, Vec<u8>) = v.into_iter().unzip();
        Block::new(0, &pos, base)
    }
}
impl Spots {
    pub fn none(glen: usize) -> Self {
        Self::split(glen, &[], &[])
    }
    fn split(glen: usize, pos: &[usize], base: &[u8]) -> Self {
        let at = |b: usize| pos.partition_point(|&p| p < b * BLOCK);
        let one = |b: usize| Block::new(b, &pos[at(b)..at(b + 1)], base[at(b)..at(b + 1)].to_vec());
        Spots {
            store: None,
            names: [""; 3],
            blocks: (0..glen.div_ceil(BLOCK)).map(|b| OnceLock::from(Arc::new(one(b)))).collect(),
            base: None,
        }
    }
    pub fn open(glen: usize, z: &Arc<Reader>, names: [&'static str; 3]) -> Self {
        if !z.has(names[0]) {
            return Self::none(glen);
        }
        if !z.has(names[2]) {
            // stores before version 0.2 have no block index
            let n = z.rows(names[0]);
            return Self::split(glen, &z.offsets(names[0], 0, n), &z.all(names[1]));
        }
        Spots {
            store: Some(z.clone()),
            names,
            blocks: (0..glen.div_ceil(BLOCK)).map(|_| OnceLock::new()).collect(),
            base: None,
        }
    }
    /// This list on top of an earlier one.
    pub fn over(mut self, base: Arc<Spots>) -> Self {
        if self.store.is_none() {
            self.blocks = self.blocks.iter().map(|_| OnceLock::new()).collect() // it was empty, now it is the earlier one
        }
        self.base = Some(base);
        self
    }
    pub fn block(&self, b: usize) -> &Arc<Block> {
        self.blocks[b].get_or_init(|| {
            let own = self.load(b);
            match &self.base {
                None => own.unwrap(),
                Some(base) => match own {
                    Some(own) if !own.pos.is_empty() => Arc::new(base.block(b).merge(&own)),
                    _ => base.block(b).clone(),
                },
            }
        })
    }
    /// The entries that are stored in this list itself.
    fn load(&self, b: usize) -> Option<Arc<Block>> {
        let z = self.store.as_ref()?;
        let p = z.read_alone(self.names[2], b, b + 2);
        let at = |i: usize| u64::from_le_bytes(p[i * 8..i * 8 + 8].try_into().unwrap()) as usize;
        let pos = z.wide(self.names[0], z.read_alone(self.names[0], at(0), at(1)));
        Some(Arc::new(Block::new(b, &pos, z.read_alone(self.names[1], at(0), at(1)))))
    }
    /// Call `f(position, base)` for every entry in genome range a..b.
    #[inline]
    pub fn each(&self, mut a: usize, b: usize, mut f: impl FnMut(usize, u8)) {
        while a < b {
            let i = a / BLOCK;
            let end = ((i + 1) * BLOCK).min(b);
            let k = self.block(i);
            let from = i * BLOCK;
            let (lo, hi) = ((a - from) as u32, (end - from) as u32);
            let mut j = k.near[lo as usize / NEAR] as usize;
            while j < k.pos.len() && k.pos[j] < hi {
                if k.pos[j] >= lo {
                    f(from + k.pos[j] as usize, k.base[j])
                }
                j += 1
            }
            a = end
        }
    }
    /// Load the blocks under genome ranges at once. Matters only behind a link.
    fn warm(&self, blocks: &[usize]) {
        if let Some(b) = &self.base {
            b.warm(blocks)
        }
        let Some(z) = self.store.as_ref().filter(|z| z.far.is_some()) else { return };
        for r in runs(blocks.iter().copied().filter(|&b| self.blocks[b].get().is_none())) {
            z.warm(&[(self.names[2], r.0, r.1 + 1)]);
            let p = z.u64s(self.names[2], r.0, r.1 + 1);
            let (x, y) = (p[0] as usize, *p.last().unwrap() as usize);
            z.warm(&[(self.names[0], x, y), (self.names[1], x, y)])
        }
    }
}
/// Neighbouring numbers as (first, last + 1).
fn runs(v: impl Iterator<Item = usize>) -> Vec<(usize, usize)> {
    let mut o: Vec<(usize, usize)> = vec![];
    for x in v {
        match o.last_mut() {
            Some(l) if l.1 == x => l.1 += 1,
            _ => o.push((x, x + 1)),
        }
    }
    o
}

pub struct Genome {
    pub names: Vec<String>,
    /// Offset of each contig, and the total length.
    pub start: Vec<usize>,
    /// Where the cohort's common base differs from the published one.
    pub patches: Arc<Spots>,
    /// Where the cohort varies, with the second base.
    pub sites: Arc<Spots>,
    store: Option<Arc<Reader>>,
    /// For appended samples: the genome of the first ones, which has the published bases. `pieces` is then empty.
    first: Option<Arc<Genome>>,
    /// Published base in the low four bits, the cohort's common base in the high four.
    pieces: Vec<OnceLock<Vec<u8>>>,
}
impl Genome {
    pub fn new(names: Vec<String>, start: Vec<usize>, patches: Spots, sites: Spots, store: Arc<Reader>) -> Self {
        let pieces = (0..start.last().unwrap().div_ceil(PIECE)).map(|_| OnceLock::new()).collect();
        Genome { names, start, patches: patches.into(), sites: sites.into(), store: Some(store), first: None, pieces }
    }
    /// The genome for samples that were appended after those of `last`; `first` holds the published bases.
    pub fn after(first: &Arc<Genome>, last: &Genome, patches: Spots, sites: Spots) -> Self {
        Genome {
            names: first.names.clone(),
            start: first.start.clone(),
            patches: patches.over(last.patches.clone()).into(),
            sites: sites.over(last.sites.clone()).into(),
            store: None,
            first: Some(first.clone()),
            pieces: vec![],
        }
    }
    /// From a genome that is in memory already.
    pub fn loaded(r: Reference, patches: Spots, sites: Spots) -> Self {
        let pieces = r.seq.chunks(PIECE).map(|c| OnceLock::from(c.to_vec())).collect();
        let mut g = Genome {
            names: r.names,
            start: r.start,
            patches: patches.into(),
            sites: sites.into(),
            store: None,
            first: None,
            pieces: vec![],
        };
        let raw: Vec<OnceLock<Vec<u8>>> = pieces;
        g.pieces =
            raw.into_iter().enumerate().map(|(i, c)| OnceLock::from(g.mix(i, c.into_inner().unwrap()))).collect();
        g
    }
    fn mix(&self, i: usize, mut b: Vec<u8>) -> Vec<u8> {
        for x in &mut b {
            *x |= *x << 4
        }
        let a = i * PIECE;
        self.patches.each(a, a + b.len(), |p, c| {
            let x = &mut b[p - a];
            *x = *x & 15 | c << 4
        });
        b
    }
    fn piece(&self, i: usize) -> &[u8] {
        if let Some(f) = &self.first {
            return f.piece(i);
        }
        self.pieces[i].get_or_init(|| {
            let end = ((i + 1) * PIECE).min(self.len());
            self.mix(i, self.store.as_ref().unwrap().read_alone("reference/base", i * PIECE, end))
        })
    }
    /// Fetch what lies under these genome ranges in as few round trips as possible. Local stores skip it.
    pub fn warm(&self, ranges: impl Iterator<Item = (usize, usize)>, bases: bool) {
        let far = |z: &Option<Arc<Reader>>| z.as_ref().is_some_and(|z| z.far.is_some());
        let from = self.first.as_deref().unwrap_or(self);
        if !far(&from.store) && !far(&from.sites.store) && !far(&self.sites.store) {
            return;
        }
        let mut p: Vec<usize> =
            ranges.filter(|r| r.0 < r.1).flat_map(|(a, b)| a / PIECE..=(b.min(self.len()) - 1) / PIECE).collect();
        p.sort_unstable();
        p.dedup();
        let mut b: Vec<usize> = p.iter().map(|x| x * PIECE / BLOCK).collect();
        b.dedup();
        std::thread::scope(|s| {
            s.spawn(|| self.sites.warm(&b));
            s.spawn(|| self.patches.warm(&b));
            if let Some(z) = from.store.as_ref().filter(|_| bases) {
                let r: Vec<_> = runs(p.into_iter().filter(|&i| from.pieces[i].get().is_none()))
                    .into_iter()
                    .map(|(x, y)| ("reference/base", x * PIECE, y * PIECE))
                    .collect();
                z.warm(&r)
            }
        })
    }
    #[allow(clippy::len_without_is_empty)]
    pub fn len(&self) -> usize {
        *self.start.last().unwrap()
    }
    /// The published base at a genome offset.
    #[inline]
    pub fn published(&self, g: usize) -> u8 {
        self.piece(g / PIECE)[g % PIECE] & 15
    }
    /// The cohort's common base at a genome offset.
    #[inline]
    pub fn common(&self, g: usize) -> u8 {
        if self.first.is_some() {
            let mut b = self.published(g);
            self.patches.each(g, g + 1, |_, c| b = c);
            return b;
        }
        self.piece(g / PIECE)[g % PIECE] >> 4
    }
    /// Append the cohort's common bases of range a..b.
    #[inline]
    pub fn copy_common(&self, mut a: usize, b: usize, out: &mut Vec<u8>) {
        if self.first.is_some() {
            let (from, at) = (a, out.len());
            while a < b {
                let (i, k) = (a / PIECE, a % PIECE);
                let n = (b - a).min(PIECE - k);
                out.extend(self.piece(i)[k..k + n].iter().map(|x| x & 15));
                a += n
            }
            self.patches.each(from, b, |p, c| out[at + p - from] = c);
            return;
        }
        while a < b {
            let (i, k) = (a / PIECE, a % PIECE);
            let n = (b - a).min(PIECE - k);
            out.extend(self.piece(i)[k..k + n].iter().map(|x| x >> 4));
            a += n
        }
    }
    /// The published genome, with the cohort's common bases beside it.
    pub fn reference(&self) -> Reference {
        use rayon::prelude::*;
        let (mut seq, mut code) = (vec![0u8; self.len()], vec![]);
        seq.par_chunks_mut(PIECE).enumerate().for_each(|(i, o)| {
            // not kept: all of a large genome would stay in memory twice
            let from = self.first.as_deref().unwrap_or(self);
            match (from.pieces[i].get(), &from.store) {
                (Some(p), _) => o.iter_mut().zip(p).for_each(|(o, x)| *o = x & 15),
                (None, z) => {
                    o.copy_from_slice(&z.as_ref().unwrap().read_alone("reference/base", i * PIECE, i * PIECE + o.len()))
                }
            }
        });
        code.extend_from_slice(&seq);
        self.patches.each(0, self.len(), |p, c| code[p] = c);
        Reference { names: self.names.clone(), start: self.start.clone(), seq, code }
    }
}
impl Bases for Genome {
    #[inline]
    fn at(&self, tid: i32, p: usize) -> u8 {
        let g = self.start[tid as usize] + p;
        if g < self.start[tid as usize + 1] {
            self.published(g)
        } else {
            4
        }
    }
    fn fetch(&self, tid: i32, p: usize, out: &mut [u8]) {
        let end = self.start[tid as usize + 1];
        let mut g = (self.start[tid as usize] + p).min(end);
        let n = out.len().min(end - g);
        let (mut known, past) = out.split_at_mut(n);
        past.fill(4);
        while !known.is_empty() {
            let k = g % PIECE;
            let m = known.len().min(PIECE - k);
            let (now, rest) = known.split_at_mut(m);
            for (o, x) in now.iter_mut().zip(&self.piece(g / PIECE)[k..k + m]) {
                *o = x & 15
            }
            known = rest;
            g += m
        }
    }
}

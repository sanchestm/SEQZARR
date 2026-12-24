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

const PIECE: usize = 1 << 18; // the chunk size of reference/base
pub struct Genome {
    pub names: Vec<String>,
    /// Offset of each contig, and the total length.
    pub start: Vec<usize>,
    /// Where the cohort's common base differs from the published one.
    patches: Vec<(u32, u8)>,
    store: Option<Arc<Reader>>,
    /// Published base in the low four bits, the cohort's common base in the high four.
    pieces: Vec<OnceLock<Vec<u8>>>,
}
impl Genome {
    pub fn new(names: Vec<String>, start: Vec<usize>, patches: Vec<(u32, u8)>, store: Arc<Reader>) -> Self {
        let pieces = (0..start.last().unwrap().div_ceil(PIECE)).map(|_| OnceLock::new()).collect();
        Genome { names, start, patches, store: Some(store), pieces }
    }
    /// From a genome that is in memory already.
    pub fn loaded(r: Reference, patches: Vec<(u32, u8)>) -> Self {
        let mut g = Genome { names: r.names, start: r.start, patches, store: None, pieces: vec![] };
        g.pieces = r.seq.chunks(PIECE).enumerate().map(|(i, c)| OnceLock::from(g.mix(i, c.to_vec()))).collect();
        g
    }
    fn mix(&self, i: usize, mut b: Vec<u8>) -> Vec<u8> {
        for x in &mut b {
            *x |= *x << 4
        }
        let (a, e) = (i * PIECE, i * PIECE + b.len());
        let from = self.patches.partition_point(|p| (p.0 as usize) < a);
        for &(p, c) in self.patches[from..].iter().take_while(|p| (p.0 as usize) < e) {
            let x = &mut b[p as usize - a];
            *x = *x & 15 | c << 4
        }
        b
    }
    fn piece(&self, i: usize) -> &[u8] {
        self.pieces[i].get_or_init(|| {
            let end = ((i + 1) * PIECE).min(self.len());
            self.mix(i, self.store.as_ref().unwrap().read("reference/base", i * PIECE, end))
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
        self.piece(g / PIECE)[g % PIECE] >> 4
    }
    /// Append the cohort's common bases of range a..b.
    #[inline]
    pub fn copy_common(&self, mut a: usize, b: usize, out: &mut Vec<u8>) {
        while a < b {
            let (i, k) = (a / PIECE, a % PIECE);
            let n = (b - a).min(PIECE - k);
            out.extend(self.piece(i)[k..k + n].iter().map(|x| x >> 4));
            a += n
        }
    }
    /// All common bases, for searches that scan the whole genome.
    pub fn all_common(&self) -> Vec<u8> {
        use rayon::prelude::*;
        let p: Vec<Vec<u8>> =
            (0..self.pieces.len()).into_par_iter().map(|i| self.piece(i).iter().map(|x| x >> 4).collect()).collect();
        p.concat()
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

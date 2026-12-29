//! Read placement on a 2-bit genome: syncmer lookup, then XOR + POPCNT. No suffix array, no dynamic programming.
//! Handles mismatches, one gap per read, and ends that do not fit. Mapping quality says how sure a place is; 0 is one of
//! several equal copies. Reads without a stretch that fits are returned unplaced.
use crate::store::Reference;
use rayon::prelude::*;
pub const K: usize = 21;
const S: usize = 11;
const W: usize = K - S + 1;
const CAP: usize = 200;
/// How many places of a read are compared base by base.
const TRY: usize = 40;
/// A clipped read is placed when its matches less 4 for each mismatch reach this.
const FIT: i32 = 30;
/// Mates are looked for within this many bases.
const NEAR: usize = 1000;
/// What reaching the end of the read is worth, so that a mismatch near it does not clip the read.
const END: i32 = 5;
/// Mates are placed apart when that saves more than this many differences.
const APART: u32 = 4;
const TB: u32 = 23;
/// Bits for a genome position in an index entry. 32 cover 4.29 Gb; longer genomes take more, up to 274 Gb.
const POS: u32 = 32;
const MOST: u32 = 38;
/// Bases per parallel piece of the index build.
const PIECE: usize = 1 << 18;
/// An index entry holds, from the top: the hash bits below the TB that pick the bucket, the position, and 1 strand bit. A
/// sorted bucket is searched by the hash bits: 31 of them, or fewer when positions need more than 32 bits.
#[derive(Clone, Copy)]
struct Entry {
    bits: u32,
}
impl Entry {
    /// For genomes of this many bases.
    fn new(len: usize) -> Self {
        let bits = (usize::BITS - len.leading_zeros()).max(POS);
        assert!(bits <= MOST, "FASTQ import covers genomes up to 274 Gb, this one has {len} bases");
        Entry { bits }
    }
    #[inline(always)]
    fn make(self, h: u64, p: usize, fw: bool) -> u64 {
        self.tag(h) << (self.bits + 1) | (p as u64) << 1 | fw as u64
    }
    /// The hash bits as they are found on top of an entry.
    #[inline(always)]
    fn tag(self, h: u64) -> u64 {
        h << TB >> (self.bits + 1)
    }
    #[inline(always)]
    fn top(self, e: u64) -> u64 {
        e >> (self.bits + 1)
    }
    #[inline(always)]
    fn pos(self, e: u64) -> usize {
        (e >> 1 & ((1 << self.bits) - 1)) as usize
    }
}
#[inline(always)]
fn bucket(h: u64) -> usize {
    (h >> (64 - TB)) as usize
}
/// The syncmers of a whole genome in order, as (bucket, entry). None spans two contigs; `starts` holds where each contig
/// starts, and the end of the genome. Pieces of a contig overlap by K - 1 bases, so each k-mer is seen once, and only a few
/// pieces are in memory at a time.
fn genome_syncmers(s: &[u8], starts: &[usize], en: Entry, mut f: impl FnMut(usize, u64)) {
    let pieces: Vec<(usize, usize)> = starts
        .windows(2)
        .flat_map(|c| (c[0]..c[1]).step_by(PIECE).map(|a| (a, (a + PIECE + K - 1).min(c[1]))))
        .collect();
    // many small contigs share one task
    let mut from = 0;
    while from < pieces.len() {
        let (mut to, mut bases) = (from, 0);
        while to < pieces.len() && bases < PIECE * 8 * rayon::current_num_threads() {
            bases += pieces[to].1 - pieces[to].0;
            to += 1
        }
        let found: Vec<Vec<(u32, u64)>> = pieces[from..to]
            .par_iter()
            .map(|&(a, b)| {
                let mut v = Vec::with_capacity((b - a) / 4);
                syncmers(&s[a..b], |p, h, fw| v.push((bucket(h) as u32, en.make(h, a + p, fw))));
                v
            })
            .collect();
        for (b, e) in found.into_iter().flatten() {
            f(b as usize, e)
        }
        from = to
    }
}
#[inline(always)]
fn mix(x: u64) -> u64 {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 32;
    z = z.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    z ^ z >> 32
}
/// Closed syncmers of canonical 21-mers over codes 0..3 (4 = N breaks the window). Calls f(start, hash, forward).
#[inline(always)]
pub fn syncmers(s: &[u8], mut f: impl FnMut(usize, u64, bool)) {
    let (mk, ms) = ((1u64 << (2 * K)) - 1, (1u64 << (2 * S)) - 1);
    let (mut a, mut b, mut c, mut d) = (0u64, 0u64, 0u64, 0u64);
    let mut ring = [u64::MAX; 16];
    let mut good = 0usize;
    let (mut mi, mut mv) = (0usize, u64::MAX);
    for i in 0..s.len() {
        let x = s[i];
        if x > 3 {
            good = 0;
            mv = u64::MAX;
            continue;
        }
        let x = x as u64;
        good += 1;
        a = (a << 2 | x) & mk;
        b = b >> 2 | (3 - x) << (2 * K - 2);
        c = (c << 2 | x) & ms;
        d = d >> 2 | (3 - x) << (2 * S - 2);
        if good >= S {
            let h = mix(c.min(d));
            ring[i & 15] = h;
            if h <= mv {
                mv = h;
                mi = i
            } else if mi + W <= i {
                mv = u64::MAX;
                for j in i + 1 - W.min(good - S + 1)..=i {
                    if ring[j & 15] <= mv {
                        mv = ring[j & 15];
                        mi = j
                    }
                }
            }
        }
        if good >= K && a != b {
            let first = ring[(i + 1 - W) & 15];
            if first == mv || ring[i & 15] == mv {
                f(i + 1 - K, mix(a.min(b)), a < b)
            }
        }
    }
}
/// The same for any alphabet of LETTERS codes in BITS bits; codes from LETTERS on break the window. STRANDS: a k-mer and its
/// reverse complement count as one, which only makes sense for DNA.
#[inline(always)]
pub fn kmers<const BITS: usize, const LETTERS: u8, const K: usize, const S: usize, const STRANDS: bool>(
    s: &[u8],
    mut f: impl FnMut(usize, u64, bool),
) {
    let w = K - S + 1;
    let (mk, ms) = ((1u64 << (BITS * K)) - 1, (1u64 << (BITS * S)) - 1);
    let (mut a, mut b, mut c, mut d) = (0u64, 0u64, 0u64, 0u64);
    let mut ring = [u64::MAX; 16];
    let mut good = 0usize;
    let (mut mi, mut mv) = (0usize, u64::MAX);
    for i in 0..s.len() {
        let x = s[i];
        if x >= LETTERS {
            good = 0;
            mv = u64::MAX;
            continue;
        }
        let x = x as u64;
        good += 1;
        a = (a << BITS | x) & mk;
        c = (c << BITS | x) & ms;
        if STRANDS {
            b = b >> BITS | (3 - x) << (BITS * K - BITS);
            d = d >> BITS | (3 - x) << (BITS * S - BITS);
        }
        if good >= S {
            let h = mix(if STRANDS { c.min(d) } else { c });
            ring[i & 15] = h;
            if h <= mv {
                mv = h;
                mi = i
            } else if mi + w <= i {
                mv = u64::MAX;
                for j in i + 1 - w.min(good - S + 1)..=i {
                    if ring[j & 15] <= mv {
                        mv = ring[j & 15];
                        mi = j
                    }
                }
            }
        }
        if good >= K && !(STRANDS && a == b) {
            let first = ring[(i + 1 - w) & 15];
            if first == mv || ring[i & 15] == mv {
                f(i + 1 - K, mix(if STRANDS { a.min(b) } else { a }), !STRANDS || a < b)
            }
        }
    }
}
pub fn pack(s: &[u8]) -> Vec<u64> {
    let mut o = vec![0u64; s.len() / 32 + 3];
    for (i, &x) in s.iter().enumerate() {
        o[i / 32] |= (x as u64 & 3) << (2 * (i % 32))
    }
    o
}
#[inline(always)]
fn word(p: &[u64], i: usize) -> u64 {
    let (w, s) = (i / 32, 2 * (i % 32));
    if s == 0 {
        p[w]
    } else {
        p[w] >> s | p[w + 1] << (64 - s)
    }
}
#[inline(always)]
fn diff(a: u64, b: u64) -> u64 {
    let x = a ^ b;
    (x | x >> 1) & 0x5555_5555_5555_5555
}
pub struct Index {
    en: Entry,
    off: Vec<u64>,
    ent: Vec<u64>,
    pub g: Vec<u64>,
    len: usize,
    pub starts: Vec<usize>,
}
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub pos: usize,
    pub contig: u32,
    pub rev: bool,
    pub mm: u32,
    pub cut: u16,
    pub gap: i16,
    pub mapq: u8,
    /// Bases left out at the left and right end on the genome. `pos` is the first base after them, and `cut` counts from it.
    pub clip: [u16; 2],
}
impl Hit {
    /// How sure the place of a clipped read can be: a short stretch may be a piece of another place with gaps.
    fn most(&self, len: usize) -> u8 {
        (len - self.clip[0] as usize - self.clip[1] as usize).saturating_sub(FIT as usize).min(60) as u8
    }
    fn near(&self, o: &Hit) -> bool {
        self.contig == o.contig && self.rev == o.rev && self.pos.abs_diff(o.pos) <= 40
    }
}
struct Q {
    f: Vec<u64>,
    r: Vec<u64>,
    l: usize,
    /// Differences that a place would have which the lookup did not find: it lacks every 21-mer that was looked up, and those
    /// that do not overlap cost one each.
    unseen: u32,
}
/// Mapping quality from the differences of a place and of the next best one.
fn sure(best: u32, other: u32) -> u8 {
    (other.saturating_sub(best) * 10).min(60) as u8
}
/// Mapping quality of the first of these places of one read, judged without its mate.
fn alone(v: &[Hit], q: &Q) -> u8 {
    let Some(h) = v.first() else { return 0 };
    let other = v[1..].iter().find(|o| o.pos.abs_diff(h.pos) > 40).map_or(q.unseen, |o| o.mm.min(q.unseen));
    sure(h.mm, other)
}
/// The reverse complement, with N kept.
fn flip(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| if b < 4 { 3 - b } else { 4 }).collect()
}
impl Index {
    pub fn new(rf: &Reference) -> Self {
        Self::with(rf, Entry::new(rf.seq.len()))
    }
    fn with(rf: &Reference, en: Entry) -> Self {
        // Count, then write each entry straight into its bucket: the genome is read twice, but there is no second copy.
        let mut off = vec![0u64; (1 << TB) + 1];
        genome_syncmers(&rf.seq, &rf.start, en, |b, _| off[b + 1] += 1);
        for i in 0..1 << TB {
            off[i + 1] += off[i]
        }
        let mut ent = vec![0u64; off[1 << TB] as usize];
        // off[b] moves from the start of bucket b to its end, which is the start of the next one
        genome_syncmers(&rf.seq, &rf.start, en, |b, e| {
            ent[off[b] as usize] = e;
            off[b] += 1
        });
        off.copy_within(0..1 << TB, 1);
        off[0] = 0;
        let mut rest = &mut ent[..];
        let mut parts = vec![];
        for o in off.windows(1025).step_by(1024) {
            let (now, later) = rest.split_at_mut((o[1024] - o[0]) as usize);
            parts.push((o, now));
            rest = later
        }
        parts.into_par_iter().for_each(|(o, part)| {
            for w in o.windows(2) {
                part[(w[0] - o[0]) as usize..(w[1] - o[0]) as usize].sort_unstable()
            }
        });
        Index { en, off, ent, g: pack(&rf.seq), len: rf.seq.len(), starts: rf.start.clone() }
    }
    pub fn bytes(&self) -> usize {
        self.off.len() * 8 + self.ent.len() * 8 + self.g.len() * 8
    }
    #[inline(always)]
    fn get(&self, h: u64) -> &[u64] {
        let b = bucket(h);
        let e = &self.ent[self.off[b] as usize..self.off[b + 1] as usize];
        let k = self.en.tag(h);
        let a = e.partition_point(|&x| self.en.top(x) < k);
        let n = e[a..].iter().take(CAP + 1).take_while(|&&x| self.en.top(x) == k).count(); // more are not looked at
        &e[a..a + n]
    }
    /// All entries of a k-mer, by position.
    fn all(&self, h: u64) -> &[u64] {
        let b = bucket(h);
        let e = &self.ent[self.off[b] as usize..self.off[b + 1] as usize];
        let k = self.en.tag(h);
        let a = e.partition_point(|&x| self.en.top(x) < k);
        let n = e[a..].partition_point(|&x| self.en.top(x) == k);
        &e[a..a + n]
    }
    fn ham(&self, q: &[u64], l: usize, p: usize, max: u32) -> u32 {
        let mut n = 0;
        let mut i = 0;
        while i < l {
            let mut d = diff(q[i / 32], word(&self.g, p + i));
            if l - i < 32 {
                d &= (1u64 << (2 * (l - i))) - 1
            }
            n += d.count_ones();
            if n > max {
                return n;
            }
            i += 32
        }
        n
    }
    /// The contig that holds all of `span` bases from genome offset p. None when they cross its end.
    fn contig(&self, p: usize, span: usize) -> Option<u32> {
        let t = self.starts.partition_point(|&a| a <= p) - 1;
        (p + span <= *self.starts.get(t + 1)?).then_some(t as u32)
    }
    /// Best split between two diagonals: bases before `cut` on p1, the rest shifted by the gap. None when the read is too
    /// short to have a base on both sides of an insertion.
    fn split(&self, q: &[u64], l: usize, p1: usize, p2: usize) -> Option<(u32, u16)> {
        let ins = p1.saturating_sub(p2);
        let mis = |p: usize, i: usize| (diff(q[i / 32] >> (2 * (i % 32)) & 3, word(&self.g, p + i) & 3) != 0) as u32;
        let mut suf = vec![0u32; l + 1];
        for i in (0..l).rev() {
            suf[i] = suf[i + 1] + mis(p2, i)
        }
        let mut pre = 0;
        let mut b = None;
        for c in 1..l.saturating_sub(ins) {
            pre += mis(p1, c - 1);
            let t = pre + suf[c + ins];
            if b.is_none_or(|(m, _)| t < m) {
                b = Some((t, c as u16))
            }
        }
        b
    }
    fn cand(&self, s: &[u8], out: &mut Vec<Hit>, tmp: &mut Vec<(u64, u32)>) -> Q {
        let l = s.len();
        let r: Vec<u8> = s.iter().rev().map(|&b| if b < 4 { 3 - b } else { 0 }).collect();
        let mut q = Q { f: pack(s), r: pack(&r), l, unseen: 0 };
        let (mut free, mut many) = (0, false);
        tmp.clear();
        out.clear();
        syncmers(s, |p, h, fw| {
            let e = self.get(h);
            if e.len() <= CAP {
                if p >= free {
                    q.unseen += 1;
                    free = p + K
                }
                for &x in e {
                    let same = (x & 1 == 1) == fw;
                    let g = self.en.pos(x) as i64;
                    let d = if same { g - p as i64 } else { g - (l - K - p) as i64 };
                    if d >= 0 && d as usize + l <= self.len {
                        tmp.push(((d as u64) << 1 | !same as u64, 1))
                    }
                }
            } else {
                many = true
            }
        });
        tmp.sort_unstable();
        let mut i = 0;
        let mut v: Vec<(u32, u64)> = vec![];
        while i < tmp.len() {
            let mut j = i;
            while j < tmp.len() && tmp[j].0 == tmp[i].0 {
                j += 1
            }
            v.push(((j - i) as u32, tmp[i].0));
            i = j
        }
        v.sort_unstable_by_key(|x| std::cmp::Reverse(x.0));
        if !many {
            q.unseen *= 3 // nothing in the read hints at further copies, and a place that shares no 21-mer differs a lot
        }
        if let Some(x) = v.get(TRY) {
            q.unseen = q.unseen.saturating_sub(x.0) // places with this many 21-mers are not compared
        }
        let mut lim = (l / 5) as u32;
        for &(_, x) in v.iter().take(TRY) {
            let (p, rev) = ((x >> 1) as usize, x & 1 == 1);
            let m = self.ham(if rev { &q.r } else { &q.f }, l, p, lim);
            if m > lim {
                continue;
            }
            if let Some(contig) = self.contig(p, l) {
                out.push(Hit { pos: p, contig, rev, mm: m, cut: 0, gap: 0, mapq: 0, clip: [0; 2] });
                lim = lim.min(m + 6)
            }
        }
        if out.iter().map(|h| h.mm).min().unwrap_or(99) > 4 {
            for a in 0..v.len().min(6) {
                for b in 0..v.len().min(6) {
                    let (x, y) = (v[a].1, v[b].1);
                    if a == b || x & 1 != y & 1 {
                        continue;
                    }
                    let (p1, p2) = ((x >> 1) as usize, (y >> 1) as usize);
                    let g = p2 as i64 - p1 as i64;
                    if g == 0 || g.abs() > 32 {
                        continue;
                    }
                    let rev = x & 1 == 1;
                    let Some((m, c)) = self.split(if rev { &q.r } else { &q.f }, l, p1, p2) else { continue };
                    let cost = m + 3;
                    if cost > lim {
                        continue;
                    }
                    if let Some(contig) = self.contig(p1, (l as i64 + g) as usize) {
                        lim = cost + 6;
                        out.push(Hit { pos: p1, contig, rev, mm: cost, cut: c, gap: g as i16, mapq: 0, clip: [0; 2] })
                    }
                }
            }
        }
        out.sort_unstable_by_key(|h| (h.mm, h.pos));
        out.dedup_by_key(|h| (h.pos, h.rev));
        q
    }
    /// The best stretch of a read (or of its reverse complement) at genome offset p: score, start and end.
    fn stretch(&self, s: &[u8], p: usize) -> (i32, usize, usize) {
        let l = s.len();
        let (mut e, mut from) = (END, 0);
        let mut b = (0, 0, 0);
        for i in 0..l {
            if e < 0 {
                e = 0;
                from = i
            }
            e += self.score(s, p, i);
            let z = e + if i + 1 == l { END } else { 0 };
            if z > b.0 {
                b = (z, from, i + 1)
            }
        }
        (b.0 - if b.1 == 0 { END } else { 0 } - if b.2 == l { END } else { 0 }, b.1, b.2)
    }
    /// 1 for a match, -4 for a mismatch or an N.
    #[inline(always)]
    fn score(&self, s: &[u8], p: usize, i: usize) -> i32 {
        let g = p + i;
        if (self.g[g / 32] >> (2 * (g % 32)) & 3) as u8 == s[i] {
            1
        } else {
            -4
        }
    }
    /// Leave out the ends of a placed read that do not fit, such as an adapter. With many differences, a gap or another place
    /// may explain the read better.
    fn fit(&self, s: &[u8], h: Hit, mate: Option<&Hit>) -> Hit {
        if h.mm < 3 {
            return h;
        }
        let l = s.len();
        let (z, a, b) = match h.gap {
            0 if h.rev => self.stretch(&flip(s), h.pos),
            0 => self.stretch(s, h.pos),
            _ => (l as i32 - 5 * h.mm as i32, 0, l),
        };
        if h.mm > 4 {
            if let Some((_, better)) = self.part(s, mate).filter(|x| x.0 > z + 5) {
                return better;
            }
        }
        if z < FIT || b - a == l {
            return h;
        }
        Hit { pos: h.pos + a, clip: [a as u16, (l - b) as u16], ..h }
    }
    /// The best stretch of a read that fits nowhere in full, with at most one gap. Of 21-mers with many copies, those near the
    /// mate are looked up; without a mate and any rarer 21-mer, some copies are tried. Returns its score too.
    fn part(&self, s: &[u8], mate: Option<&Hit>) -> Option<(i32, Hit)> {
        let l = s.len();
        if l < K {
            return None;
        }
        let r = flip(s);
        let mut d: Vec<(u64, u32)> = vec![];
        let mut many: Vec<(usize, &[u64], bool)> = vec![];
        let add = |d: &mut Vec<(u64, u32)>, e: &[u64], step: usize, p: usize, fw: bool| {
            for &x in e.iter().step_by(step) {
                let same = (x & 1 == 1) == fw;
                let o = self.en.pos(x) as i64 - if same { p } else { l - K - p } as i64;
                if o >= 0 && o as usize + l <= self.len {
                    d.push(((o as u64) << 1 | !same as u64, 1))
                }
            }
        };
        syncmers(s, |p, h, fw| {
            let e = self.all(h);
            if e.len() <= CAP {
                return add(&mut d, e, 1, p, fw);
            }
            if let Some(m) = mate {
                let at = |g: usize| e.partition_point(|&x| self.en.pos(x) < g);
                let a = at(m.pos.saturating_sub(NEAR));
                add(&mut d, &e[a..at(m.pos + NEAR).min(a + CAP)], 1, p, fw)
            }
            many.push((p, e, fw))
        });
        let mut unsure = many.len() * 2 > d.len();
        if d.is_empty() {
            many.sort_by_key(|x| x.1.len());
            for &(p, e, fw) in many.iter().take(3) {
                add(&mut d, e, e.len().div_ceil(CAP), p, fw)
            }
        }
        d.sort_unstable();
        d.dedup_by(|b, a| {
            let same = a.0 == b.0;
            a.1 += if same { b.1 } else { 0 };
            same
        });
        let near = |x: u64| mate.is_some_and(|m| ((x >> 1) as usize).abs_diff(m.pos) < NEAR && (x & 1 == 1) != m.rev);
        d.sort_by_key(|x| (std::cmp::Reverse(x.1 + if near(x.0) { 1000 } else { 0 }), x.0));
        unsure |= d.len() > TRY;
        d.truncate(TRY);
        let side = |x: u64| if x & 1 == 1 { &r[..] } else { s };
        let mut v: Vec<(i32, u64, usize, usize)> = d
            .iter()
            .map(|&(x, _)| {
                let (z, a, b) = self.stretch(side(x), (x >> 1) as usize);
                (z, x, a, b)
            })
            .collect();
        v.sort_by_key(|x| (-(x.0 + if near(x.1) { 10 } else { 0 }), x.1));
        let &(z, x, a, b) = v.first()?;
        let first = (x >> 1) as usize;
        let mm = |z: i32, n: usize| (n as i32 - z) as u32 / 5;
        let (mut best, mut end) = (z, first + b);
        let clip = |a: usize, b: usize| [a as u16, (l - b) as u16];
        let mut h = Hit {
            pos: first + a,
            contig: 0,
            rev: x & 1 == 1,
            mm: mm(z, b - a),
            cut: 0,
            gap: 0,
            mapq: 0,
            clip: clip(a, b),
        };
        // one gap: the best stretch up to a cut on one diagonal, and from there on another
        let mut after = vec![(0i32, l); l + 1]; // score and end of the best stretch that starts here
        for &(_, y, ..) in v.iter().skip(1).take(12).filter(|_| z < l as i32 - 5) {
            for (x, y) in [(x, y), (y, x)] {
                let (p1, p2) = ((x >> 1) as usize, (y >> 1) as usize);
                let gap = p2 as i64 - p1 as i64;
                if (x ^ y) & 1 == 1 || gap == 0 || gap.abs() > 100 {
                    continue;
                }
                let (q, ins) = (side(x), (-gap).max(0) as usize);
                for i in (0..l).rev() {
                    let (t, to) = after[i + 1];
                    let z = t + self.score(q, p2, i);
                    after[i] = if z <= 0 { (0, i) } else { (z, if t > 0 { to } else { i + 1 }) }
                }
                let (mut e, mut from) = (0, 0);
                for c in 1..l.saturating_sub(ins) {
                    if e <= 0 {
                        e = 0;
                        from = c - 1
                    }
                    e += self.score(q, p1, c - 1);
                    let (t, to) = after[c + ins];
                    let z = e + t - 6 - gap.unsigned_abs().ilog2() as i32;
                    if e > 9 && t > 9 && z > best + 3 {
                        (best, end) = (z, p2 + to);
                        h = Hit {
                            pos: p1 + from,
                            mm: 3 + mm(e + t, to - from - ins),
                            cut: (c - from) as u16,
                            gap: gap as i16,
                            clip: clip(from, to),
                            ..h
                        }
                    }
                }
            }
        }
        if best < FIT {
            return None;
        }
        h.contig = self.contig(h.pos, end - h.pos)?;
        let other = v.iter().find(|o| ((o.1 >> 1) as usize).abs_diff(first) > 120).map_or(0, |o| o.0);
        h.mapq = ((best - other).max(0) * 40 / best).min(25) as u8;
        if near(x) {
            h.mapq = h.mapq.min(mate.unwrap().mapq) // found through its mate, so no surer than that
        } else if unsure {
            h.mapq = 0
        }
        Some((best, h))
    }
    /// Place a read that has no mate.
    pub fn single(&self, a: &[u8]) -> Option<Hit> {
        let mut x = vec![];
        let q = self.cand(a, &mut x, &mut vec![]);
        let h = if let Some(h) = x.first() { self.fit(a, *h, None) } else { self.part(a, None)?.1 };
        let same = |x: &[Hit]| x.first().is_some_and(|y| h.near(y));
        let mapq = if h.clip != [0; 2] {
            let [left, right] = if h.rev { [h.clip[1], h.clip[0]] } else { h.clip };
            let q = self.cand(&a[left as usize..a.len() - right as usize], &mut x, &mut vec![]);
            if same(&x) {
                alone(&x, &q).min(h.most(a.len()))
            } else {
                h.mapq * x.is_empty() as u8
            }
        } else if same(&x) {
            alone(&x, &q)
        } else {
            h.mapq
        };
        Some(Hit { mapq, ..h })
    }
    /// Place a pair on one contig; a mate that fails on its own is searched for within 1 kb of the other.
    pub fn pair(&self, a: &[u8], b: &[u8]) -> [Option<Hit>; 2] {
        let s = [a, b];
        let mut h = self.whole(a, b);
        for k in 0..2 {
            h[k] = h[k].map(|x| self.fit(s[k], x, h[1 - k].as_ref()))
        }
        let alone = h[0].is_none() && h[1].is_none();
        for k in 0..2 {
            if h[k].is_none() {
                h[k] = self.part(s[k], h[1 - k].as_ref()).map(|x| x.1)
            }
        }
        if alone && h[1].is_some() {
            // the first was tried before the place of its mate was known
            h[0] = self.part(a, h[1].as_ref()).map(|x| x.1).or(h[0])
        }
        self.weigh(s, h)
    }
    /// Mapping quality of clipped reads: how sure the place is for the parts that were kept, looked up again on their own.
    fn weigh(&self, s: [&[u8]; 2], mut h: [Option<Hit>; 2]) -> [Option<Hit>; 2] {
        if h.iter().flatten().all(|x| x.clip == [0; 2]) {
            return h;
        }
        let kept = |k: usize| {
            let [left, right] = h[k].map_or([0; 2], |x| if x.rev { [x.clip[1], x.clip[0]] } else { x.clip });
            &s[k][left as usize..s[k].len() - right as usize]
        };
        let again = self.whole(kept(0), kept(1));
        for (x, (y, s)) in h.iter_mut().zip(again.iter().zip(s.map(|x| x.len()))) {
            if let (Some(x), Some(y)) = (x, y) {
                x.mapq = if x.near(y) { y.mapq.min(x.most(s)) } else { 0 }
            }
        }
        h
    }
    fn whole(&self, a: &[u8], b: &[u8]) -> [Option<Hit>; 2] {
        let (mut x, mut y, mut t) = (vec![], vec![], vec![]);
        let qa = self.cand(a, &mut x, &mut t);
        let qb = self.cand(b, &mut y, &mut t);
        let rescue = |o: &Hit, q: &Q| -> Option<Hit> {
            let (lo, hi) =
                if o.rev { (o.pos.saturating_sub(1000), o.pos + 50) } else { (o.pos.saturating_sub(50), o.pos + 1000) };
            let w = if o.rev { &q.f } else { &q.r };
            let (first, end) = (self.starts[o.contig as usize], self.starts[o.contig as usize + 1]);
            let mut max = q.l as u32 / 5;
            let mut b = None;
            for p in lo.max(first)..hi.min((end + 1).saturating_sub(q.l)) {
                if diff(w[0], word(&self.g, p)).count_ones() > 10 {
                    continue;
                }
                let m = self.ham(w, q.l, p, max);
                if m < max {
                    max = m;
                    b = Some(p)
                }
            }
            b.map(|pos| Hit { pos, contig: o.contig, rev: !o.rev, mm: max, cut: 0, gap: 0, mapq: 0, clip: [0; 2] })
        };
        let ok = |p: &Hit, q: &Hit| {
            p.contig == q.contig && p.rev != q.rev && {
                let (f, r) = if p.rev { (q.pos, p.pos) } else { (p.pos, q.pos) };
                r + 50 > f && r < f + 1000
            }
        };
        let mut resc = false;
        let mut s: Vec<(u32, Hit, Hit)> = vec![];
        for p in x.iter().take(TRY) {
            for q in y.iter().take(TRY) {
                if ok(p, q) {
                    s.push((p.mm + q.mm, *p, *q))
                }
            }
        }
        if s.is_empty() {
            resc = true;
            if let Some(p) = x.first() {
                if let Some(q) = rescue(p, &qb) {
                    s.push((p.mm + q.mm, *p, q))
                }
            }
            if let Some(q) = y.first() {
                if let Some(p) = rescue(q, &qa) {
                    s.push((p.mm + q.mm, p, *q))
                }
            }
        }
        s.sort_by_key(|x| x.0);
        // two places that fit each mate much better are not a pair, for example where a rat differs from its reference
        if let (Some(p), Some(q)) = (x.first(), y.first()) {
            s.retain(|o| o.0 <= p.mm + q.mm + APART)
        }
        if !s.is_empty() {
            let (c, mut p, mut q) = s[0];
            let far = s[1..].iter().find(|o| o.1.pos.abs_diff(p.pos) > 40 || o.2.pos.abs_diff(q.pos) > 40).map(|o| o.0);
            // a pair elsewhere may also have one or both mates where the lookup did not see them
            let solo = |v: &[Hit], h: &Hit| v.iter().filter(|o| o.pos.abs_diff(h.pos) > 40).map(|o| o.mm).min();
            let (x2, y2) = (solo(&x, &p).unwrap_or(99), solo(&y, &q).unwrap_or(99));
            let hidden = (qa.unseen + qb.unseen).min(x2 + qb.unseen.min(APART)).min(y2 + qa.unseen.min(APART));
            let mut m = sure(c, far.unwrap_or(99).min(hidden));
            let close = |v: &[Hit]| v.len() > 1 && v[1].mm <= v[0].mm + 1;
            if resc {
                m = if qa.unseen < p.mm + 2 || qb.unseen < q.mm + 2 || close(&x) || close(&y) { 0 } else { m.min(20) };
                if c > 8 {
                    m = m.min(10)
                }
            }
            if far.is_none() && x2 <= p.mm && y2 <= q.mm {
                p.mapq = m.min(15);
                q.mapq = m.min(15)
            } else {
                p.mapq = m;
                q.mapq = m
            }
            return [Some(p), Some(q)];
        }
        let one =
            |v: &[Hit], q: &Q| v.first().map(|h| Hit { mapq: if h.mm > 6 { 0 } else { alone(v, q).min(25) }, ..*h });
        [one(&x, &qa), one(&y, &qb)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const EN: Entry = Entry { bits: POS };
    /// Random bases 0..3.
    fn bases(n: usize, mut x: u64) -> Vec<u8> {
        let mut next = || {
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            mix(x)
        };
        (0..n).map(|_| (next() >> 62) as u8).collect()
    }
    fn genome(seq: Vec<u8>) -> Reference {
        Reference { names: vec!["chr1".into()], start: vec![0, seq.len()], seq, code: vec![] }
    }
    fn mate(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&b| if b < 4 { 3 - b } else { 4 }).collect()
    }
    /// Pairs of 100 bases taken at `at`, 300 bases apart, must come back at the same place.
    fn places(ix: &Index, seq: &[u8], at: impl Iterator<Item = usize>) {
        for p in at {
            let (a, b) = (seq[p..p + 100].to_vec(), mate(&seq[p + 200..p + 300]));
            let [x, y] = ix.pair(&a, &b).map(|h| h.expect("placed"));
            assert_eq!((x.pos, x.rev, x.mm, x.mapq), (p, false, 0, 60));
            assert_eq!((y.pos, y.rev, y.mm, y.mapq), (p + 200, true, 0, 60));
            let [y, x] = ix.pair(&b, &a).map(|h| h.expect("placed"));
            assert_eq!((x.pos, x.rev, y.pos, y.rev), (p, false, p + 200, true));
        }
    }
    #[test]
    fn entries_hold_every_position() {
        for h in [0, 1, 0x0123_4567_89AB_CDEF, u64::MAX] {
            for len in [1000, 2_650_000_000, (1 << 32) - 1, 1 << 32, 17_000_000_000, (1 << MOST) - 1] {
                let en = Entry::new(len);
                assert_eq!(en.bits == POS, len < 1 << 32);
                for p in [0, 1, len / 2, len - 1] {
                    for fw in [false, true] {
                        let e = en.make(h, p, fw);
                        assert_eq!((en.top(e), en.pos(e), e & 1 == 1), (en.tag(h), p, fw));
                    }
                }
                // bucket and tag together are the top bits of the hash: 54 for genomes up to 4.29 Gb
                assert_eq!((bucket(h) as u64) << (63 - en.bits) | en.tag(h), h >> (en.bits - 22));
            }
        }
    }
    #[test]
    fn pieces_find_the_syncmers_of_the_whole_genome() {
        let mut s = bases(3 * PIECE + 1234, 1);
        s[PIECE - 5..PIECE + 3].fill(4); // an N run across one border
        s[2 * PIECE + 7] = 4;
        for len in [0, 1, K - 1, K, PIECE, PIECE + 1, PIECE + K, s.len()] {
            let (mut whole, mut pieces) = (vec![], vec![]);
            syncmers(&s[..len], |p, h, fw| whole.push((bucket(h), EN.make(h, p, fw))));
            genome_syncmers(&s[..len], &[0, len], EN, |b, e| pieces.push((b, e)));
            assert_eq!(whole, pieces, "{len} bases");
        }
    }
    #[test]
    fn no_syncmer_spans_two_contigs() {
        let s = bases(3 * PIECE, 4);
        let starts = [0, 5, 5, 40, 1000, PIECE + 1000, 2 * PIECE + 7, s.len()];
        let (mut whole, mut pieces) = (vec![], vec![]);
        for c in starts.windows(2) {
            syncmers(&s[c[0]..c[1]], |p, h, fw| whole.push((bucket(h), EN.make(h, c[0] + p, fw))))
        }
        genome_syncmers(&s, &starts, EN, |b, e| pieces.push((b, e)));
        assert_eq!(whole, pieces);
    }
    #[test]
    fn every_syncmer_can_be_looked_up() {
        let mut s = bases(400_000, 2);
        s.extend_from_within(1000..60_000); // a repeat, so that some have two places
        let ix = Index::new(&genome(s.clone()));
        let mut n = 0;
        syncmers(&s, |p, h, fw| {
            n += 1;
            let e = ix.get(h);
            assert!(e.contains(&EN.make(h, p, fw)) && e.is_sorted() && e.iter().all(|&x| EN.top(x) == EN.tag(h)))
        });
        assert_eq!(n, ix.ent.len());
    }
    #[test]
    fn pairs_are_placed() {
        let s = bases(700_000, 3);
        let ix = Index::new(&genome(s.clone()));
        places(&ix, &s, (50..s.len() - 400).step_by(7919));
        assert!(ix.pair(&bases(100, 4), &bases(100, 5)).iter().all(|h| h.is_none()))
    }
    /// An end that is not from the genome is left out, whichever strand the read is from, with and without a mate.
    #[test]
    fn foreign_ends_are_clipped() {
        let s = bases(300_000, 21);
        let ix = Index::new(&genome(s.clone()));
        for (i, p) in (500..s.len() - 500).step_by(3989).enumerate() {
            let n = 15 + i % 45;
            let mut a = s[p..p + 100].to_vec();
            a[100 - n..].copy_from_slice(&bases(n, 900 + i as u64));
            for (read, rev) in [(a.clone(), false), (mate(&a), true)] {
                let h = ix.single(&read).expect("placed");
                assert!(h.pos == p && h.rev == rev && h.clip[0] == 0 && h.mapq > 0, "{n}: {h:?}");
                assert!((h.clip[1] as usize).abs_diff(n) < 8, "{n}: {h:?}")
            }
            let [x, y] = ix.pair(&a, &mate(&s[p + 200..p + 300])).map(Option::unwrap);
            assert!(x.pos == p && x.mapq >= 10 && y.pos == p + 200 && y.clip == [0; 2], "{n}: {x:?} {y:?}")
        }
    }
    /// A read from a repeat with more copies than are looked at is placed next to its mate, one without a mate is not trusted.
    #[test]
    fn repeats_are_placed_by_their_mate() {
        let unit = bases(150, 31);
        let s: Vec<u8> = (0..2 * CAP as u64).flat_map(|i| [bases(700, 1000 + i), unit.clone()].concat()).collect();
        let ix = Index::new(&genome(s.clone()));
        for k in (1..2 * CAP).step_by(17) {
            let p = k * 850 + 700;
            let [x, y] = ix.pair(&s[p - 250..p - 150], &mate(&unit[20..120])).map(Option::unwrap);
            assert_eq!((x.pos, y.pos, y.rev), (p - 250, p + 20, true));
            let h = ix.single(&unit[20..120]).expect("placed");
            assert_eq!((h.mapq, h.mm), (0, 0))
        }
    }
    /// A short read whose first 21 bases occur again `gap` bases further on has no room for a gap that long.
    #[test]
    fn short_reads_in_repeats() {
        let gap = 30;
        let mut placed = 0;
        for i in 0..100 {
            let unit = bases(K, 100 + i);
            let mut s = [bases(3000, 200 + i), unit.clone(), bases(gap - K, 300 + i)].concat();
            s.extend([unit.clone(), bases(3000, 400 + i)].concat());
            let ix = Index::new(&genome(s.clone()));
            for l in K..=40 {
                let read = [unit.clone(), bases(l - K, 500 + i)].concat();
                let [a, b] = ix.pair(&read, &mate(&s[3200..3300]));
                assert_eq!(b.map(|h| h.pos), Some(3200));
                if let Some(h) = a {
                    let (cut, ins) = (h.cut as usize, (-h.gap).max(0) as usize);
                    assert!(h.gap == 0 || cut > 0 && cut + ins < l, "{l} bases: {h:?}");
                    placed += 1
                }
            }
        }
        assert!(placed > 0)
    }
    #[test]
    fn pairs_at_the_ends_of_contigs() {
        let s = bases(200_000, 6);
        let mut rf = genome(s.clone());
        rf.names = ["a", "b", "c"].map(String::from).into();
        rf.start = vec![0, 90_000, 90_120, s.len()];
        let ix = Index::new(&rf);
        for (t, w) in rf.start.windows(2).enumerate().filter(|x| x.0 != 1) {
            for p in [w[0], w[0] + 1, w[1] - 301, w[1] - 300] {
                places(&ix, &s, [p].into_iter());
                // ten differences leave no 21-mer to look up, so this read is found through its mate
                for from in [p, p + 200] {
                    let (mut a, b) = (s[from..from + 100].to_vec(), &s[2 * p + 200 - from..2 * p + 300 - from]);
                    (5..100).step_by(10).for_each(|i| a[i] = (a[i] + 1) & 3);
                    let [x, y] = if from == p { ix.pair(&a, &mate(b)) } else { ix.pair(&mate(&a), b) };
                    let (x, y) = (x.expect("rescued"), y.expect("placed"));
                    assert_eq!((x.pos, x.mm, x.contig as usize, y.pos), (from, 10, t, 2 * p + 200 - from));
                }
            }
        }
        // a read across a border is not placed, and mates on two contigs are not a pair
        let [x, y] = ix.pair(&s[89_950..90_050], &mate(&s[90_150..90_250]));
        assert!(x.is_none() && y.is_some_and(|h| h.contig == 2));
        let [x, y] = ix.pair(&s[89_850..89_950], &mate(&s[90_150..90_250])).map(Option::unwrap);
        assert!((x.contig, y.contig) == (0, 2) && x.mapq <= 25 && y.mapq <= 25);
        // a genome shorter than a read
        assert!(Index::new(&genome(bases(60, 7))).pair(&s[..100], &s[200..300]).iter().all(|h| h.is_none()))
    }
    /// The size of a rat genome: N except around 2^31, where positions stop fitting in 31 bits, and at the end.
    #[test]
    #[ignore = "needs 4 GB of memory; run with: cargo test --release -- --ignored"]
    fn pairs_are_placed_in_a_rat_sized_genome() {
        let (n, m) = (2_650_000_000, 1_000_000);
        let mut s = vec![4u8; n];
        let parts = [0, (1 << 31) - m / 2, n - m];
        for (i, &a) in parts.iter().enumerate() {
            s[a..a + m].copy_from_slice(&bases(m, 10 + i as u64))
        }
        let rf = genome(s);
        let ix = Index::new(&rf);
        for a in parts {
            places(&ix, &rf.seq, (a + 50..a + m - 400).step_by(9973))
        }
        places(&ix, &rf.seq, (1 << 31) - 310..(1 << 31) + 10)
    }
}

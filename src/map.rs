//! Read placement on a 2-bit genome: syncmer lookup, then XOR + POPCNT. No suffix array, no dynamic programming.
//! Handles mismatches and one gap per read. Reads it cannot place are returned unplaced, never guessed.
use crate::store::Reference;
use rayon::prelude::*;
pub const K: usize = 21;
const S: usize = 11;
const W: usize = K - S + 1;
const CAP: usize = 200;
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
}
struct Q {
    f: Vec<u64>,
    r: Vec<u64>,
    l: usize,
    amb: bool,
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
        let mut q = Q { f: pack(s), r: pack(&r), l, amb: false };
        let (mut used, mut skip) = (0u32, 0u32);
        tmp.clear();
        out.clear();
        syncmers(s, |p, h, fw| {
            let e = self.get(h);
            if e.len() > CAP {
                skip += 1
            } else {
                used += !e.is_empty() as u32;
                for &x in e {
                    let same = (x & 1 == 1) == fw;
                    let g = self.en.pos(x) as i64;
                    let d = if same { g - p as i64 } else { g - (l - K - p) as i64 };
                    if d >= 0 && d as usize + l <= self.len {
                        tmp.push(((d as u64) << 1 | !same as u64, 1))
                    }
                }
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
        q.amb = skip * 2 > used || v.len() > 40; // most seeds repetitive, or more places than were checked: do not claim certainty
        let mut lim = (l / 5) as u32;
        for &(_, x) in v.iter().take(40) {
            let (p, rev) = ((x >> 1) as usize, x & 1 == 1);
            let m = self.ham(if rev { &q.r } else { &q.f }, l, p, lim);
            if m > lim {
                continue;
            }
            if let Some(contig) = self.contig(p, l) {
                out.push(Hit { pos: p, contig, rev, mm: m, cut: 0, gap: 0, mapq: 0 });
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
                        out.push(Hit { pos: p1, contig, rev, mm: cost, cut: c, gap: g as i16, mapq: 0 })
                    }
                }
            }
        }
        out.sort_unstable_by_key(|h| (h.mm, h.pos));
        out.dedup_by_key(|h| (h.pos, h.rev));
        q
    }
    /// Place a pair on one contig; a mate that fails on its own is searched for within 1 kb of the other.
    pub fn pair(&self, a: &[u8], b: &[u8]) -> [Option<Hit>; 2] {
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
            b.map(|pos| Hit { pos, contig: o.contig, rev: !o.rev, mm: max, cut: 0, gap: 0, mapq: 0 })
        };
        let ok = |p: &Hit, q: &Hit| {
            p.contig == q.contig && p.rev != q.rev && {
                let (f, r) = if p.rev { (q.pos, p.pos) } else { (p.pos, q.pos) };
                r + 50 > f && r < f + 1000
            }
        };
        let mut resc = false;
        let mut s: Vec<(u32, Hit, Hit)> = vec![];
        for p in x.iter().take(40) {
            for q in y.iter().take(40) {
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
        let mq = |best: u32, second: Option<u32>| -> u8 {
            match second {
                None => 60,
                Some(z) => ((z - best) * 10).min(60) as u8,
            }
        };
        if !s.is_empty() {
            s.sort_by_key(|x| x.0);
            let (c, mut p, mut q) = s[0];
            let far = s[1..].iter().find(|o| o.1.pos.abs_diff(p.pos) > 40 || o.2.pos.abs_diff(q.pos) > 40).map(|o| o.0);
            let mut m = mq(c, far);
            if qa.amb && qb.amb {
                m = m.min(3)
            }
            let close = |v: &[Hit]| v.len() > 1 && v[1].mm <= v[0].mm + 1;
            if resc {
                m = if (!x.is_empty() && (qa.amb || close(&x))) || (!y.is_empty() && (qb.amb || close(&y))) {
                    0
                } else {
                    m.min(20)
                };
                if c > 8 {
                    m = m.min(10)
                }
            }
            let solo = |v: &[Hit], h: &Hit| v.iter().filter(|o| o.pos.abs_diff(h.pos) > 40).map(|o| o.mm).min();
            if far.is_none() && solo(&x, &p).is_some_and(|z| z <= p.mm) && solo(&y, &q).is_some_and(|z| z <= q.mm) {
                p.mapq = m.min(15);
                q.mapq = m.min(15)
            } else {
                p.mapq = m;
                q.mapq = m
            }
            return [Some(p), Some(q)];
        }
        let one = |v: &[Hit], amb: bool| {
            v.first().map(|h| {
                let mut h = *h;
                h.mapq = if amb || h.mm > 6 {
                    0
                } else {
                    mq(h.mm, v[1..].iter().find(|o| o.pos.abs_diff(h.pos) > 40).map(|o| o.mm)).min(25)
                };
                h
            })
        };
        [one(&x, qa.amb), one(&y, qb.amb)]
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

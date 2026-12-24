//! Read placement on a 2-bit genome: syncmer lookup, then XOR + POPCNT. No suffix array, no dynamic programming.
//! Handles mismatches and one gap per read. Reads it cannot place are returned unplaced, never guessed.
use crate::store::Reference;
pub const K: usize = 21;
const S: usize = 11;
const W: usize = K - S + 1;
const CAP: usize = 200;
const TB: u32 = 22;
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
    off: Vec<u32>,
    ent: Vec<(u32, u32)>,
    pub g: Vec<u64>,
    len: usize,
    pub starts: Vec<usize>,
}
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub pos: usize,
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
        let mut v: Vec<(u64, u32)> = vec![];
        syncmers(&rf.seq, |p, h, fw| v.push((h, (p as u32) << 1 | fw as u32)));
        assert!(rf.seq.len() < 1 << 31, "prototype index covers genomes under 2.1 Gb");
        v.sort_unstable();
        let mut off = vec![0u32; (1 << TB) + 1];
        for x in &v {
            off[(x.0 >> (64 - TB)) as usize + 1] += 1
        }
        for i in 0..1 << TB {
            off[i + 1] += off[i]
        }
        Index {
            off,
            ent: v.iter().map(|x| ((x.0 >> (32 - TB)) as u32, x.1)).collect(),
            g: pack(&rf.seq),
            len: rf.seq.len(),
            starts: rf.start.clone(),
        }
    }
    pub fn bytes(&self) -> usize {
        self.off.len() * 4 + self.ent.len() * 8 + self.g.len() * 8
    }
    #[inline(always)]
    fn get(&self, h: u64) -> &[(u32, u32)] {
        let b = (h >> (64 - TB)) as usize;
        let e = &self.ent[self.off[b] as usize..self.off[b + 1] as usize];
        let k = (h >> (32 - TB)) as u32;
        let a = e.partition_point(|x| x.0 < k);
        let n = e[a..].iter().take_while(|x| x.0 == k).count();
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
    /// Best split between two diagonals: bases before `cut` on p1, the rest shifted by the gap.
    fn split(&self, q: &[u64], l: usize, p1: usize, p2: usize) -> (u32, u16) {
        let ins = p1.saturating_sub(p2);
        let mis = |p: usize, i: usize| (diff(q[i / 32] >> (2 * (i % 32)) & 3, word(&self.g, p + i) & 3) != 0) as u32;
        let mut suf = vec![0u32; l + 1];
        for i in (0..l).rev() {
            suf[i] = suf[i + 1] + mis(p2, i)
        }
        let mut pre = 0;
        let mut b = (u32::MAX, 0u16);
        for c in 1..l - ins {
            pre += mis(p1, c - 1);
            let t = pre + suf[c + ins];
            if t < b.0 {
                b = (t, c as u16)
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
                for &(_, x) in e {
                    let same = (x & 1 == 1) == fw;
                    let g = (x >> 1) as i64;
                    let d = if same { g - p as i64 } else { g - (l - K - p) as i64 };
                    if d >= 0 && d as usize + l + 40 < self.len {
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
            if m <= lim {
                out.push(Hit { pos: p, rev, mm: m, cut: 0, gap: 0, mapq: 0 });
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
                    let (m, c) = self.split(if rev { &q.r } else { &q.f }, l, p1, p2);
                    let cost = m + 3;
                    if cost <= lim {
                        lim = cost + 6;
                        out.push(Hit { pos: p1, rev, mm: cost, cut: c, gap: g as i16, mapq: 0 })
                    }
                }
            }
        }
        out.sort_unstable_by_key(|h| (h.mm, h.pos));
        out.dedup_by_key(|h| (h.pos, h.rev));
        q
    }
    /// Place a pair; a mate that fails on its own is searched for within 1 kb of the other.
    pub fn pair(&self, a: &[u8], b: &[u8]) -> [Option<Hit>; 2] {
        let (mut x, mut y, mut t) = (vec![], vec![], vec![]);
        let qa = self.cand(a, &mut x, &mut t);
        let qb = self.cand(b, &mut y, &mut t);
        let rescue = |o: &Hit, q: &Q| -> Option<Hit> {
            let (lo, hi) =
                if o.rev { (o.pos.saturating_sub(1000), o.pos + 50) } else { (o.pos.saturating_sub(50), o.pos + 1000) };
            let w = if o.rev { &q.f } else { &q.r };
            let mut b = (q.l as u32 / 5, 0);
            for p in lo..hi.min(self.len - q.l - 40) {
                if diff(w[0], word(&self.g, p)).count_ones() > 10 {
                    continue;
                }
                let m = self.ham(w, q.l, p, b.0);
                if m < b.0 {
                    b = (m, p)
                }
            }
            if b.1 > 0 {
                Some(Hit { pos: b.1, rev: !o.rev, mm: b.0, cut: 0, gap: 0, mapq: 0 })
            } else {
                None
            }
        };
        let ok = |p: &Hit, q: &Hit| {
            p.rev != q.rev && {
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

// Sequence models: how many bits does a base cost? Code length = the model's cross-entropy.
// seqmodel cm [prime.fa...] -- target.fa   | seqmodel cohort N files.fq...  | seqmodel atlas ref.fa files.fq... | seqmodel sync ref.fa
use seqzarr::rc::*;
use std::collections::HashMap;
fn fa(p: &str) -> Vec<u8> {
    std::fs::read_to_string(p)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('>'))
        .flat_map(|l| l.bytes())
        .filter_map(|b| match b | 32 {
            b'a' => Some(0),
            b'c' => Some(1),
            b'g' => Some(2),
            b't' => Some(3),
            _ => None,
        })
        .collect()
}
fn fq(p: &str) -> Vec<Vec<u8>> {
    std::fs::read_to_string(p)
        .unwrap()
        .lines()
        .skip(1)
        .step_by(4)
        .map(|l| {
            l.bytes()
                .map(|b| match b {
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    b'N' => 4,
                    _ => 0,
                })
                .collect()
        })
        .collect()
}
const ORD: [usize; 9] = [1, 2, 4, 6, 9, 11, 13, 16, 22];
const N: usize = 9;
const LB: u32 = 24;
struct Cm {
    t: Vec<Vec<Prob>>,
    h: u64,
    rh: u64,
    mx: Mixer<{ N + 1 }>,
    st: Stretch,
    hist: Vec<u8>,
    last: Vec<u32>,
    mp: usize,
    ml: u32,
    bits: f64,
}
#[inline(always)]
fn slot(o: usize, ctx: u64) -> usize {
    if 2 * o + 2 <= LB as usize {
        (ctx << 2) as usize
    } else {
        ((ctx.wrapping_mul(0x9E3779B97F4A7C15) >> (64 - LB + 2)) << 2) as usize
    }
}
impl Cm {
    fn new() -> Self {
        Cm {
            t: ORD.iter().map(|&o| vec![Prob::INIT; 1 << (2 * o + 2).min(LB as usize)]).collect(),
            h: 0,
            rh: 0,
            mx: Mixer::new(4 * 32, 3),
            st: Stretch::new(),
            hist: vec![],
            last: vec![0; 1 << 24],
            mp: 0,
            ml: 0,
            bits: 0.0,
        }
    }
    fn sym(&mut self, s: u8) {
        let mut sl = [0usize; N];
        for i in 0..N {
            sl[i] = slot(ORD[i], self.h & ((1u64 << (2 * ORD[i])) - 1))
        }
        let pred = if self.ml > 0 { self.hist[self.mp] as u32 } else { 9 };
        let mut node = 1usize;
        let mlq = if self.ml == 0 { 0 } else { (32 - self.ml.leading_zeros()).min(7) as usize };
        for k in [1, 0] {
            let b = (s >> k & 1) as u32;
            let mut x = [0i32; N + 1];
            for i in 0..N {
                x[i] = self.st.0[(self.t[i][sl[i] | node].0 >> 20) as usize] as i32
            }
            if self.ml > 0 && (pred >> k | 1 << (1 - k) as u32 >> 0) != 0 && (k == 1 || pred >> 1 == node as u32 & 1) {
                let e = pred >> k & 1;
                let m = (self.ml.min(32) * 40) as i32;
                x[N] = if e == 1 { m } else { -m }
            }
            let p = self.mx.mix(x, mlq * 4 + node);
            self.bits -= ((if b == 1 { p as f64 } else { 65536.0 - p as f64 }) / 65536.0).log2();
            self.mx.update(b);
            for i in 0..N {
                self.t[i][sl[i] | node].update(b, if ORD[i] < 12 { 1000 } else { 30 })
            }
            node = node << 1 | b as usize
        }
        // inverted repeats: teach the reverse-complement context what follows it on the other strand
        self.rh = self.rh >> 2 | (3 - s as u64) << 62;
        self.h = self.h << 2 | s as u64;
        let n = self.hist.len();
        for i in 5..N {
            let o = ORD[i];
            if n >= o {
                let ctx = self.rh >> (64 - 2 * o); // revcomp of the last o bases
                let c = 3 - self.hist[n - o];
                let q = slot(o, rev(ctx, o));
                let hb = (c >> 1) as u32;
                self.t[i][q | 1].update(hb, if o < 12 { 1000 } else { 30 });
                self.t[i][q | 2 | hb as usize].update((c & 1) as u32, if o < 12 { 1000 } else { 30 })
            }
        }
        if self.ml > 0 && self.hist[self.mp] == s {
            self.ml += 1;
            self.mp += 1
        } else {
            self.ml = 0
        }
        self.hist.push(s);
        let hh = ((self.h & 0xFFFF_FFFF_FFFF).wrapping_mul(0x9E3779B97F4A7C15) >> 40) as usize;
        if self.ml == 0 && self.hist.len() > 24 {
            self.mp = self.last[hh] as usize;
            if self.mp > 0 {
                let mut l = 0;
                while l < 32 && self.hist[self.mp - 1 - l] == self.hist[self.hist.len() - 1 - l] && self.mp > l + 1 {
                    l += 1
                }
                if l >= 20 {
                    self.ml = l as u32
                }
            }
        }
        self.last[hh] = self.hist.len() as u32;
    }
}
#[inline(always)]
fn rev(c: u64, _o: usize) -> u64 {
    c
}
// closed syncmers of canonical k-mers
fn syncmers(s: &[u8], k: usize, sm: usize, mut f: impl FnMut(usize, u64, bool)) {
    if s.len() < k {
        return;
    }
    let hs = |x: u64| {
        let mut z = x.wrapping_add(0x9E3779B97F4A7C15);
        z = (z ^ z >> 30).wrapping_mul(0xBF58476D1CE4E5B9);
        z ^ z >> 27
    };
    let mk = (1u64 << (2 * k)) - 1;
    let ms = (1u64 << (2 * sm)) - 1;
    let (mut a, mut b, mut c, mut d) = (0u64, 0u64, 0u64, 0u64);
    let w = k - sm + 1;
    let mut ring = vec![u64::MAX; s.len()];
    let mut bad = 0i64;
    for i in 0..s.len() {
        let x = if s[i] > 3 {
            bad = i as i64 + 1;
            0
        } else {
            s[i] as u64
        };
        a = (a << 2 | x) & mk;
        b = b >> 2 | (3 - x) << (2 * k - 2);
        c = (c << 2 | x) & ms;
        d = d >> 2 | (3 - x) << (2 * sm - 2);
        if i + 1 >= sm {
            ring[i + 1 - sm] = hs(c.min(d))
        }
        if i as i64 + 1 - bad >= k as i64 {
            let p = i + 1 - k;
            let r = &ring[p..p + w];
            let m = *r.iter().min().unwrap();
            if r[0] == m || r[w - 1] == m {
                f(p, a.min(b), a < b)
            }
        }
    }
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "cm" => {
            let i = a.iter().position(|x| x == "--").unwrap();
            let mut m = Cm::new();
            for p in &a[1..i] {
                for s in fa(p) {
                    m.sym(s)
                }
            }
            m.bits = 0.0;
            let t = fa(&a[i + 1]);
            let c = std::time::Instant::now();
            for &s in &t {
                m.sym(s)
            }
            println!(
                "{} after {:?}: {:.4} bits/base over {} bases, {:.2} MB/s",
                a[i + 1],
                &a[1..i],
                m.bits / t.len() as f64,
                t.len(),
                t.len() as f64 / 1e6 / c.elapsed().as_secs_f64()
            )
        }
        "cohort" => {
            let mut m = Cm::new();
            let mut tot = (0.0, 0usize);
            for (i, p) in a[1..].chunks(2).enumerate() {
                m.bits = 0.0;
                let mut n = 0;
                for f in p {
                    for r in fq(f) {
                        for &b in &r {
                            m.sym(b & 3);
                            n += 1
                        }
                    }
                }
                tot.0 += m.bits;
                tot.1 += n;
                println!(
                    "sample {} marginal {:.4} cumulative {:.4} bits/base",
                    i + 1,
                    m.bits / n as f64,
                    tot.0 / tot.1 as f64
                )
            }
        }
        "atlas" => {
            // place unaligned reads on an atlas by syncmer lookup; no aligner, input order kept
            let g = fa(&a[1]);
            let (k, s) = (21, 11);
            let mut ix: HashMap<u64, u32> = HashMap::new();
            let mut cnt = 0;
            syncmers(&g, k, s, |p, h, fw| {
                cnt += 1;
                ix.entry(h).or_insert((p as u32) << 1 | fw as u32);
            });
            let (mut nr, mut hit, mut mm, mut nb, mut bits, mut raw) = (0u64, 0u64, 0u64, 0u64, 0f64, 0f64);
            let t = std::time::Instant::now();
            let lg = (g.len() as f64 * 2.0).log2();
            for f in &a[2..] {
                for r in fq(f) {
                    nr += 1;
                    nb += r.len() as u64;
                    let l = r.len();
                    let rc: Vec<u8> = r.iter().rev().map(|&b| if b < 4 { 3 - b } else { 4 }).collect();
                    let mut best = (usize::MAX, 0usize, false);
                    let mut tried: Vec<(i64, bool)> = vec![];
                    syncmers(&r, k, s, |p, h, fw| {
                        if let Some(&e) = ix.get(&h) {
                            let (gp, gf) = ((e >> 1) as i64, e & 1 == 1);
                            let same = gf == fw;
                            let st = if same { gp - p as i64 } else { gp - (l - k - p) as i64 };
                            if st < 0 || st as usize + l > g.len() || tried.contains(&(st, same)) {
                                return;
                            }
                            tried.push((st, same));
                            let q = if same { &r } else { &rc };
                            let d = q.iter().zip(&g[st as usize..]).filter(|(x, y)| x != y).count();
                            if d < best.0 {
                                best = (d, st as usize, same)
                            }
                        }
                    });
                    // cost: position + strand, a mismatch count, then log2(L) + log2(3) bits per mismatch
                    if best.0 <= l / 6 {
                        hit += 1;
                        mm += best.0 as u64;
                        bits += lg + 1.5 + best.0 as f64 * ((l as f64).log2() + 1.585)
                    } else {
                        bits += 2.0 * l as f64 + 1.5;
                        raw += 1.0
                    }
                }
            }
            println!("atlas {}: {} syncmers, {:.2}% of {} reads placed, {:.3} mismatches per placed read, {:.4} bits/base in input order, {:.0} Mb/s one thread", a[1], cnt, 100.0 * hit as f64 / nr as f64, nr, mm as f64 / hit.max(1) as f64, bits / nb as f64, nb as f64 / 1e6 / t.elapsed().as_secs_f64());
            let _ = raw;
        }
        _ => {
            // syncmer-cut phrases as tokens
            let g = fa(&a[1]);
            for (k, s) in [(9usize, 4usize), (13, 5), (17, 6), (31, 11)] {
                let mut cut = vec![0usize];
                syncmers(&g, k, s, |p, _, _| {
                    if p > *cut.last().unwrap() {
                        cut.push(p)
                    }
                });
                cut.push(g.len());
                let mut c: HashMap<&[u8], u32> = HashMap::new();
                for w in cut.windows(2) {
                    *c.entry(&g[w[0]..w[1]]).or_default() += 1
                }
                let n = (cut.len() - 1) as f64;
                let hh: f64 = c.values().map(|&v| -(v as f64) * (v as f64 / n).log2()).sum();
                let dict: usize = c.keys().map(|k| 2 * k.len() + 4).sum();
                println!("syncmer phrases k={k} s={s}: mean {:.1} bp, vocabulary {}, token entropy {:.3} bits/base, plus dictionary {:.3} = {:.3}", g.len() as f64 / n, c.len(), hh / g.len() as f64, dict as f64 / g.len() as f64, (hh + dict as f64) / g.len() as f64)
            }
        }
    }
}

//! Fast entropy coding: interleaved rANS, 12-bit probabilities, 16-bit renormalisation.
//! Decoding is a table lookup, a multiply and an add per symbol, on N independent streams.
use crate::codec::*;
const N: usize = 16;
const LOW: u32 = 1 << 15;
const M: u32 = 4096;

/// Scale counts to sum exactly 4096, keeping every seen symbol at 1 or more.
fn norm(c: &[u32]) -> [u16; 256] {
    let t: u64 = c.iter().map(|&x| x as u64).sum();
    let mut f = [0u16; 256];
    if t == 0 {
        f[0] = M as u16;
        return f;
    }
    let mut s = 0i32;
    for i in 0..256 {
        if c[i] > 0 {
            f[i] = ((c[i] as u64 * M as u64 / t) as u16).max(1);
            s += f[i] as i32
        }
    }
    while s != M as i32 {
        let k = (0..256).max_by_key(|&i| f[i]).unwrap();
        let d = if s < M as i32 { M as i32 - s } else { -((s - M as i32).min(f[k] as i32 / 2)) };
        f[k] = (f[k] as i32 + d) as u16;
        s += d
    }
    f
}
fn cum(f: &[u16; 256]) -> [u16; 256] {
    let mut c = [0u16; 256];
    for i in 1..256 {
        c[i] = c[i - 1] + f[i - 1]
    }
    c
}
fn table(f: &[u16; 256], t: &mut [u32]) {
    let mut p = 0;
    for s in 0..256 {
        for b in 0..f[s] as u32 {
            t[p] = s as u32 | (f[s] as u32 - 1) << 8 | b << 20;
            p += 1
        }
    }
}
#[inline(always)]
fn put(x: &mut u32, f: u16, c: u16, w: &mut Vec<u16>) {
    let f = f as u32;
    if *x >= f << 19 {
        w.push(*x as u16);
        *x >>= 16
    }
    *x = ((*x / f) << 12) + *x % f + c as u32
}
fn finish(st: &[u32; N], mut w: Vec<u16>, tail: &[u8]) -> Vec<u8> {
    w.reverse();
    let mut o = Vec::with_capacity(w.len() * 2 + 80);
    for s in st {
        o.extend(s.to_le_bytes())
    }
    o.push(tail.len() as u8);
    o.extend(tail);
    for x in w {
        o.extend(x.to_le_bytes())
    }
    o
}
struct Rd<'a> {
    st: [u32; N],
    w: &'a [u8],
    p: usize,
    tail: &'a [u8],
}
fn start(b: &[u8]) -> Rd<'_> {
    let st = std::array::from_fn(|j| u32::from_le_bytes(b[4 * j..4 * j + 4].try_into().unwrap()));
    let t = b[4 * N] as usize;
    let o = 4 * N + 1;
    Rd { st, tail: &b[o..o + t], w: &b[o + t..], p: 0 }
}
macro_rules! step {
    ($x:expr, $e:expr, $r:expr, $p:expr) => {{
        let mut x = (($e >> 8 & 4095) + 1) * ($x >> 12) + ($e >> 20);
        if x < LOW {
            x = x << 16
                | match $r.get($p..$p + 2) {
                    Some(v) => u16::from_le_bytes([v[0], v[1]]) as u32,
                    None => 0,
                };
            $p += 2
        }
        $x = x;
    }};
}

fn enc0(d: &[u8], f: &[u16; 256]) -> Vec<u8> {
    let c = cum(f);
    let n = d.len() / N * N;
    let mut st = [LOW; N];
    let mut w = vec![];
    for i in (0..n).rev() {
        let s = d[i] as usize;
        put(&mut st[i % N], f[s], c[s], &mut w)
    }
    finish(&st, w, &d[n..])
}
fn dec0(b: &[u8], f: &[u16; 256], out: &mut [u8]) {
    let mut t = vec![0u32; M as usize];
    table(f, &mut t);
    let t: &[u32; 4096] = t[..].try_into().unwrap();
    let r = start(b);
    let (mut st, mut p) = (r.st, r.p);
    let n = out.len() / N * N;
    for o in out[..n].chunks_exact_mut(N) {
        for j in 0..N {
            let e = t[(st[j] & 4095) as usize];
            o[j] = e as u8;
            step!(st[j], e, r.w, p)
        }
    }
    let k = out.len();
    out[n..k].copy_from_slice(r.tail);
}

/// Learned tables shared by the whole store. There are SETS of them (roughly: clean reads to noisy reads); the encoder
/// tries all and keeps the best per read, so the extra work is paid once and decoding stays one lookup per packed byte.
/// Every read starts from a fixed state, like a primed prompt. Pairs never seen in training are patched, not modelled.
pub const SETS: usize = 4;
pub struct Fast {
    pub f: Vec<[u16; 256]>,
    c: Vec<[u16; 256]>,
    t: Vec<u32>,
    top: Vec<u8>,
    bit: Vec<f32>,
    pub alpha: Vec<u8>,
}
const MISS: f32 = 26.0;
impl Fast {
    fn new(f: Vec<[u16; 256]>, alpha: Vec<u8>) -> Self {
        let mut t = vec![0u32; f.len() * 4096];
        for (k, x) in f.iter().enumerate() {
            table(x, &mut t[k * 4096..(k + 1) * 4096])
        }
        let top = f.iter().map(|x| (0..256).max_by_key(|&i| x[i]).unwrap() as u8).collect();
        let bit = f.iter().flatten().map(|&x| if x == 0 { MISS } else { 12.0 - (x as f32).log2() }).collect();
        Fast { c: f.iter().map(cum).collect(), f, t, top, bit, alpha }
    }
    fn sets(&self) -> usize {
        self.f.len() / 256
    }
    fn bits(n: usize) -> usize {
        match n {
            0..=4 => 2,
            5..=16 => 4,
            _ => 8,
        }
    }
    fn cost(&self, k: usize, r: &[u8]) -> f32 {
        let t = &self.bit[k << 16..(k + 1) << 16];
        let mut q = 0usize;
        let mut s = 0.0;
        for &x in r {
            s += t[q << 8 | x as usize];
            q = x as usize
        }
        s
    }
    pub fn train(v: &[u8], l: usize) -> Self {
        let mut n = [0usize; 256];
        for &x in v {
            n[x as usize] += 1
        }
        let mut a: Vec<u8> = (0..255u8).filter(|&i| n[i as usize] > 0).collect();
        a.sort_by_key(|&i| (std::cmp::Reverse(n[i as usize]), i));
        let (p, _, w) = Self::squeeze(&a, v, l).unwrap();
        let rows = v.len() / l;
        if w == 0 || rows == 0 {
            return Fast::new(vec![norm(&[0; 256]); 256], a);
        }
        let count = |z: &[u8]| -> Vec<[u16; 256]> {
            let mut c = vec![[0u32; 256]; SETS * 256];
            let mut all = vec![[0u32; 256]; 256];
            for (r, &k) in p.chunks(w).zip(z) {
                let mut q = 0;
                for &x in r {
                    c[(k as usize) << 8 | q][x as usize] += 1;
                    all[q][x as usize] += 1;
                    q = x as usize
                }
            }
            for (i, c) in c.iter_mut().enumerate() {
                let g = &all[i & 255];
                let t: u32 = g.iter().sum();
                for x in 0..256 {
                    c[x] = c[x] * 64 + if g[x] > 1 { (g[x] as u64 * 256 / t as u64) as u32 + 1 } else { 0 }
                }
            }
            c.iter().map(|x| norm(x)).collect()
        };
        // start from reads ranked by how many common values they hold, then refine: assign, re-estimate, repeat
        let mut o: Vec<usize> = (0..rows).collect();
        o.sort_by_key(|&r| (v[r * l..(r + 1) * l].iter().filter(|&&x| x != a[0] && x != PAD).count(), r));
        let mut z = vec![0u8; rows];
        for (i, &r) in o.iter().enumerate() {
            z[r] = (i * SETS / rows) as u8
        }
        let mut m = Fast::new(count(&z), a.clone());
        for _ in 0..6 {
            for (r, y) in p.chunks(w).zip(z.iter_mut()) {
                *y = m.pick(r)
            }
            m = Fast::new(count(&z), a.clone())
        }
        m
    }
    fn pick(&self, r: &[u8]) -> u8 {
        (0..self.sets()).map(|k| (self.cost(k, r), k as u8)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap().1
    }
    pub fn to_bytes(&self) -> Vec<u8> {
        self.f.iter().flatten().flat_map(|x| x.to_le_bytes()).collect()
    }
    pub fn from_bytes(b: &[u8], alpha: Vec<u8>) -> Self {
        Fast::new(
            b.chunks(512).map(|r| std::array::from_fn(|i| u16::from_le_bytes([r[2 * i], r[2 * i + 1]]))).collect(),
            alpha,
        )
    }
    /// Pack 4, 2 or 1 qualities per byte, each read on its own row of `w` bytes. Past the end counts as the commonest value.
    fn squeeze(alpha: &[u8], v: &[u8], l: usize) -> Option<(Vec<u8>, Vec<u16>, usize)> {
        let mut m = [255u8; 256];
        for (i, &a) in alpha.iter().enumerate() {
            m[a as usize] = i as u8
        }
        let b = Self::bits(alpha.len());
        let per = 8 / b;
        let len: Vec<u16> =
            v.chunks(l).map(|r| r.iter().rposition(|&x| x != PAD).map_or(0, |p| p as u16 + 1)).collect();
        let w = (*len.iter().max().unwrap_or(&0) as usize).div_ceil(per);
        let mut o = vec![0u8; w * len.len()];
        for ((r, &e), d) in v.chunks(l).zip(&len).zip(o.chunks_mut(w.max(1))) {
            for (i, &x) in r[..e as usize].iter().enumerate() {
                let s = m[x as usize];
                if s == 255 {
                    return None;
                }
                d[i / per] |= ((s as u32) << (i % per * b)) as u8
            }
        }
        Some((o, len, w))
    }
    /// Byte 0: 0 = zstd fallback, 1 = coded, constant row length, 2 = coded, row lengths follow.
    pub fn encode(&self, v: &[u8], l: usize) -> Vec<u8> {
        let Some((mut d, len, w)) = Self::squeeze(&self.alpha, v, l) else {
            let mut o = vec![0];
            o.extend(zstd::bulk::compress(v, 3).unwrap());
            return o;
        };
        let mut o = vec![if len.iter().all(|&x| x == len[0]) { 1u8 } else { 2 }];
        if o[0] == 1 {
            o.extend(len[0].to_le_bytes())
        } else {
            let e = pack_encode(&len.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>(), 2);
            o.extend((e.len() as u32).to_le_bytes());
            o.extend(e)
        }
        if w == 0 {
            return o;
        }
        let rows = len.len();
        let sel: Vec<u8> = d.chunks(w).map(|r| self.pick(r)).collect();
        let mut patch: Vec<(u32, u8)> = vec![];
        for (r, x) in d.chunks_mut(w).enumerate() {
            let mut q = (sel[r] as usize) << 8;
            for (i, y) in x.iter_mut().enumerate() {
                if self.f[q][*y as usize] == 0 {
                    patch.push(((r * w + i) as u32, *y));
                    *y = self.top[q]
                }
                q = (sel[r] as usize) << 8 | *y as usize
            }
        }
        let mut st = [LOW; N];
        let mut out = vec![];
        let g = rows.div_ceil(N);
        for g in (0..g).rev() {
            for i in (0..w).rev() {
                for j in (0..N).rev() {
                    let r = g * N + j;
                    if r >= rows {
                        continue;
                    }
                    let at = r * w + i;
                    let q = (sel[r] as usize) << 8 | if i == 0 { 0 } else { d[at - 1] as usize };
                    let s = d[at] as usize;
                    put(&mut st[j], self.f[q][s], self.c[q][s], &mut out)
                }
            }
        }
        let mut last = 0;
        let ps: Vec<u8> = patch
            .iter()
            .flat_map(|&(i, s)| {
                let mut g = i - last;
                last = i;
                let mut x = vec![];
                while g > 127 {
                    x.push(g as u8 | 128);
                    g >>= 7
                }
                x.push(g as u8);
                x.push(s);
                x
            })
            .collect();
        let ps = zstd::bulk::compress(&ps, 9).unwrap();
        let sz = pack_fast(&sel, 1);
        for n in [w, sz.len(), patch.len(), ps.len()] {
            o.extend((n as u32).to_le_bytes())
        }
        o.extend(sz);
        o.extend(ps);
        o.extend(finish(&st, out, &[]));
        o
    }
    pub fn decode(&self, b: &[u8], l: usize, rows: usize) -> Vec<u8> {
        if b[0] == 0 {
            return zstd::bulk::decompress(&b[1..], l * rows).unwrap();
        }
        let g = |i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as usize;
        let mut i;
        let len: Vec<u16> = if b[0] == 1 {
            i = 3;
            vec![u16::from_le_bytes([b[1], b[2]]); rows]
        } else {
            let n = g(1);
            i = 5 + n;
            pack_decode(&b[5..5 + n], 2, rows * 2).chunks(2).map(|x| u16::from_le_bytes([x[0], x[1]])).collect()
        };
        if i >= b.len() {
            return vec![PAD; l * rows];
        }
        let (w, sl, np, pl) = (g(i), g(i + 4), g(i + 8), g(i + 12));
        i += 16;
        let sel = unpack_fast(&b[i..i + sl], 1, rows);
        i += sl;
        let ps = zstd::bulk::decompress(&b[i..i + pl], np * 6 + 16).unwrap();
        i += pl;
        let mut d = vec![0u8; w * rows];
        let r = start(&b[i..]);
        let (mut st, mut p) = (r.st, r.p);
        for (sel, d) in sel.chunks(N).zip(d.chunks_mut(N * w)) {
            if sel.len() == N {
                // 16 reads side by side
                let t: [&[u32; 1 << 20]; N] = std::array::from_fn(|j| {
                    self.t[(sel[j] as usize) << 20..(sel[j] as usize + 1) << 20].try_into().unwrap()
                });
                let mut q = [0usize; N];
                let mut it = d.chunks_exact_mut(w);
                let rw: [&mut [u8]; N] = std::array::from_fn(|_| it.next().unwrap());
                for k in 0..w {
                    for j in 0..N {
                        let e = t[j][q[j] << 12 | (st[j] & 4095) as usize];
                        rw[j][k] = e as u8;
                        q[j] = (e & 255) as usize;
                        step!(st[j], e, r.w, p)
                    }
                }
            } else {
                for k in 0..w {
                    for j in 0..sel.len() {
                        let q = if k == 0 { 0 } else { d[j * w + k - 1] as usize };
                        let e = self.t[(sel[j] as usize) << 20 | q << 12 | (st[j] & 4095) as usize];
                        d[j * w + k] = e as u8;
                        step!(st[j], e, r.w, p)
                    }
                }
            }
        }
        let (mut at, mut k) = (0usize, 0);
        for _ in 0..np {
            let (mut v, mut sh) = (0usize, 0);
            loop {
                let x = ps[k];
                k += 1;
                v |= ((x & 127) as usize) << sh;
                sh += 7;
                if x < 128 {
                    break;
                }
            }
            at += v;
            d[at] = ps[k];
            k += 1
        }
        let bt = Self::bits(self.alpha.len());
        let per = 8 / bt;
        let mask = ((1u32 << bt) - 1) as usize;
        let lut: Vec<[u8; 4]> = (0..256usize)
            .map(|x| {
                std::array::from_fn(|j| {
                    if j < per {
                        self.alpha.get(x >> (bt * j) & mask).copied().unwrap_or(0)
                    } else {
                        0
                    }
                })
            })
            .collect();
        let mut o = vec![PAD; l * rows];
        for ((o, d), &n) in o.chunks_mut(l).zip(d.chunks(w)).zip(&len) {
            let o = &mut o[..n as usize];
            match per {
                4 => {
                    let mut c = o.chunks_exact_mut(4);
                    for (o, &x) in (&mut c).zip(d) {
                        o.copy_from_slice(&lut[x as usize])
                    }
                    let k = n as usize / 4;
                    for (j, o) in c.into_remainder().iter_mut().enumerate() {
                        *o = lut[d[k] as usize][j]
                    }
                }
                2 => {
                    let mut c = o.chunks_exact_mut(2);
                    for (o, &x) in (&mut c).zip(d) {
                        o.copy_from_slice(&lut[x as usize][..2])
                    }
                    let k = n as usize / 2;
                    if let [o] = c.into_remainder() {
                        *o = lut[d[k] as usize][0]
                    }
                }
                _ => {
                    for (j, o) in o.iter_mut().enumerate() {
                        *o = lut[d[j / per] as usize][j % per]
                    }
                }
            }
        }
        o
    }
}

/// Integer as a small class (coded) plus low bits that carry no pattern (copied). Good for gaps between sorted positions.
#[inline(always)]
fn class(v: u64) -> (u8, u32) {
    if v < 16 {
        (v as u8, 0)
    } else {
        let e = 63 - v.leading_zeros();
        (16 + ((e - 4) * 8) as u8 + (v >> (e - 3) & 7) as u8, e - 3)
    }
}
fn table_out(c: &[u32; 256], pl: &[u8], o: &mut Vec<u8>) {
    let f = norm(c);
    let e = enc0(pl, &f);
    let fb: Vec<u8> = f.iter().flat_map(|x| x.to_le_bytes()).collect();
    let fz = zstd::bulk::compress(&fb, 3).unwrap();
    if fz.len() + e.len() + 7 >= pl.len() {
        o.push(2);
        o.extend(pl)
    } else {
        o.push(0);
        o.extend((fz.len() as u16).to_le_bytes());
        o.extend((e.len() as u32).to_le_bytes());
        o.extend(fz);
        o.extend(e)
    }
}
fn table_in(b: &[u8], i: &mut usize, pl: &mut [u8]) {
    match b[*i] {
        1 => {
            pl.fill(b[*i + 1]);
            *i += 2
        }
        2 => {
            let n = pl.len();
            pl.copy_from_slice(&b[*i + 1..*i + 1 + n]);
            *i += 1 + n
        }
        _ => {
            let a = u16::from_le_bytes([b[*i + 1], b[*i + 2]]) as usize;
            let e = u32::from_le_bytes(b[*i + 3..*i + 7].try_into().unwrap()) as usize;
            *i += 7;
            let fb = zstd::bulk::decompress(&b[*i..*i + a], 512).unwrap();
            let f = std::array::from_fn(|k| u16::from_le_bytes([fb[2 * k], fb[2 * k + 1]]));
            dec0(&b[*i + a..*i + a + e], &f, pl);
            *i += a + e
        }
    }
}
#[inline(always)]
fn el(d: &[u8], i: usize, w: usize) -> u64 {
    let mut b = [0u8; 8];
    b[..w].copy_from_slice(&d[i * w..i * w + w]);
    u64::from_le_bytes(b)
}
/// Fast integers. Byte 0: 0 constant, 1 byte planes, 2 byte planes of differences, 3 classes, 4 classes of differences, 5 zstd.
pub fn pack_fast(d: &[u8], w: usize) -> Vec<u8> {
    let n = d.len() / w;
    if n > 0 && d.chunks_exact(w).all(|x| x == &d[..w]) {
        let mut o = vec![0];
        o.extend(&d[..w]);
        return o;
    }
    let h = |c: &[u32; 256], n: usize| -> f64 {
        c.iter().filter(|&&x| x > 0).map(|&x| 14.0 - (x as f64) * (x as f64 / n as f64).log2()).sum()
    };
    let planes = |t: &[u8]| -> f64 {
        (0..w)
            .map(|p| {
                let mut c = [0u32; 256];
                for x in t.iter().skip(p).step_by(w) {
                    c[*x as usize] += 1
                }
                h(&c, n)
            })
            .sum()
    };
    let classes = |t: &[u8]| -> f64 {
        if w == 1 || (w == 8 && (0..n).any(|i| el(t, i, 8) >> 32 != 0)) {
            return f64::MAX;
        }
        let mut c = [0u32; 256];
        let mut raw = 0u64;
        for i in 0..n {
            let (s, r) = class(el(t, i, w));
            c[s as usize] += 1;
            raw += r as u64
        }
        h(&c, n) + raw as f64
    };
    let mut dl = d.to_vec();
    delta(&mut dl, w, true);
    let cost = [planes(d), planes(&dl), classes(d), classes(&dl)];
    let k = (0..4).min_by(|&a, &b| cost[a].total_cmp(&cost[b])).unwrap();
    let t: &[u8] = if k & 1 == 1 { &dl } else { d };
    let mut o = vec![k as u8 + 1];
    if k < 2 {
        for p in 0..w {
            let pl: Vec<u8> = t.iter().skip(p).step_by(w).copied().collect();
            let mut c = [0u32; 256];
            for &x in &pl {
                c[x as usize] += 1
            }
            if c.iter().filter(|&&x| x > 0).count() == 1 && n >= N {
                o.push(1);
                o.push(pl[0])
            } else {
                table_out(&c, &pl, &mut o)
            }
        }
    } else {
        let mut c = [0u32; 256];
        let mut sy = vec![0u8; n];
        let mut bits: Vec<u8> = vec![];
        let (mut acc, mut nb) = (0u64, 0u32);
        for i in 0..n {
            let v = el(t, i, w);
            let (s, r) = class(v);
            sy[i] = s;
            c[s as usize] += 1;
            acc |= (v & ((1u64 << r) - 1)) << nb;
            nb += r;
            while nb >= 8 {
                bits.push(acc as u8);
                acc >>= 8;
                nb -= 8
            }
        }
        bits.push(acc as u8);
        table_out(&c, &sy, &mut o);
        o.extend(bits);
        o.extend([0u8; 8])
    }
    if w == 1 || o.len() * 8 > d.len() {
        let mut z = vec![5u8];
        z.extend(zstd::bulk::compress(d, 3).unwrap());
        if z.len() < o.len() {
            o = z
        }
    }
    o
}
pub fn unpack_fast(b: &[u8], w: usize, nbytes: usize) -> Vec<u8> {
    match b[0] {
        0 => return b[1..1 + w].iter().copied().cycle().take(nbytes).collect(),
        5 => return zstd::bulk::decompress(&b[1..], nbytes).unwrap(),
        _ => {}
    }
    let n = nbytes / w;
    let mut d = vec![0u8; nbytes];
    let mut i = 1;
    let mut pl = vec![0u8; n];
    if b[0] < 3 {
        for p in 0..w {
            table_in(b, &mut i, &mut pl);
            for (x, &y) in d.iter_mut().skip(p).step_by(w).zip(&pl) {
                *x = y
            }
        }
        if b[0] == 2 {
            delta(&mut d, w, false)
        }
        return d;
    }
    table_in(b, &mut i, &mut pl);
    let z = &b[i..];
    let mut at = 0usize;
    let mut prev = 0u64;
    let diff = b[0] == 4;
    let mask = if w == 8 { u64::MAX } else { (1u64 << (8 * w)) - 1 };
    for (o, &s) in d.chunks_exact_mut(w).zip(&pl) {
        let v = if s < 16 {
            s as u64
        } else {
            let r = (s as u32 - 16) / 8 + 1;
            let m = (s as u64 - 16) & 7;
            let q = u64::from_le_bytes(z[at / 8..at / 8 + 8].try_into().unwrap()) >> (at % 8) & ((1u64 << r) - 1);
            at += r as usize;
            (8 | m) << r | q
        };
        let v = if diff {
            prev = prev.wrapping_add(v) & mask;
            prev
        } else {
            v
        };
        o.copy_from_slice(&v.to_le_bytes()[..w])
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rng(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }
    #[test]
    fn ints() {
        let mut s = 3;
        for w in [1usize, 2, 4, 8] {
            for n in [1usize, 7, 16, 4096, 5001] {
                for m in [1u64, 3, 400, u64::MAX] {
                    let mut a = 0u64;
                    let d: Vec<u8> = (0..n)
                        .flat_map(|_| {
                            a = a.wrapping_add(rng(&mut s) % m);
                            a.to_le_bytes()[..w].to_vec()
                        })
                        .collect();
                    assert_eq!(unpack_fast(&pack_fast(&d, w), w, d.len()), d)
                }
            }
        }
    }
    #[test]
    fn quals() {
        let mut s = 11;
        for k in [1u64, 4, 5, 16, 40] {
            for vary in [false, true] {
                let l = 37;
                let mut v = vec![PAD; 900 * l];
                for r in 0..900 {
                    let n = if vary { rng(&mut s) as usize % (l + 1) } else { l };
                    for j in 0..n {
                        v[r * l + j] = (rng(&mut s) % k * (rng(&mut s) % 2)) as u8
                    }
                }
                let f = Fast::train(&v[..90 * l], l);
                let f = Fast::from_bytes(&f.to_bytes(), f.alpha.clone());
                assert_eq!(f.decode(&f.encode(&v, l), l, 900), v)
            }
        }
    }
}

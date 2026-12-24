//! SeqZarr chunk codecs. Each takes the plain logical values of one Zarr chunk
//! and returns bytes; every transform (delta, planes, contexts) lives in here.
use crate::rc::*;

// ---------- seqzarr.pack : integers and enums ----------
fn planes<C: Coder>(c: &mut C, d: &mut [u8], n: usize, w: usize, ctxmode: u8) {
    // little-endian elements, most significant plane first
    for pl in (0..w).rev() {
        let mut m = vec![Prob::INIT; 256 * 256];
        let mut prev = 0usize;
        for i in 0..n {
            let at = i * w + pl;
            let ctx = if pl == w - 1 || ctxmode == 1 { prev } else { d[at + 1] as usize };
            let v = d[at] as u32;
            let mut node = 1usize;
            for k in (0..8).rev() {
                let p = &mut m[ctx << 8 | node];
                let b = c.code(v >> k & 1, p.p16());
                p.update(b, 250);
                node = node << 1 | b as usize;
            }
            d[at] = node as u8;
            prev = node & 255;
        }
    }
}
pub fn delta(d: &mut [u8], w: usize, fwd: bool) {
    macro_rules! go {
        ($t:ty) => {{
            let mut prev: $t = 0;
            for x in d.chunks_exact_mut(w) {
                let v = <$t>::from_le_bytes(x.try_into().unwrap());
                let o = if fwd { v.wrapping_sub(prev) } else { v.wrapping_add(prev) };
                prev = if fwd { v } else { o };
                x.copy_from_slice(&o.to_le_bytes());
            }
        }};
    }
    match w {
        1 => go!(u8),
        2 => go!(u16),
        4 => go!(u32),
        _ => go!(u64),
    }
}
fn get(d: &[u8], i: usize, w: usize) -> u64 {
    let mut b = [0u8; 8];
    b[..w].copy_from_slice(&d[i * w..i * w + w]);
    u64::from_le_bytes(b)
}
/// Bit-packed integers with a model only on the bits that carry structure; the rest are copied raw.
/// gaps = false: value - min in a fixed bit width, top 8 bits modelled (coordinates).
/// gaps = true: differences, bit length and next 3 bits modelled (sorted positions).
fn bits<C: Coder>(c: &mut C, d: &mut [u8], n: usize, w: usize, gaps: bool, min: u64, width: u32) {
    let mask = if w == 8 { u64::MAX } else { (1u64 << (8 * w)) - 1 };
    let mut t = vec![Prob::INIT; 1 << 16];
    let mut prev = 0u64;
    let mut pl = 0usize;
    for i in 0..n {
        let v = if gaps { get(d, i, w).wrapping_sub(prev) & mask } else { get(d, i, w).wrapping_sub(min) };
        let (nb, mut o, model) = if gaps {
            let l = 64 - v.leading_zeros();
            let mut node = 1usize;
            for k in (0..7).rev() {
                let p = &mut t[pl << 7 | node];
                let b = c.code(l >> k & 1, p.p16());
                p.update(b, 250);
                node = node << 1 | b as usize
            }
            let l = (node & 127) as u32;
            pl = l as usize;
            if l == 0 {
                (0, 0, 0)
            } else {
                (l - 1, 1u64, 3)
            }
        } else {
            (width, 0u64, 8)
        };
        let mut node = 1usize;
        let base = if gaps { 1 << 15 | pl << 4 } else { 1 << 15 };
        for (j, k) in (0..nb).rev().enumerate() {
            let x = (v >> k & 1) as u32;
            let b = if j < model {
                let p = &mut t[base | node];
                let b = c.code(x, p.p16());
                p.update(b, 1000);
                node = node << 1 | b as usize;
                b
            } else {
                c.code(x, 1 << 15)
            };
            o = o << 1 | b as u64;
        }
        let y = if gaps {
            prev = prev.wrapping_add(o) & mask;
            prev
        } else {
            o.wrapping_add(min)
        };
        d[i * w..i * w + w].copy_from_slice(&y.to_le_bytes()[..w]);
    }
}
fn range(d: &[u8], w: usize) -> (u64, u32) {
    let n = d.len() / w;
    let (mut a, mut b) = (u64::MAX, 0);
    for i in 0..n {
        let v = get(d, i, w);
        a = a.min(v);
        b = b.max(v)
    }
    (a, 64 - (b - a).leading_zeros())
}
/// Header: mode byte. 0 constant, 1..=4 byte planes (bit0 of mode-1 = delta, bit1 = context), 5 zstd, 6 fixed-width bits, 7 gap bits.
pub fn pack_encode(d: &[u8], w: usize) -> Vec<u8> {
    let n = d.len() / w;
    if n > 0 && d.chunks_exact(w).all(|x| x == &d[..w]) {
        let mut o = vec![0u8];
        o.extend_from_slice(&d[..w]);
        return o;
    }
    let mut best = vec![5u8];
    best.extend(zstd::bulk::compress(d, 12).unwrap());
    let try_len = n.min(20000) * w;
    let mut pick = (usize::MAX, 0u8); // choose the transform on a sample, then code once
    for m in 0..4u8 {
        let mut t = d[..try_len].to_vec();
        if m & 1 == 1 {
            delta(&mut t, w, true)
        }
        let mut e = Encoder::new();
        planes(&mut e, &mut t, try_len / w, w, m >> 1);
        let l = e.finish().len();
        if l < pick.0 {
            pick = (l, m)
        }
        if w == 1 && m == 1 {
            break;
        }
    }
    if w > 1 && n > 0 {
        for m in [5u8, 6] {
            let mut t = d[..try_len].to_vec();
            let (mn, wd) = range(&t, w);
            let mut e = Encoder::new();
            bits(&mut e, &mut t, try_len / w, w, m == 6, mn, wd);
            let l = e.finish().len() + 9;
            if l < pick.0 {
                pick = (l, m)
            }
        }
    }
    if pick.1 >= 5 {
        let (mn, wd) = range(d, w);
        let mut o = vec![pick.1 + 1];
        o.extend(mn.to_le_bytes());
        o.push(wd as u8);
        let mut t = d.to_vec();
        let mut e = Encoder::new();
        bits(&mut e, &mut t, n, w, pick.1 == 6, mn, wd);
        o.extend(e.finish());
        return if o.len() < best.len() { o } else { best };
    }
    let mut t = d.to_vec();
    if pick.1 & 1 == 1 {
        delta(&mut t, w, true)
    }
    let mut e = Encoder::new();
    planes(&mut e, &mut t, n, w, pick.1 >> 1);
    let o = e.finish();
    if o.len() + 1 < best.len() {
        best = vec![pick.1 + 1];
        best.extend(o)
    }
    best
}
pub fn pack_decode(b: &[u8], w: usize, nbytes: usize) -> Vec<u8> {
    match b[0] {
        0 => b[1..1 + w].iter().copied().cycle().take(nbytes).collect(),
        5 => zstd::bulk::decompress(&b[1..], nbytes).unwrap(),
        m @ (6 | 7) => {
            let mn = u64::from_le_bytes(b[1..9].try_into().unwrap());
            let mut d = vec![0u8; nbytes];
            bits(&mut Decoder::new(&b[10..]), &mut d, nbytes / w, w, m == 7, mn, b[9] as u32);
            d
        }
        m => {
            let m = m - 1;
            let mut d = vec![0u8; nbytes];
            let mut c = Decoder::new(&b[1..]);
            planes(&mut c, &mut d, nbytes / w, w, m >> 1);
            if m & 1 == 1 {
                delta(&mut d, w, false)
            }
            d
        }
    }
}

// ---------- seqzarr.qual : [read, cycle] quality matrix ----------
pub const PAD: u8 = 255;
const NC: usize = 5;
const TB: u32 = 17;
#[derive(Clone)]
pub struct QualPrior {
    pub t: Vec<Prob>,
    pub w: Vec<[i32; NC]>,
}
struct QualModel {
    t: Vec<Prob>,
    mx: Mixer<NC>,
    st: Stretch,
}
#[inline(always)]
fn h(i: usize, c: u32, node: u32) -> usize {
    ((i as u32) << TB
        | ((c.wrapping_mul(0x9E37_79B1) ^ node.wrapping_mul(0x85EB_CA6B)).wrapping_mul(0x2545_F491) >> (32 - TB)))
        as usize
}
impl QualModel {
    fn new(p: Option<&QualPrior>) -> Self {
        let mut mx = Mixer::new(64 * 16, 10);
        let t = match p {
            Some(p) => {
                mx.set_weights(p.w.clone());
                p.t.clone()
            }
            None => vec![Prob::INIT; NC << TB],
        };
        Self { t, mx, st: Stretch::new() }
    }
    fn prior(mut self) -> QualPrior {
        for p in &mut self.t {
            let n = (p.0 & 1023).min(60);
            p.0 = p.0 & !1023 | n
        }
        QualPrior { t: self.t, w: self.mx.weights().clone() }
    }
    #[inline(always)]
    fn bit<C: Coder>(&mut self, c: &mut C, b: u32, ctx: &[u32; NC], node: u32, sel: usize) -> u32 {
        let mut ix = [0usize; NC];
        let mut x = [0i32; NC];
        for i in 0..NC {
            ix[i] = h(i, ctx[i], node);
            x[i] = self.st.0[(self.t[ix[i]].0 >> 20) as usize] as i32;
        }
        let p = self.mx.mix(x, sel);
        let b = c.code(b, p);
        self.mx.update(b);
        for i in 0..NC {
            self.t[ix[i]].update(b, 400)
        }
        b
    }
    /// v holds symbols already mapped to ranks 0..k; row lengths in len.
    fn run<C: Coder>(&mut self, c: &mut C, v: &mut [u8], l: usize, len: &[u16], k: usize) {
        for (r, &n) in len.iter().enumerate() {
            let (mut q1, mut q2, mut q3, mut hist) = (0u32, 0u32, 0u32, 0u32);
            let (mut bad, mut run, mut last) = (0u32, 0u32, 0u32);
            for j in 0..n as usize {
                let at = r * l + j;
                let s = v[at] as u32;
                let rq = if run < 8 { run } else { 5 + (32 - run.leading_zeros()) };
                let ctx = [
                    q1 | q2 << 6 | q3 << 12,
                    q1 | (j as u32) << 6 | 1 << 20,
                    q1 | q2 << 6 | bad.min(24) << 12 | 1 << 21,
                    if k <= 8 {
                        hist & 0xff_ffff | 1 << 24
                    } else {
                        q1 | q2.max(q3) << 6 | (bad.min(60) / 4) << 12 | 3 << 22
                    },
                    rq | last << 5 | bad.min(15) << 11 | (j as u32 / 8) << 16 | 1 << 30,
                ];
                let y = if k <= 8 {
                    // unary over rank order: ~1 decision for binned qualities
                    let mut y = 0;
                    while y < k as u32 - 1 {
                        let b = self.bit(c, (s != y) as u32, &ctx, y + 1, (q1.min(7) as usize) << 3 | y as usize);
                        if b == 0 {
                            break;
                        }
                        y += 1
                    }
                    y
                } else {
                    let mut node = 1u32;
                    for b in (0..6).rev() {
                        let z = self.bit(c, s >> b & 1, &ctx, node, node as usize);
                        node = node << 1 | z
                    }
                    node & 63
                };
                v[at] = y as u8;
                q3 = q2;
                q2 = q1;
                q1 = y;
                hist = hist << 3 | y & 7;
                if y == 0 {
                    run += 1
                } else {
                    bad += if k <= 8 { 1 } else { (y > 6) as u32 };
                    run = 0;
                    last = y
                }
            }
        }
    }
}
fn ranks(v: &[u8]) -> Vec<u8> {
    let mut c = [0usize; 256];
    for &x in v {
        c[x as usize] += 1
    }
    c[PAD as usize] = 0;
    let mut s: Vec<u8> = (0..255u8).filter(|&i| c[i as usize] > 0).collect();
    s.sort_by_key(|&i| (std::cmp::Reverse(c[i as usize]), i));
    s
}
fn row_lens(v: &[u8], l: usize) -> Vec<u16> {
    v.chunks(l).map(|r| r.iter().rposition(|&x| x != PAD).map_or(0, |p| p as u16 + 1)).collect()
}
/// Rows shorter than `l` are right-padded with 255. `alpha` fixes the symbol order when a prior is used.
pub fn qual_encode(v: &[u8], l: usize, prior: Option<(&QualPrior, &[u8])>) -> Vec<u8> {
    let len = row_lens(v, l);
    let mut syms = ranks(v);
    let mut out = vec![0u8];
    let mut use_prior = None;
    if let Some((p, a)) = prior {
        if syms.iter().all(|s| a.contains(s)) {
            syms = a.to_vec();
            use_prior = Some(p);
            out[0] |= 1
        }
    }
    if syms.len() > 64 {
        out[0] = 2;
        out.extend(zstd::bulk::compress(v, 9).unwrap());
        return out;
    }
    out.push(syms.len() as u8);
    out.extend(&syms);
    let lb: Vec<u8> = len.iter().flat_map(|x| x.to_le_bytes()).collect();
    let lp = pack_encode(&lb, 2);
    out.extend((lp.len() as u32).to_le_bytes());
    out.extend(lp);
    if syms.is_empty() {
        return out;
    }
    let mut map = [0u8; 256];
    for (i, &s) in syms.iter().enumerate() {
        map[s as usize] = i as u8
    }
    let mut t: Vec<u8> = v.iter().map(|&x| map[x as usize]).collect();
    let mut m = QualModel::new(use_prior);
    let mut e = Encoder::new();
    m.run(&mut e, &mut t, l, &len, syms.len());
    out.extend(e.finish());
    out
}
pub fn qual_decode(b: &[u8], l: usize, rows: usize, prior: Option<&QualPrior>) -> Vec<u8> {
    if b[0] == 2 {
        return zstd::bulk::decompress(&b[1..], l * rows).unwrap();
    }
    let k = b[1] as usize;
    let syms = &b[2..2 + k];
    let mut i = 2 + k;
    let n = u32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as usize;
    i += 4;
    let len: Vec<u16> =
        pack_decode(&b[i..i + n], 2, rows * 2).chunks(2).map(|x| u16::from_le_bytes([x[0], x[1]])).collect();
    i += n;
    let mut t = vec![0u8; l * rows];
    if k > 0 {
        let mut m = QualModel::new(if b[0] & 1 == 1 {
            Some(prior.expect("chunk needs the store's quality prior"))
        } else {
            None
        });
        m.run(&mut Decoder::new(&b[i..]), &mut t, l, &len, k);
    }
    for (r, &n) in len.iter().enumerate() {
        for j in 0..l {
            let x = &mut t[r * l + j];
            *x = if j < n as usize { syms[*x as usize] } else { PAD }
        }
    }
    t
}
/// Train a shared prior: the learned model, stored once per store.
pub fn qual_train(v: &[u8], l: usize) -> (QualPrior, Vec<u8>) {
    let len = row_lens(v, l);
    let syms = ranks(v);
    let mut map = [0u8; 256];
    for (i, &s) in syms.iter().enumerate() {
        map[s as usize] = i as u8
    }
    let mut t: Vec<u8> = v.iter().map(|&x| map[x as usize]).collect();
    let mut m = QualModel::new(None);
    m.run(&mut Encoder::new(), &mut t, l, &len, syms.len());
    (m.prior(), syms)
}
impl QualPrior {
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o: Vec<u8> = self.t.iter().flat_map(|p| p.0.to_le_bytes()).collect();
        o.extend(self.w.iter().flatten().flat_map(|w| w.to_le_bytes()));
        o
    }
    pub fn from_bytes(b: &[u8]) -> Self {
        let n = (NC << TB) * 4;
        let g = |x: &[u8]| u32::from_le_bytes(x.try_into().unwrap());
        QualPrior {
            t: b[..n].chunks(4).map(|x| Prob(g(x))).collect(),
            w: b[n..].chunks(4 * NC).map(|r| std::array::from_fn(|i| g(&r[i * 4..i * 4 + 4]) as i32)).collect(),
        }
    }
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
    fn pack_round_trip() {
        let mut s = 7;
        for w in [1usize, 2, 4, 8] {
            for n in [1usize, 2, 1000, 30001] {
                for m in [1u64, 5, 300, u64::MAX] {
                    let mut acc = 0u64;
                    let d: Vec<u8> = (0..n)
                        .flat_map(|_| {
                            acc = acc.wrapping_add(rng(&mut s) % m);
                            acc.to_le_bytes()[..w].to_vec()
                        })
                        .collect();
                    assert_eq!(pack_decode(&pack_encode(&d, w), w, d.len()), d);
                }
            }
        }
    }
    #[test]
    fn bit_modes_round_trip() {
        let mut s = 5;
        for w in [2usize, 4, 8] {
            for gaps in [false, true] {
                let mut a = 0u64;
                let d: Vec<u8> = (0..9000)
                    .flat_map(|i| {
                        let v = if i % 977 == 0 { rng(&mut s) } else { rng(&mut s) % 400 };
                        a = if gaps { a.wrapping_add(v) } else { v };
                        a.to_le_bytes()[..w].to_vec()
                    })
                    .collect();
                let (mn, wd) = range(&d, w);
                let mut e = Encoder::new();
                bits(&mut e, &mut d.clone(), 9000, w, gaps, mn, wd);
                let b = e.finish();
                let mut o = vec![0u8; d.len()];
                bits(&mut Decoder::new(&b), &mut o, 9000, w, gaps, mn, wd);
                assert_eq!(o, d);
            }
        }
    }
    #[test]
    fn qual_round_trip() {
        let mut s = 9;
        for k in [1u64, 4, 8, 9, 41, 64, 90] {
            let l = 37;
            let mut v = vec![PAD; 500 * l];
            for r in 0..500 {
                let n = (rng(&mut s) % (l as u64 + 1)) as usize;
                for j in 0..n {
                    v[r * l + j] = (rng(&mut s) % k) as u8
                }
            }
            let e = qual_encode(&v, l, None);
            assert_eq!(qual_decode(&e, l, 500, None), v);
            if k <= 64 {
                let (p, a) = qual_train(&v[..100 * l], l);
                let p = QualPrior::from_bytes(&p.to_bytes());
                let e = qual_encode(&v, l, Some((&p, &a)));
                assert_eq!(qual_decode(&e, l, 500, Some(&p)), v);
            }
        }
    }
}

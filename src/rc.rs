//! Integer-only adaptive arithmetic coding. No floats at run time, so an
//! encoded chunk decodes to the same bytes on every CPU.

/// Binary arithmetic coder, 32-bit carryless, 16-bit probabilities of a 1 bit.
pub struct Encoder {
    x1: u32,
    x2: u32,
    pub out: Vec<u8>,
}
impl Default for Encoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Encoder {
    pub fn new() -> Self {
        Self { x1: 0, x2: u32::MAX, out: Vec::new() }
    }
    #[inline(always)]
    pub fn bit(&mut self, b: u32, p1: u32) {
        let mid = self.x1 + (((self.x2 - self.x1) as u64 * p1 as u64) >> 16) as u32;
        if b != 0 {
            self.x2 = mid
        } else {
            self.x1 = mid + 1
        }
        while (self.x1 ^ self.x2) & 0xff00_0000 == 0 {
            self.out.push((self.x2 >> 24) as u8);
            self.x1 <<= 8;
            self.x2 = (self.x2 << 8) | 255;
        }
    }
    pub fn finish(mut self) -> Vec<u8> {
        self.out.extend_from_slice(&self.x1.to_be_bytes());
        self.out
    }
}
pub struct Decoder<'a> {
    x1: u32,
    x2: u32,
    x: u32,
    buf: &'a [u8],
    i: usize,
}
impl<'a> Decoder<'a> {
    pub fn new(buf: &'a [u8]) -> Self {
        let mut d = Self { x1: 0, x2: u32::MAX, x: 0, buf, i: 0 };
        for _ in 0..4 {
            d.x = (d.x << 8) | d.next()
        }
        d
    }
    #[inline(always)]
    fn next(&mut self) -> u32 {
        let v = self.buf.get(self.i).copied().unwrap_or(0);
        self.i += 1;
        v as u32
    }
    #[inline(always)]
    pub fn bit(&mut self, p1: u32) -> u32 {
        let mid = self.x1 + (((self.x2 - self.x1) as u64 * p1 as u64) >> 16) as u32;
        let b = if self.x <= mid {
            self.x2 = mid;
            1
        } else {
            self.x1 = mid + 1;
            0
        };
        while (self.x1 ^ self.x2) & 0xff00_0000 == 0 {
            self.x1 <<= 8;
            self.x2 = (self.x2 << 8) | 255;
            self.x = (self.x << 8) | self.next();
        }
        b
    }
}

/// One interface for both directions keeps encoder and decoder models identical.
pub trait Coder {
    fn code(&mut self, b: u32, p1: u32) -> u32;
}
impl Coder for Encoder {
    #[inline(always)]
    fn code(&mut self, b: u32, p: u32) -> u32 {
        self.bit(b, p);
        b
    }
}
impl Coder for Decoder<'_> {
    #[inline(always)]
    fn code(&mut self, _b: u32, p: u32) -> u32 {
        self.bit(p)
    }
}

/// Adaptive probability: 22-bit probability, 10-bit hit count, so new contexts
/// learn fast and old ones settle.
#[derive(Clone, Copy)]
pub struct Prob(pub u32);
impl Prob {
    pub const INIT: Prob = Prob(1 << 31);
    #[inline(always)]
    pub fn p16(self) -> u32 {
        (self.0 >> 16).clamp(32, 65535 - 32)
    }
    #[inline(always)]
    pub fn update(&mut self, b: u32, limit: u32) {
        let n = self.0 & 1023;
        let p = (self.0 >> 10) as i32;
        let target = if b != 0 { (1 << 22) - 1 } else { 0 };
        let np = p + (((target - p) as i64 * RECIP[n as usize] as i64) >> 16) as i32;
        self.0 = ((np as u32) << 10) | if n < limit { n + 1 } else { n };
    }
}
const RECIP: [i32; 1024] = {
    let mut t = [0; 1024];
    let mut i = 0;
    while i < 1024 {
        t[i] = (65536.0 / (i as f64 + 1.6)) as i32;
        i += 1
    }
    t
};

/// Logistic helpers (12-bit domain), as in the PAQ family.
pub fn squash(d: i32) -> i32 {
    const T: [i32; 33] = [
        1, 2, 3, 6, 10, 16, 27, 45, 73, 120, 194, 310, 488, 747, 1101, 1546, 2047, 2549, 2994, 3348, 3607, 3785, 3901,
        3975, 4022, 4050, 4068, 4079, 4085, 4089, 4092, 4093, 4094,
    ];
    if d > 2047 {
        return 4095;
    }
    if d < -2047 {
        return 0;
    }
    let w = d & 127;
    let i = ((d >> 7) + 16) as usize;
    (T[i] * (128 - w) + T[i + 1] * w + 64) >> 7
}
pub struct Stretch(pub Vec<i16>);
impl Default for Stretch {
    fn default() -> Self {
        Self::new()
    }
}

impl Stretch {
    pub fn new() -> Self {
        let mut t = vec![0i16; 4096];
        let mut pi = 0;
        for x in -2047..=2047 {
            let v = squash(x);
            for i in pi..=v {
                t[i as usize] = x as i16
            }
            pi = v + 1
        }
        for i in pi..4096 {
            t[i as usize] = 2047
        }
        Stretch(t)
    }
}

/// Online logistic mixer over N predictions; integer weights.
pub struct Mixer<const N: usize> {
    w: Vec<[i32; N]>,
    x: [i32; N],
    sel: usize,
    pr: i32,
    lr: i32,
}
impl<const N: usize> Mixer<N> {
    pub fn new(nsel: usize, lr: i32) -> Self {
        Self { w: vec![[(1 << 16) / N as i32 * 14 / 10; N]; nsel], x: [0; N], sel: 0, pr: 2048, lr }
    }
    pub fn weights(&self) -> &Vec<[i32; N]> {
        &self.w
    }
    pub fn set_weights(&mut self, w: Vec<[i32; N]>) {
        self.w = w
    }
    #[inline(always)]
    pub fn mix(&mut self, x: [i32; N], sel: usize) -> u32 {
        self.x = x;
        self.sel = sel;
        let w = &self.w[sel];
        let mut s = 0i64;
        for i in 0..N {
            s += x[i] as i64 * w[i] as i64
        }
        let d = (s >> 13) as i32; // stretch domain with 3 extra bits
        self.pr = squash_fine(d);
        (self.pr as u32).clamp(24, 65535 - 24)
    }
    #[inline(always)]
    pub fn update(&mut self, b: u32) {
        let err = ((((b as i32) << 16) - self.pr) * self.lr) >> 6;
        let w = &mut self.w[self.sel];
        for i in 0..N {
            w[i] += ((self.x[i] as i64 * err as i64 + 0x8000) >> 16) as i32
        }
    }
}
/// squash with 3 fractional input bits and a 16-bit result.
#[inline(always)]
fn squash_fine(d: i32) -> i32 {
    SQ[(d.clamp(-16383, 16383) + 16384) as usize] as i32
}
static SQ: std::sync::LazyLock<Vec<u16>> = std::sync::LazyLock::new(|| {
    (0..32768)
        .map(|i| {
            // table built once from integer interpolation of the fixed squash() knots
            let d = i - 16384;
            let lo = d >> 3;
            let f = d & 7;
            let a = sq16(lo);
            let b = sq16(lo + 1);
            (a + (((b - a) * f) >> 3)) as u16
        })
        .collect()
});
fn sq16(d: i32) -> i32 {
    // 16-bit logistic from a Q30 integer exp table
    let x = d.clamp(-2047, 2047);
    // e^(1/256) in Q30 by repeated multiplication keeps this platform independent
    const E: u64 = 1077944241;
    let mut v: u128 = 1 << 30;
    let n = x.unsigned_abs();
    let mut base = E as u128;
    let mut k = n;
    while k > 0 {
        if k & 1 == 1 {
            v = (v * base) >> 30
        }
        base = (base * base) >> 30;
        k >>= 1
    }
    let p = ((v << 16) / (v + (1 << 30))) as i32;
    let p = p.min(65535);
    if x >= 0 {
        p
    } else {
        65535 - p
    }
}

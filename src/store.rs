//! Cohort store: many coordinate-sorted BAMs -> one Zarr v3 store, and back.
use crate::query::Rows;
use crate::{bam::*, genome::*, names::*, texts::*, zarr::*};
use rayon::prelude::*;
use serde_json::Value;
use std::{collections::HashMap, path::Path};

pub const RC: usize = 4096;
pub const EC: usize = 16384;
/// Rows per chunk of the small columns. Four chunks of `reads/qual`, so that both still end at the same reads.
pub const WC: usize = 4 * RC;
pub(crate) const CODE: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4]; // BAM nibble -> ACGTN = 0..4
pub(crate) const NIB: [u8; 5] = [1, 2, 4, 8, 15];
/// Letters of the BAM nibbles. Each nibble has one bit for A, C, G and T, so R (A or G) is 5 and N is 15.
pub(crate) const LETTERS: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// The nibble on the other strand.
pub(crate) fn complement(x: u8) -> u8 {
    (x.reverse_bits()) >> 4
}
pub(crate) const CH: &[u8; 5] = b"ACGTN";
// bits of reads/derived: field is absent from the store because it can be recomputed exactly
pub(crate) const D_MD: u8 = 1;
pub(crate) const D_NM: u8 = 2;
pub(crate) const D_MC: u8 = 4;
pub(crate) const D_RG: u8 = 8;
pub(crate) const D_MATE: u8 = 16;
pub(crate) const D_NOQ: u8 = 32;
pub(crate) const D_AS: u8 = 64;
pub(crate) const D_MQ: u8 = 128;

/// `seq` is the published genome and defines coordinates, MD, NM and AS. `code` is what reads are predicted from: the
/// cohort's own most common base at each position, in the same coordinates.
pub struct Reference {
    pub names: Vec<String>,
    pub start: Vec<usize>,
    pub seq: Vec<u8>,
    pub code: Vec<u8>,
}
/// The text of a FASTA file as read from disk, which may be compressed with gzip or zstd.
pub fn fasta_text(raw: Vec<u8>, p: &Path) -> Vec<u8> {
    let text = if raw.starts_with(&[31, 139]) {
        let mut t = vec![];
        let r = std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&raw[..]), &mut t);
        r.unwrap_or_else(|e| panic!("{} is damaged: {e}", p.display()));
        t
    } else if raw.starts_with(&[0x28, 0xB5, 0x2F, 0xFD]) {
        // genomes that are kept under a name consist of many frames, which are read in parallel
        let mut frames = vec![];
        let mut rest = &raw[..];
        while !rest.is_empty() {
            let n = zstd::zstd_safe::find_frame_compressed_size(rest).unwrap_or(rest.len());
            frames.push(&rest[..n]);
            rest = &rest[n..]
        }
        let some =
            |f: &&[u8]| zstd::stream::decode_all(*f).unwrap_or_else(|e| panic!("{} is damaged: {e}", p.display()));
        let parts: Vec<Vec<u8>> = frames.par_iter().map(some).collect();
        drop(raw);
        parts.concat()
    } else {
        raw
    };
    assert!(text.first() == Some(&b'>'), "{} is not a FASTA file", p.display());
    text
}
/// Every record of a FASTA file, read in parallel: `f` gets the header line and the lines below it. Besides a file, `p` can be
/// the name of a genome that is kept on this computer.
pub fn fasta_records<T: Send>(p: &Path, f: impl Fn(&[u8], &[u8]) -> T + Sync) -> Vec<T> {
    let kept = if p.exists() { None } else { crate::genomes::find(p) };
    let p = kept.as_deref().unwrap_or(p);
    let raw = std::fs::read(p).unwrap_or_else(|e| {
        let name = p.to_string_lossy();
        // a bare word is more likely a name than a file
        if e.kind() == std::io::ErrorKind::NotFound && !name.contains(['/', '\\', '.']) {
            panic!("{}", crate::genomes::unknown(&name))
        }
        panic!("{}: {e}", p.display())
    });
    records(&fasta_text(raw, p), f)
}
/// Code of a base in a text: 0-3 = A C G T, 4 = anything else.
pub fn base(b: &u8) -> u8 {
    match b | 32 {
        b'a' => 0,
        b'c' => 1,
        b'g' => 2,
        b't' => 3,
        _ => 4,
    }
}
pub fn records<T: Send>(raw: &[u8], f: impl Fn(&[u8], &[u8]) -> T + Sync) -> Vec<T> {
    let at: Vec<usize> = (0..raw.len())
        .into_par_iter()
        .with_min_len(1 << 20)
        .filter(|&i| raw[i] == b'>' && (i == 0 || raw[i - 1] == b'\n'))
        .collect();
    (0..at.len())
        .into_par_iter()
        .map(|k| {
            let c = &raw[at[k] + 1..at.get(k + 1).copied().unwrap_or(raw.len())];
            let n = c.iter().position(|&b| b == b'\n').unwrap_or(c.len());
            f(&c[..n], &c[n..])
        })
        .collect()
}
impl Reference {
    /// Plain or gzipped FASTA. Contigs are read in parallel.
    pub fn fasta(p: &Path) -> Self {
        let contigs: Vec<(String, Vec<u8>)> = fasta_records(p, |head, body| {
            let name = String::from_utf8_lossy(head).split_whitespace().next().unwrap_or("").to_string();
            (name, body.iter().filter(|b| !b.is_ascii_whitespace()).map(base).collect())
        });
        let mut r = Reference { names: vec![], start: vec![], seq: vec![], code: vec![] };
        for (n, c) in contigs {
            r.names.push(n);
            r.start.push(r.seq.len());
            r.seq.extend(c)
        }
        r.start.push(r.seq.len());
        r.code = r.seq.clone();
        r
    }
    /// The same genome with only the given contigs, in the given order.
    pub fn reorder(self, contigs: &[(String, usize)]) -> Self {
        if self.names.iter().eq(contigs.iter().map(|c| &c.0))
            && self.start.windows(2).zip(contigs).all(|(w, c)| w[1] - w[0] == c.1)
        {
            return self;
        }
        let mut r = Reference { names: vec![], start: vec![], seq: vec![], code: vec![] };
        for (name, len) in contigs {
            let t = self.names.iter().position(|n| n == name);
            let t = t.unwrap_or_else(|| panic!("contig {name} is in the BAM files but not in the reference FASTA"));
            let s = &self.seq[self.start[t]..self.start[t + 1]];
            assert!(
                s.len() == *len,
                "contig {name} has {len} bases in the BAM files but {} in the FASTA: another genome version",
                s.len()
            );
            r.names.push(name.clone());
            r.start.push(r.seq.len());
            r.seq.extend(s)
        }
        r.start.push(r.seq.len());
        r.code = r.seq.clone();
        r
    }
    #[inline]
    pub fn at(&self, tid: i32, p: usize) -> u8 {
        let i = self.start[tid as usize] + p;
        if i < self.start[tid as usize + 1] {
            self.seq[i]
        } else {
            4
        }
    }
}

/// Walk a CIGAR and yield the exact MD string and NM count.
pub(crate) fn md_nm(rf: &impl Bases, tid: i32, pos: i32, cg: &[u32], sq: &[u8]) -> (Vec<u8>, u32) {
    let mut buf = [4u8; RUN];
    let (mut md, mut nm, mut run, mut rp, mut qp) = (vec![], 0u32, 0u32, pos as usize, 0usize);
    for &c in cg {
        let (n, op) = ((c >> 4) as usize, c & 15);
        match op {
            0 | 7 | 8 => {
                for part in sq[qp..qp + n].chunks(RUN) {
                    let r = &mut buf[..part.len()];
                    rf.fetch(tid, rp, r);
                    for (&r, &q) in r.iter().zip(part) {
                        if r == q && r < 4 {
                            run += 1
                        } else {
                            md.extend(run.to_string().bytes());
                            md.push(CH[r as usize]);
                            run = 0;
                            nm += 1
                        }
                    }
                    rp += part.len()
                }
                qp += n
            }
            1 => {
                nm += n as u32;
                qp += n
            }
            2 => {
                nm += n as u32;
                md.extend(run.to_string().bytes());
                md.push(b'^');
                for _ in 0..n {
                    md.push(CH[rf.at(tid, rp) as usize]);
                    rp += 1
                }
                run = 0
            }
            3 => rp += n,
            4 => qp += n,
            _ => {}
        }
    }
    md.extend(run.to_string().bytes());
    (md, nm)
}
pub fn cigar_str(c: &[u32]) -> Vec<u8> {
    if c.is_empty() {
        return b"*".to_vec();
    }
    c.iter()
        .flat_map(|&x| {
            let mut s = (x >> 4).to_string().into_bytes();
            s.push(b"MIDNSHP=X"[(x & 15) as usize]);
            s
        })
        .collect()
}
pub(crate) fn tlen(p1: i32, c1: &[u32], p2: i32, c2: &[u32], first: bool) -> i32 {
    let e = (p1 + ref_span(c1)).max(p2 + ref_span(c2));
    let s = p1.min(p2);
    if p1 < p2 || (p1 == p2 && first) {
        e - s
    } else {
        s - e
    }
}
pub(crate) fn num(k: &[u8; 3], v: &[u8]) -> i64 {
    match k[2] {
        b'c' => v[0] as i8 as i64,
        b'C' | b'A' => v[0] as i64,
        b's' => i16::from_le_bytes([v[0], v[1]]) as i64,
        b'S' => u16at(v, 0) as i64,
        b'i' => i32at(v, 0) as i64,
        _ => i32at(v, 0) as u32 as i64,
    }
}
pub(crate) fn isint(t: u8) -> bool {
    b"cCsSiIA".contains(&t)
}

/// Alignment score as bwa counts it: +1 match, -4 mismatch, -1 against N, -6 and -1 per base for gaps.
pub(crate) fn score(rf: &impl Bases, tid: i32, pos: i32, cg: &[u32], sq: &[u8]) -> i64 {
    let mut buf = [4u8; RUN];
    let (mut s, mut rp, mut qp) = (0i64, pos as usize, 0usize);
    for &c in cg {
        let (n, op) = ((c >> 4) as usize, c & 15);
        match op {
            0 | 7 | 8 => {
                for part in sq[qp..qp + n].chunks(RUN) {
                    let r = &mut buf[..part.len()];
                    rf.fetch(tid, rp, r);
                    // written without branches, so that the compiler compares many bases at once
                    let (mut same, mut unknown) = (0u32, 0u32);
                    for (&r, &q) in r.iter().zip(part) {
                        let n = (r == 4) | (q == 4);
                        unknown += n as u32;
                        same += (!n & (r == q)) as u32
                    }
                    let other = part.len() as i64 - same as i64 - unknown as i64;
                    s += same as i64 - unknown as i64 - 4 * other;
                    rp += part.len()
                }
                qp += n
            }
            1 => {
                s -= 6 + n as i64;
                qp += n
            }
            2 => {
                s -= 6 + n as i64;
                rp += n
            }
            3 => rp += n,
            4 => qp += n,
            _ => {}
        }
    }
    s
}

/// The derived bit that says a tag was left out because it can be recomputed.
pub(crate) fn tag_bit(t: &[u8]) -> u8 {
    match t {
        b"MD" => D_MD,
        b"NM" => D_NM,
        b"MC" => D_MC,
        b"RG" => D_RG,
        b"AS" => D_AS,
        b"MQ" => D_MQ,
        _ => 0,
    }
}
/// Rewrite = and X operations after bases changed.
fn renew_ops(rf: &impl Bases, tid: i32, pos: i32, cg: &[u32], sq: &[u8]) -> Vec<u32> {
    let mut o: Vec<u32> = vec![];
    let mut add = |n: u32, op: u32| match o.last_mut() {
        Some(l) if *l & 15 == op => *l += n << 4,
        _ => o.push(n << 4 | op),
    };
    let (mut rp, mut qp) = (pos as usize, 0usize);
    for &c in cg {
        let (n, op) = (c >> 4, c & 15);
        match op {
            7 | 8 => {
                for _ in 0..n {
                    let r = rf.at(tid, rp);
                    add(1, if r < 4 && r == sq[qp] { 7 } else { 8 });
                    rp += 1;
                    qp += 1
                }
            }
            _ => {
                add(n, op);
                match op {
                    0 => {
                        rp += n as usize;
                        qp += n as usize
                    }
                    1 | 4 => qp += n as usize,
                    2 | 3 => rp += n as usize,
                    _ => {}
                }
            }
        }
    }
    o
}
/// What to keep of the base qualities. Everything except Exact is lossy and is recorded in the store's attributes.
pub enum Quals {
    Exact,
    Bins(Vec<u8>),
    Sites { keep: Vec<u64>, below: u8 },
    Auto { min: u32, below: u8 },
}

/// Positions from a VCF or a two-column table (contig, 1-based position), as a bitmap over the genome.
pub fn site_map(p: &Path, rf: &Reference) -> Vec<u64> {
    let b = std::fs::read(p).unwrap();
    let t = if b.starts_with(&[31, 139]) {
        let mut o = String::new();
        std::io::Read::read_to_string(&mut flate2::read::MultiGzDecoder::new(&b[..]), &mut o).unwrap();
        o
    } else {
        String::from_utf8(b).unwrap()
    };
    let mut m = vec![0u64; rf.seq.len() / 64 + 1];
    for l in t.lines().filter(|l| !l.starts_with('#')) {
        let mut f = l.split('\t');
        let (c, q) = (f.next().unwrap(), f.next().unwrap().parse::<usize>().expect("position"));
        let k = rf.names.iter().position(|n| n == c).unwrap_or_else(|| panic!("contig {c} is not in the reference"));
        let i = rf.start[k] + q - 1;
        m[i / 64] |= 1 << (i % 64)
    }
    m
}

/// ISO 8601 run date to whole seconds since 1970 (UTC).
pub fn epoch(s: &str) -> Option<i64> {
    let n = |a: usize, b: usize| s.get(a..b)?.parse::<i64>().ok();
    let (y, m, d) = (n(0, 4)?, n(5, 7)?, n(8, 10)?);
    let y2 = if m <= 2 { y - 1 } else { y };
    let e = y2.div_euclid(400);
    let yoe = y2 - e * 400;
    let doy = (153 * (m + if m > 2 { -3 } else { 9 }) + 2) / 5 + d - 1;
    let days = e * 146097 + yoe * 365 + yoe / 4 - yoe / 100 + doy - 719468;
    let mut t = days * 86400;
    if s.len() >= 19 {
        t += n(11, 13)? * 3600 + n(14, 16)? * 60 + n(17, 19)?;
        let z = s[19..].trim_start_matches(|c: char| c == '.' || c.is_ascii_digit());
        if z.starts_with(['+', '-']) {
            let q: String = z[1..].chars().filter(|c| c.is_ascii_digit()).collect();
            let o = q.get(..2)?.parse::<i64>().ok()? * 3600
                + q.get(2..4).and_then(|x| x.parse::<i64>().ok()).unwrap_or(0) * 60;
            t -= if z.starts_with('+') { o } else { -o }
        }
    }
    Some(t)
}
/// The flag bit of reads marked as duplicates.
pub(crate) const DUP: u16 = 0x400;
/// Two reads that face each other as expected, both or neither of them marked as a duplicate.
fn ordinary(lead: u16, other: u16) -> bool {
    matches!((lead & !DUP, other & !DUP), (99, 147) | (163, 83)) && (lead ^ other) & DUP == 0
}
/// What the flags of an ordinary pair say beyond that: bit 0, read 2 comes first; bit 1, marked as duplicate.
fn lead_code(lead: u16) -> u8 {
    (lead & !DUP == 163) as u8 | ((lead & DUP != 0) as u8) << 1
}
fn pair_flags(code: u8) -> (u16, u16) {
    let (a, b) = if code & 1 == 0 { (99, 147) } else { (163, 83) };
    let d = if code & 2 != 0 { DUP } else { 0 };
    (a | d, b | d)
}
/// Flags and mate links of ordinary pairs, predicted from positions. In one cell, a leading read is coded 0 (flag 99) or
/// 1 (flag 163), plus 128 when the pair is marked as a duplicate; the read that completes a pair is coded 2 + k, where k
/// ranks the still-open leading reads by how close the resulting distance is to the cohort's usual one. k is almost always
/// 0. 255 = anything else, stored in full.
pub(crate) const REACH: i64 = 2000;
pub(crate) const OPEN: usize = 64;
pub(crate) fn pair_codes(pos: &[i32], flag: &[u16], mate: &[u32], dist: i64) -> Vec<u8> {
    let n = pos.len();
    let mut c = vec![255u8; n];
    let mut from = vec![u32::MAX; n];
    let mut open: Vec<usize> = vec![];
    for k in 0..n {
        let p = pos[k] as i64;
        if from[k] != u32::MAX {
            let t = from[k] as usize;
            let key = |x: usize| ((p - pos[x] as i64 - dist).abs(), x);
            let kt = key(t);
            c[k] = 2 + open.iter().filter(|&&x| p - pos[x] as i64 <= REACH && key(x) < kt).count() as u8;
            open.retain(|&x| x != t)
        } else if mate[k] > 0 {
            let j = k + mate[k] as usize;
            if open.len() >= OPEN {
                open.retain(|&x| p - pos[x] as i64 <= REACH)
            }
            if j < n && ordinary(flag[k], flag[j]) && pos[j] as i64 - p <= REACH && open.len() < OPEN {
                c[k] = lead_code(flag[k]) & 1 | (flag[k] & DUP != 0) as u8 * 128;
                from[j] = k as u32;
                open.push(k)
            }
        }
    }
    c
}
fn unpair(
    pos: &[i32],
    code: &[u8],
    odd: &mut dyn Iterator<Item = (u16, u32)>,
    dist: i64,
    flag: &mut Vec<u16>,
    mate: &mut Vec<u32>,
) {
    let base = flag.len();
    let mut open: Vec<usize> = vec![];
    for k in 0..pos.len() {
        let p = pos[k] as i64;
        match code[k] {
            255 => {
                let (f, m) = odd.next().expect("pair table");
                flag.push(f);
                mate.push(m)
            }
            c @ (0 | 1 | 128 | 129) => {
                flag.push(pair_flags(c & 1 | c >> 7 << 1).0);
                mate.push(0);
                open.push(k)
            }
            c => {
                let key = |x: usize| ((p - pos[x] as i64 - dist).abs(), x);
                let near = open.iter().copied().filter(|&x| p - pos[x] as i64 <= REACH);
                let t = if c == 2 {
                    near.min_by_key(|&x| key(x)).unwrap()
                } else {
                    let mut v: Vec<usize> = near.collect();
                    v.sort_by_key(|&x| key(x));
                    v[c as usize - 2]
                };
                open.retain(|&x| x != t && p - pos[x] as i64 <= REACH);
                flag.push(pair_flags(lead_code(flag[base + t])).1);
                mate.push(0);
                mate[base + t] = (k - t) as u32
            }
        }
    }
}

/// Where a cell's reads lie, stored once per DNA fragment: start, distance to the second read, and which mate comes first.
/// Positions, flags and mate links of ordinary pairs (flags 99/147 and 163/83) all follow from that. Other reads are listed
/// in full. The usual order is by position, then first reads, second reads, others; `shift` records the rare exceptions.
#[derive(Default)]
pub(crate) struct Place {
    pub start: Vec<i32>,
    pub insert: Vec<u16>,
    pub second: Vec<u8>,
    pub pos: Vec<i32>,
    pub flag: Vec<u16>,
    pub mate: Vec<u32>,
    pub row: Vec<u32>,
    pub shift: Vec<i16>,
}
fn order(start: &[i32], insert: &[u16], pos: &[i32]) -> Vec<u64> {
    let k = |p: i32, kind: u64, i: usize| (p as u32 as u64 ^ 1 << 31) << 32 | kind << 30 | i as u64;
    let mut v: Vec<u64> = Vec::with_capacity(start.len() * 2 + pos.len());
    for (i, &p) in start.iter().enumerate() {
        v.push(k(p, 0, i));
        v.push(k(p + insert[i] as i32, 1, i))
    }
    for (i, &p) in pos.iter().enumerate() {
        v.push(k(p, 2, i))
    }
    v.sort_unstable();
    v
}
impl Place {
    /// Bytes per value of the columns below.
    pub const WIDTHS: [usize; 8] = [4, 2, 1, 4, 2, 4, 4, 2];
    /// As bytes, in the order of the arrays: fragments/start, insert, second_first; singles/pos, flag, mate_fwd; order/row, shift.
    pub fn columns(&self) -> [Vec<u8>; 8] {
        macro_rules! le {
            ($v:expr) => {
                $v.iter().flat_map(|x| x.to_le_bytes()).collect()
            };
        }
        [
            le!(self.start),
            le!(self.insert),
            self.second.clone(),
            le!(self.pos),
            le!(self.flag),
            le!(self.mate),
            le!(self.row),
            le!(self.shift),
        ]
    }
    /// Every read listed in full, in its own order. Larger, but nothing can be too far out of order.
    pub fn listed(pos: Vec<i32>, flag: Vec<u16>, mate: Vec<u32>) -> Place {
        Place { pos, flag, mate, ..Default::default() }
    }
    /// None when reads at one position are too far out of the usual order for `shift`; use `listed` for such a cell.
    /// Without `pairs` every read is listed by itself.
    pub fn encode(pos: &[i32], flag: &[u16], mate: &[u32], pairs: bool) -> Option<Place> {
        let n = pos.len();
        let mut o = Place::default();
        let mut id = vec![0u64; n];
        let mut done = vec![false; n];
        for k in 0..n {
            if done[k] {
                continue;
            }
            let j = k + mate[k] as usize;
            if pairs
                && mate[k] > 0
                && j < n
                && ordinary(flag[k], flag[j])
                && (0..=65535).contains(&(pos[j] as i64 - pos[k] as i64))
            {
                id[k] = o.start.len() as u64;
                id[j] = 1 << 30 | id[k];
                done[j] = true;
                o.start.push(pos[k]);
                o.insert.push((pos[j] - pos[k]) as u16);
                o.second.push(lead_code(flag[k]))
            } else {
                id[k] = 2 << 30 | o.pos.len() as u64;
                o.pos.push(pos[k]);
                o.flag.push(flag[k]);
                o.mate.push(mate[k])
            }
        }
        let v = order(&o.start, &o.insert, &o.pos);
        let mut at: HashMap<u64, usize> = HashMap::new();
        for (i, &x) in v.iter().enumerate() {
            let y = x & 0xffff_ffff;
            if y != id[i] {
                at.insert(y, i);
            }
        }
        for k in 0..n {
            if v[k] & 0xffff_ffff != id[k] {
                let u = at[&id[k]];
                let d = k as i64 - u as i64;
                if d.abs() > 32000 {
                    return None;
                }
                o.row.push(u as u32);
                o.shift.push(d as i16)
            }
        }
        let mut w: Vec<usize> = (0..o.row.len()).collect();
        w.sort_by_key(|&i| o.row[i]);
        o.shift = w.iter().map(|&i| o.shift[i]).collect();
        o.row = w.iter().map(|&i| o.row[i]).collect();
        Some(o)
    }
}
/// Rebuild positions, flags and mate links of one cell.
fn unplace(p: &Place, f: [std::ops::Range<usize>; 3]) -> (Vec<i32>, Vec<u16>, Vec<u32>) {
    let (st, ins, sec) = (&p.start[f[0].clone()], &p.insert[f[0].clone()], &p.second[f[0].clone()]);
    let (sp, sf, sm) = (&p.pos[f[1].clone()], &p.flag[f[1].clone()], &p.mate[f[1].clone()]);
    let mut v = order(st, ins, sp);
    let old: Vec<u64> = p.row[f[2].clone()].iter().map(|&r| v[r as usize]).collect();
    for ((&r, &d), x) in p.row[f[2].clone()].iter().zip(&p.shift[f[2].clone()]).zip(old) {
        v[(r as i64 + d as i64) as usize] = x
    }
    let n = v.len();
    let (mut pos, mut flag, mut mate) = (Vec::with_capacity(n), Vec::with_capacity(n), vec![0u32; n]);
    let mut lead = vec![0u32; st.len()];
    for (k, &x) in v.iter().enumerate() {
        pos.push(((x >> 32) as u32 ^ 1 << 31) as i32);
        let i = (x & 0x3fff_ffff) as usize;
        match x >> 30 & 3 {
            0 => {
                flag.push(pair_flags(sec[i]).0);
                lead[i] = k as u32
            }
            1 => {
                flag.push(pair_flags(sec[i]).1);
                mate[lead[i] as usize] = k as u32 - lead[i]
            }
            _ => {
                flag.push(sf[i]);
                mate[k] = sm[i]
            }
        }
    }
    (pos, flag, mate)
}

/// Where each (window, sample) cell starts in the read table. Read in pieces of 1,024 cells, because the whole index of a
/// large cohort takes tens of megabytes.
pub struct Ptr {
    z: std::sync::Arc<Reader>,
    n: usize,
    /// Every 1,024th value, to find the piece that holds a row.
    coarse: Vec<u64>,
    parts: Vec<std::sync::OnceLock<Vec<u64>>>,
}
const CELLS: usize = 1024;
impl Ptr {
    fn open(z: std::sync::Arc<Reader>) -> Self {
        let n = z.rows("index/read_ptr");
        let k = n.div_ceil(CELLS);
        if z.has("index/read_ptr_coarse") {
            let coarse = z.u64s("index/read_ptr_coarse", 0, k);
            return Ptr { z, n, coarse, parts: (0..k).map(|_| Default::default()).collect() };
        }
        let all = z.u64s("index/read_ptr", 0, n);
        let coarse = all.iter().copied().step_by(CELLS).collect();
        Ptr { z, n, coarse, parts: all.chunks(CELLS).map(|c| std::sync::OnceLock::from(c.to_vec())).collect() }
    }
    fn part(&self, i: usize) -> &[u64] {
        self.parts[i].get_or_init(|| {
            let b = self.z.read_alone("index/read_ptr", i * CELLS, ((i + 1) * CELLS).min(self.n));
            b.chunks_exact(8).map(|x| u64::from_le_bytes(x.try_into().unwrap())).collect()
        })
    }
    #[inline]
    pub fn at(&self, i: usize) -> usize {
        self.part(i / CELLS)[i % CELLS] as usize
    }
    /// Fetch the pieces that hold these cells together. Local stores skip it.
    pub fn warm(&self, cells: impl Iterator<Item = usize>) {
        if self.z.far.is_none() {
            return;
        }
        let mut p: Vec<usize> = cells.map(|c| c / CELLS).filter(|&i| self.parts[i].get().is_none()).collect();
        p.sort_unstable();
        p.dedup();
        let r: Vec<_> = p.iter().map(|&i| ("index/read_ptr", i * CELLS, (i + 1) * CELLS)).collect();
        for r in r.chunks(64) {
            self.z.warm(r)
        }
    }
    /// How many leading cell edges satisfy x <= row (`or_equal`) or x < row.
    fn before(&self, row: usize, or_equal: bool) -> usize {
        let f = |x: &u64| if or_equal { *x as usize <= row } else { (*x as usize) < row };
        let i = self.coarse.partition_point(f);
        if i == 0 {
            0
        } else {
            (i - 1) * CELLS + self.part(i - 1).partition_point(f)
        }
    }
    /// The cell that holds a row.
    pub fn cell(&self, row: usize) -> usize {
        self.before(row, true) - 1
    }
    /// The first cell edge at or after a row.
    pub fn edge(&self, row: usize) -> usize {
        self.before(row, false)
    }
}
#[derive(Clone)]
pub struct Cohort {
    /// Base differences at varying positions are stored as branches, see `Span::branch`.
    graph: bool,
    /// Windows present in a saved selection; None in a whole store.
    pub only: Option<std::collections::HashSet<u32>>,
    eqx: bool,
    rgs: Vec<Vec<u8>>,
    dist: i64,
    /// Read bases as sequenced, with corrections undone.
    pub original: bool,
    pub(crate) rl: Option<u16>,
    pub z: std::sync::Arc<Reader>,
    pub rf: std::sync::Arc<Genome>,
    pub ns: usize,
    pub nw: usize,
    pub window: usize,
    pub ptr: std::sync::Arc<Ptr>,
    cig: Vec<Vec<u32>>,
    pub(crate) sets: Vec<Vec<u8>>,
    sources: std::sync::Arc<std::sync::OnceLock<SourceTable>>,
    /// Rows of the reads with ambiguous bases, one entry per base.
    ambiguous: std::sync::Arc<std::sync::OnceLock<Vec<u64>>>,
    naming: std::sync::Arc<std::sync::OnceLock<Option<Naming>>>,
    pre: Vec<String>,
    pub win0: Vec<usize>,
    pub samples: Vec<String>,
}
fn strs(v: &Value) -> Vec<String> {
    v.as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_string()).collect()
}
/// Columns for reads a..b, with ragged cursors already placed at read a.
pub(crate) struct Span {
    pub nfix: Vec<u16>,
    pub foff: Vec<u16>,
    pub fbase: Vec<u8>,
    pub fqual: Vec<u8>,
    pub pos: Vec<i32>,
    pub len: Vec<u16>,
    pub cid: Vec<u32>,
    pub nsub: Vec<u16>,
    pub off: Vec<u16>,
    pub base: Vec<u8>,
    pub lit: Vec<u8>,
    /// Which base each read shows at each varying position it crosses: 0 the common one, 1 the second.
    pub branch: Vec<u8>,
}
impl Cohort {
    pub fn open(p: &Path, fa: Option<&Path>) -> Self {
        Self::from_reader(Reader::open(p), fa)
    }
    pub fn from_reader(z: Reader, fa: Option<&Path>) -> Self {
        Self::build(z, fa, None)
    }
    /// Samples that were appended to a store: `first` and `last` are the first samples and those before these.
    pub fn after(z: Reader, first: &Cohort, last: &Cohort) -> Self {
        Self::build(z, None, Some((first, last)))
    }
    fn build(z: Reader, fa: Option<&Path>, before: Option<(&Cohort, &Cohort)>) -> Self {
        let a = z.meta["attributes"]["seqzarr"].clone();
        assert!(a["layout"] != "proteins", "this store holds only proteins");
        let ct = a["contigs"].as_array().unwrap();
        let names: Vec<String> = ct.iter().map(|c| c["name"].as_str().unwrap().into()).collect();
        let mut start = vec![0];
        for c in ct {
            start.push(start.last().unwrap() + c["length"].as_u64().unwrap() as usize)
        }
        let z = std::sync::Arc::new(z);
        z.warm(&[
            ("dict/cigar_ptr", 0, usize::MAX),
            ("dict/cigar_op", 0, usize::MAX),
            ("index/read_ptr_coarse", 0, usize::MAX),
        ]);
        let glen = *start.last().unwrap();
        let graph = z.has("reads/n_extra");
        let patches = Spots::open(glen, &z, ["consensus/position", "consensus/base", "index/patch_ptr"]);
        let sites = if graph {
            Spots::open(glen, &z, ["consensus/variable_position", "consensus/second_base", "index/site_ptr"])
        } else {
            Spots::none(glen)
        };
        // an embedded genome is read when needed, and its chunks carry checksums; a separate one is checked here
        let rf = if let Some((first, last)) = before {
            assert!(first.rf.names == names && first.rf.start == start, "appended samples have another genome");
            Genome::after(&first.rf, &last.rf, patches, sites)
        } else if a["reference"] == "embedded" && fa.is_none() {
            Genome::new(names, start.clone(), patches, sites, z.clone())
        } else {
            assert!(a["reference"] != "store", "these samples are part of a larger store: open that store");
            let r = Reference::fasta(fa.expect("store has an external reference: pass the FASTA"));
            let len = |c: &Value| c["length"].as_u64().unwrap() as usize;
            let r = r.reorder(&names.iter().cloned().zip(ct.iter().map(len)).collect::<Vec<_>>());
            for (t, c) in ct.iter().enumerate() {
                assert_eq!(
                    c["crc32c"].as_str().unwrap(),
                    format!("{:08x}", crc32c::crc32c(&r.seq[start[t]..start[t + 1]])),
                    "wrong reference for {}",
                    names[t]
                )
            }
            Genome::loaded(r, patches, sites)
        };
        let window = a["window"].as_u64().unwrap() as usize;
        let mut win0 = vec![0];
        for t in 0..start.len() - 1 {
            win0.push(win0[t] + (start[t + 1] - start[t]).div_ceil(window))
        }
        let at = &z.arr("index/read_ptr")["attributes"];
        let (ns, nw) = (at["n_sample"].as_u64().unwrap() as usize, at["n_window"].as_u64().unwrap() as usize);
        let cp = z.u64s("dict/cigar_ptr", 0, z.rows("dict/cigar_ptr"));
        let co = z.u32s("dict/cigar_op", 0, z.rows("dict/cigar_op"));
        let cig = cp.windows(2).map(|w| co[w[0] as usize..w[1] as usize].to_vec()).collect();
        assert_eq!(a["reads_per_chunk"].as_u64(), Some(RC as u64), "store was written with another chunk size");
        Cohort {
            graph,
            eqx: co.iter().any(|&x| matches!(x & 15, 7 | 8)),
            dist: a["pair_distance"].as_i64().unwrap_or(0),
            rgs: if a["rg_ids"].is_array() {
                let id =
                    |x: String| if x.is_empty() { vec![] } else { x.into_bytes().into_iter().chain([0]).collect() };
                strs(&a["rg_ids"]).into_iter().map(id).collect()
            } else {
                let id = |x: &str| x.split(['\t', '\n']).next().unwrap().bytes().chain([0]).collect();
                strs(&a["headers"]).iter().map(|h| h.split("\tID:").nth(1).map_or(vec![], id)).collect()
            },
            original: false,
            rl: a["read_length"].as_u64().map(|x| x as u16),
            ptr: Ptr::open(z.clone()).into(),
            rf: rf.into(),
            ns,
            nw,
            window,
            cig,
            only: (z.has("selection/windows"))
                .then(|| z.u32s("selection/windows", 0, z.rows("selection/windows")).into_iter().collect()),
            sets: strs(&a["tag_sets"]).into_iter().map(|s| s.into_bytes()).collect(),
            sources: Default::default(),
            ambiguous: Default::default(),
            naming: Default::default(),
            pre: strs(&a["name_prefixes"]),
            samples: strs(&a["samples"]),
            win0,
            z,
        }
    }
    /// Every distinct CIGAR in the store; `reads/cigar_id` points here.
    pub fn cigars(&self) -> &[Vec<u32>] {
        &self.cig
    }
    pub fn cell(&self, w: usize, s: usize) -> (usize, usize) {
        (self.ptr.at(w * self.ns + s), self.ptr.at(w * self.ns + s + 1))
    }
    pub(crate) fn lens(&self, a: usize, b: usize) -> Vec<u16> {
        match self.rl {
            Some(l) => vec![l; b - a],
            None => self.z.u16s("reads/length", a, b),
        }
    }
    pub fn content_id(&self) -> &str {
        self.z.meta["attributes"]["seqzarr"]["integrity"]["content_id"].as_str().unwrap()
    }
    /// One read by row number: the second half of a `content_id:row` address.
    pub fn read(&self, row: usize) -> (usize, Vec<u8>) {
        let c = self.ptr.cell(row);
        let (w, s) = (c / self.ns, c % self.ns);
        (s, self.records(w, s).swap_remove(row - self.ptr.at(c)))
    }
    /// Positions, flags and distances to the later mate for reads a..b.
    pub fn place(&self, a: usize, b: usize) -> (Vec<i32>, Vec<u16>, Vec<u32>) {
        let z = &self.z;
        if a >= b {
            return Default::default();
        }
        if z.has("reads/flag") {
            z.warm(&[("reads/pos", a, b), ("reads/flag", a, b), ("reads/mate_fwd", a, b)]);
            return (z.i32s("reads/pos", a, b), z.u16s("reads/flag", a, b), z.u32s("reads/mate_fwd", a, b));
        }
        let c0 = self.ptr.cell(a);
        let c1 = self.ptr.edge(b);
        let (lo, hi) = (self.ptr.at(c0), self.ptr.at(c1));
        let cut = |p: Vec<i32>, f: Vec<u16>, m: Vec<u32>| {
            if lo == a && hi == b {
                (p, f, m)
            } else {
                (p[a - lo..b - lo].to_vec(), f[a - lo..b - lo].to_vec(), m[a - lo..b - lo].to_vec())
            }
        };
        if z.has("index/fragment_ptr") {
            z.warm(&["index/fragment_ptr", "index/single_ptr", "index/order_ptr"].map(|n| (n, c0, c1 + 1)));
            let ptr = |n: &str| {
                z.u64s(&format!("index/{n}_ptr"), c0, c1 + 1).into_iter().map(|x| x as usize).collect::<Vec<_>>()
            };
            let ((f, s), o) = rayon::join(|| (ptr("fragment"), ptr("single")), || ptr("order"));
            let e = |v: &Vec<usize>| (v[0], *v.last().unwrap());
            let ((f0, f1), (s0, s1), (o0, o1)) = (e(&f), e(&s), e(&o));
            z.warm(&[
                ("fragments/start", f0, f1),
                ("fragments/insert", f0, f1),
                ("fragments/second_first", f0, f1),
                ("singles/pos", s0, s1),
                ("singles/flag", s0, s1),
                ("singles/mate_fwd", s0, s1),
                ("order/row", o0, o1),
                ("order/shift", o0, o1),
            ]);
            let p = Place {
                start: z.i32s("fragments/start", f0, f1),
                insert: z.u16s("fragments/insert", f0, f1),
                second: z.read("fragments/second_first", f0, f1),
                pos: z.i32s("singles/pos", s0, s1),
                flag: z.u16s("singles/flag", s0, s1),
                mate: z.u32s("singles/mate_fwd", s0, s1),
                row: z.u32s("order/row", o0, o1),
                shift: z.u16s("order/shift", o0, o1).into_iter().map(|x| x as i16).collect(),
            };
            let one =
                |k: usize| unplace(&p, [f[k] - f0..f[k + 1] - f0, s[k] - s0..s[k + 1] - s0, o[k] - o0..o[k + 1] - o0]);
            let n = c1 - c0;
            let r: Vec<_> = if n > 4 {
                (0..n).into_par_iter().with_min_len(4).map(one).collect()
            } else {
                (0..n).map(one).collect()
            };
            let (mut x, mut y, mut w) =
                (Vec::with_capacity(hi - lo), Vec::with_capacity(hi - lo), Vec::with_capacity(hi - lo));
            for (a, b, c) in r {
                x.extend(a);
                y.extend(b);
                w.extend(c)
            }
            return cut(x, y, w);
        }
        let e = lo / RC * RC;
        let code = z.read("reads/pair_code", e, hi);
        let pos = z.i32s("reads/pos", lo, hi);
        let odd = |c: &[u8]| c.iter().filter(|&&x| x == 255).count();
        let x0 = z.u64s("index/pair_ptr", e / RC, e / RC + 1)[0] as usize + odd(&code[..lo - e]);
        let code = &code[lo - e..];
        let nx = odd(code);
        let (xf, xm) = (z.u16s("pairs/flag", x0, x0 + nx), z.u32s("pairs/mate_fwd", x0, x0 + nx));
        let mut it = xf.into_iter().zip(xm);
        let (mut f, mut m) = (Vec::with_capacity(hi - lo), Vec::with_capacity(hi - lo));
        for c in c0..c1 {
            let (x, y) = (self.ptr.at(c) - lo, self.ptr.at(c + 1) - lo);
            unpair(&pos[x..y], &code[x..y], &mut it, self.dist, &mut f, &mut m)
        }
        cut(pos, f, m)
    }
    /// Values of a tag column that is stored only where it cannot be recomputed. `skip` is the bit that says "recomputed".
    fn sparse(&self, name: &str, tag: &str, skip: u8, a: usize, b: usize) -> Vec<Option<u32>> {
        let z = &self.z;
        let e = a / RC * RC;
        let on = self.tagged(tag, skip, e, b);
        let k = a - e;
        let v0 = z.u64s(&format!("{name}_at"), a / RC, a / RC + 1)[0] as usize + on[..k].iter().filter(|&&x| x).count();
        let n = on[k..].iter().filter(|&&x| x).count();
        let mut v = z.u32s(name, v0, v0 + n).into_iter();
        on[k..].iter().map(|&x| if x { v.next() } else { None }).collect()
    }
    fn lits(&self, cid: u32, len: u16, placed: bool) -> usize {
        let c = &self.cig[cid as usize];
        if !placed || c.is_empty() {
            len as usize
        } else {
            c.iter().filter(|&&x| matches!(x & 15, 1 | 4)).map(|&x| x as usize >> 4).sum()
        }
    }
    /// First round of what `span` reads, so that a store behind a link answers in few round trips.
    fn warm_span(&self, a: usize, b: usize) {
        if self.z.far.is_none() || a >= b {
            return;
        }
        let (e, c) = (a / RC * RC, a / RC);
        let mut w = vec![("reads/cigar_id", e, b), ("reads/length", e, b), ("index/lit_ptr", c, c + 1)];
        if self.graph {
            let (c0, c1) = (self.ptr.cell(a), self.ptr.edge(b));
            w.extend([("reads/n_extra", e, b), ("index/extra_ptr", c, c + 1), ("index/branch_ptr", c0, c1 + 1)])
        } else {
            w.extend([("reads/n_sub", e, b), ("index/sub_ptr", c, c + 1)])
        }
        if self.original {
            w.extend([("corrections/count", e, b), ("index/fix_ptr", c, c + 1)])
        }
        self.z.warm(&w)
    }
    /// The genome and the variable sites under reads that start at row `a`.
    fn warm_genome(&self, a: usize, pos: &[i32], cid: &[u32]) {
        let mut r = vec![];
        let mut c = self.ptr.cell(a);
        let mut i = 0;
        while i < pos.len() {
            while self.ptr.at(c + 1) <= a + i {
                c += 1
            }
            let n = (self.ptr.at(c + 1) - a).min(pos.len());
            let w = c / self.ns;
            if w + 1 < self.nw {
                let g = self.rf.start[self.win0.partition_point(|&x| x <= w) - 1];
                let end =
                    (i..n).map(|j| pos[j] as usize + ref_span(&self.cig[cid[j] as usize]) as usize).max().unwrap();
                r.push((g + pos[i].max(0) as usize, (g + end).min(self.rf.len())))
            }
            i = n
        }
        self.rf.warm(r.into_iter(), true)
    }
    /// Position of read `a` in a ragged column: coarse pointer at its chunk edge plus the counts since then.
    pub(crate) fn span(&self, a: usize, b: usize, pos: Vec<i32>) -> Span {
        let z = &self.z;
        let e = a / RC * RC;
        self.warm_span(a, b);
        let (count, list) = if self.graph { ("reads/n_extra", "extra") } else { ("reads/n_sub", "sub") };
        let ns = z.u16s(count, e, b);
        let cid = z.u32s("reads/cigar_id", e, b);
        let len = self.lens(e, b);
        let un = self.ptr.at((self.nw - 1) * self.ns);
        let k = a - e;
        let s0 = z.u64s(&format!("index/{list}_ptr"), a / RC, a / RC + 1)[0] as usize
            + ns[..k].iter().map(|&x| x as usize).sum::<usize>();
        let s1 = s0 + ns[k..].iter().map(|&x| x as usize).sum::<usize>();
        let lf = |r: std::ops::Range<usize>| -> usize { r.map(|i| self.lits(cid[i], len[i], e + i < un)).sum() };
        let l0 = z.u64s("index/lit_ptr", a / RC, a / RC + 1)[0] as usize + lf(0..k);
        let l1 = l0 + lf(k..b - e);
        if z.far.is_some() {
            let (off, base) = (format!("{list}/off"), format!("{list}/base"));
            std::thread::scope(|t| {
                t.spawn(|| z.warm(&[(&off, s0, s1), (&base, s0, s1), ("lit/base", l0, l1)]));
                self.warm_genome(a, &pos, &cid[k..])
            })
        }
        let (nfix, foff, fbase, fqual) = if self.original && z.has("corrections/count") {
            let n = z.u16s("corrections/count", e, b);
            let f0 = z.u64s("index/fix_ptr", a / RC, a / RC + 1)[0] as usize
                + n[..k].iter().map(|&x| x as usize).sum::<usize>();
            let f1 = f0 + n[k..].iter().map(|&x| x as usize).sum::<usize>();
            (
                n[k..].to_vec(),
                z.u16s("corrections/off", f0, f1),
                z.read("corrections/base", f0, f1),
                z.read("corrections/qual", f0, f1),
            )
        } else {
            (vec![0; b - a], vec![], vec![], vec![])
        };
        Span {
            nfix,
            foff,
            fbase,
            fqual,
            pos,
            off: z.u16s(&format!("{list}/off"), s0, s1),
            base: z.read(&format!("{list}/base"), s0, s1),
            branch: if self.graph && a < b {
                let c0 = self.ptr.cell(a);
                let c1 = self.ptr.edge(b);
                let p = z.u64s("index/branch_ptr", c0, c1 + 1);
                let from = p[0] as usize + self.branches(self.ptr.at(c0), a);
                z.read("branch/allele", from, *p.last().unwrap() as usize)
            } else {
                vec![]
            },
            lit: z.read("lit/base", l0, l1),
            nsub: ns[k..].to_vec(),
            cid: cid[k..].to_vec(),
            len: len[k..].to_vec(),
        }
    }
    /// How many branch entries reads lo..a of one cell take.
    fn branches(&self, lo: usize, a: usize) -> usize {
        let tid = self.contig(lo);
        if lo >= a || tid < 0 {
            return 0;
        }
        let end = self.rf.start[tid as usize + 1];
        let (pos, cid) = (self.place(lo, a).0, self.z.u32s("reads/cigar_id", lo, a));
        let mut n = 0;
        for (&p, &c) in pos.iter().zip(&cid) {
            let mut rp = self.rf.start[tid as usize] + p as usize;
            for &x in &self.cig[c as usize] {
                let m = (x >> 4) as usize;
                match x & 15 {
                    0 | 7 | 8 => {
                        self.rf.sites.each(rp, (rp + m).min(end), |_, _| n += 1);
                        rp += m
                    }
                    2 | 3 => rp += m,
                    _ => {}
                }
            }
        }
        n
    }
    pub(crate) fn contig(&self, a: usize) -> i32 {
        let c = self.ptr.cell(a);
        let w = c / self.ns;
        if w == self.nw - 1 {
            -1
        } else {
            (self.win0.partition_point(|&x| x <= w) - 1) as i32
        }
    }
    /// `contig` for many reads in order: the index is searched only when a cell ends.
    fn contigs(&self) -> impl FnMut(usize) -> i32 + '_ {
        let (mut from, mut to, mut t) = (0, 0, -1);
        move |a| {
            if a < from || a >= to {
                let c = self.ptr.cell(a);
                (from, to, t) = (self.ptr.at(c), self.ptr.at(c + 1), self.contig(a))
            }
            t
        }
    }
    /// Rebuild bases for reads a..b (codes 0..4, reference orientation). `f(i, bases)` per read.
    pub(crate) fn bases(&self, sp: &Span, a: usize, mut f: impl FnMut(usize, &[u8])) {
        let (mut si, mut li, mut fi, mut bi) = (0, 0, 0, 0);
        let mut sq = vec![];
        let mut ce = 0usize;
        let mut tid = -1;
        for i in 0..sp.pos.len() {
            while a + i >= ce {
                tid = self.contig(a + i);
                let c = self.ptr.cell(a + i) + 1;
                ce = self.ptr.at(c)
            }
            sq.clear();
            let c = &self.cig[sp.cid[i] as usize];
            if tid < 0 || c.is_empty() {
                sq.extend_from_slice(&sp.lit[li..li + sp.len[i] as usize]);
                li += sp.len[i] as usize
            } else {
                let mut rp = self.rf.start[tid as usize] + sp.pos[i] as usize;
                for &x in c {
                    let n = (x >> 4) as usize;
                    match x & 15 {
                        0 | 7 | 8 => {
                            let end = self.rf.start[tid as usize + 1];
                            self.rf.copy_common(rp, (rp + n).min(end), &mut sq);
                            if rp + n > end {
                                sq.resize(sq.len() + rp + n - end.max(rp), 4)
                            }
                            if self.graph {
                                let q0 = sq.len() - n;
                                self.rf.sites.each(rp, (rp + n).min(end), |p, alt| {
                                    if sp.branch[bi] == 1 {
                                        sq[q0 + p - rp] = alt
                                    }
                                    bi += 1
                                })
                            }
                            rp += n
                        }
                        1 | 4 => {
                            sq.extend_from_slice(&sp.lit[li..li + n]);
                            li += n
                        }
                        2 | 3 => rp += n,
                        _ => {}
                    }
                }
            }
            for _ in 0..sp.nsub[i] {
                sq[sp.off[si] as usize] = sp.base[si];
                si += 1
            }
            for _ in 0..sp.nfix[i] {
                sq[sp.foff[fi] as usize] = sp.fbase[fi];
                fi += 1
            }
            f(i, &sq)
        }
    }
    /// What good reads a..b of window w show, see `Joined::census`.
    pub(crate) fn census(&self, w: usize, a: usize, b: usize, add: &(dyn Fn(usize, u8, u32) + Sync)) {
        let (pos, flag, _) = self.place(a, b);
        let (mapq, qual) = (self.z.read("reads/mapq", a, b), self.z.read("reads/qual", a, b));
        let l = self.cycles();
        let sp = self.span(a, b, pos);
        let t = self.win0.partition_point(|&x| x <= w) - 1;
        let (g0, end) = (self.rf.start[t], self.rf.start[t + 1]);
        let from = g0 + (w - self.win0[t]) * self.window;
        // reads that start and end at each position
        let mut edge: Vec<i32> = vec![];
        let mut other: Vec<(usize, u8)> = vec![];
        let mut k = 0;
        for i in 0..sp.pos.len() {
            let subs = k..k + sp.nsub[i] as usize;
            k = subs.end;
            if flag[i] & 0xF04 != 0 || mapq[i] < 20 {
                continue;
            }
            let (mut g, mut q, mut s) = (g0 + sp.pos[i] as usize, 0, subs.start);
            for &x in &self.cig[sp.cid[i] as usize] {
                let n = (x >> 4) as usize;
                match x & 15 {
                    0 | 7 | 8 => {
                        let n1 = n.min(end.saturating_sub(g));
                        if edge.len() < g + n1 + 1 - from {
                            edge.resize(g + n1 + 1 - from, 0)
                        }
                        edge[g - from] += 1;
                        edge[g + n1 - from] -= 1;
                        while s < subs.end && (sp.off[s] as usize) < q + n {
                            let at = sp.off[s] as usize;
                            if at >= q && at - q < n1 {
                                // qualities are in sequencing order
                                let i = i * l + if flag[i] & 16 != 0 { sp.len[i] as usize - 1 - at } else { at };
                                other.push((g + at - q, if qual[i] >= 20 { sp.base[s] } else { 4 }))
                            }
                            s += 1
                        }
                        g += n;
                        q += n
                    }
                    1 | 4 => q += n,
                    2 | 3 => g += n,
                    _ => {}
                }
            }
        }
        let mut common = vec![];
        self.rf.copy_common(from, (from + edge.len()).min(end), &mut common);
        let mut n = 0;
        for (i, &c) in common.iter().enumerate() {
            n += edge[i];
            if n > 0 && c < 4 {
                add(from + i, c, n as u32)
            }
        }
        for (g, x) in other {
            if common[g - from] < 4 {
                add(g, common[g - from], u32::MAX)
            }
            if x < 4 {
                add(g, x, 1)
            }
        }
    }
    /// Genome position (0-based, within the contig) of every base in sequencing order; -1 for clipped and inserted bases.
    pub fn ref_positions(&self, a: usize, b: usize, l: usize) -> Vec<i32> {
        let mut o = vec![-1i32; (b - a) * l];
        let step = RC * 4;
        let first = ((a / step + 1) * step - a).min(b - a);
        let (head, rest) = o.split_at_mut(first * l);
        let mut parts = vec![(a, head)];
        parts.extend(rest.chunks_mut(step * l).enumerate().map(|(i, c)| (a + first + i * step, c)));
        parts.into_par_iter().for_each(|(a, o)| {
            let b = a + o.len() / l;
            let ((pos, flag, _), len) = (self.place(a, b), self.lens(a, b));
            let cid = self.z.u32s("reads/cigar_id", a, b);
            for (i, row) in o.chunks_mut(l).enumerate() {
                if pos[i] < 0 || flag[i] & 4 != 0 {
                    continue;
                }
                let row = &mut row[..len[i] as usize];
                let (mut g, mut q) = (pos[i], 0);
                for &x in &self.cig[cid[i] as usize] {
                    let n = (x >> 4) as usize;
                    match x & 15 {
                        0 | 7 | 8 => {
                            for (k, r) in row[q..q + n].iter_mut().enumerate() {
                                *r = g + k as i32
                            }
                            g += n as i32;
                            q += n
                        }
                        1 | 4 => q += n,
                        2 | 3 => g += n as i32,
                        _ => {}
                    }
                }
                if flag[i] & 16 != 0 {
                    row.reverse()
                }
            }
        });
        o
    }
    /// Virtual [read, cycle] base matrix in sequencing order, 255-padded: what xarray shows as `seq`.
    pub fn seq_matrix(&self, a: usize, b: usize, l: usize) -> Vec<u8> {
        let mut o = vec![255u8; (b - a) * l];
        // cut at chunk edges, so that no chunk is decoded twice
        let step = RC * 4;
        if b - a <= step || rayon::current_num_threads() == 1 {
            self.fill_bases(a, b, l, &mut o);
            return o;
        }
        let first = ((a / step + 1) * step - a).min(b - a);
        let (head, rest) = o.split_at_mut(first * l);
        let mut parts = vec![(a, head)];
        parts.extend(rest.chunks_mut(step * l).enumerate().map(|(i, c)| (a + first + i * step, c)));
        parts.into_par_iter().for_each(|(a, o)| self.fill_bases(a, a + o.len() / l, l, o));
        o
    }
    fn fill_bases(&self, a: usize, b: usize, l: usize, o: &mut [u8]) {
        let (p, fl, _) = std::thread::scope(|t| {
            if self.z.far.is_some() {
                t.spawn(|| self.warm_span(a, b));
            }
            self.place(a, b)
        });
        let sp = self.span(a, b, p);
        self.bases(&sp, a, |i, s| {
            let r = &mut o[i * l..i * l + s.len()];
            if fl[i] & 16 != 0 {
                for (x, &y) in r.iter_mut().zip(s.iter().rev()) {
                    *x = if y < 4 { 3 - y } else { 4 }
                }
            } else {
                r.copy_from_slice(s)
            }
        })
    }
    /// Integer tag as a plain column, recomputing the values that were not stored. i32::MIN = tag absent.
    pub fn int_tag(&self, name: &str, a: usize, b: usize) -> Vec<i32> {
        let z = &self.z;
        let p = format!("tags/{name}");
        let bit = tag_bit(name.as_bytes());
        let mut o = if z.has(&p) {
            z.i32s(&p, a, b)
        } else if z.has(&format!("{p}_values")) {
            self.sparse(&format!("{p}_values"), name, bit, a, b)
                .into_iter()
                .map(|x| x.map_or(i32::MIN, |x| x as i32))
                .collect()
        } else {
            vec![i32::MIN; b - a]
        };
        let der = z.read("reads/derived", a, b);
        match name {
            "AS" => {
                let sp = self.span(a, b, self.place(a, b).0);
                let mut v = vec![];
                let mut contig = self.contigs();
                self.bases(&sp, a, |i, s| {
                    if der[i] & D_AS != 0 {
                        v.push((i, score(&*self.rf, contig(a + i), sp.pos[i], &self.cig[sp.cid[i] as usize], s) as i32))
                    }
                });
                for (i, x) in v {
                    o[i] = x
                }
            }
            "NM" => {
                let fixed = if !self.original && z.has("corrections/count") {
                    z.u16s("corrections/count", a, b)
                } else {
                    vec![0; b - a]
                };
                let sp = self.span(a, b, self.place(a, b).0);
                let mut v = vec![];
                let mut contig = self.contigs();
                self.bases(&sp, a, |i, s| {
                    if der[i] & D_NM != 0 || fixed[i] > 0 && o[i] != i32::MIN {
                        let c = &self.cig[sp.cid[i] as usize];
                        v.push((i, md_nm(&*self.rf, contig(a + i), sp.pos[i], c, s).1 as i32))
                    }
                });
                for (i, x) in v {
                    o[i] = x
                }
            }
            "MQ" => {
                let c0 = self.ptr.cell(a);
                let c1 = self.ptr.edge(b);
                let (lo, hi) = (self.ptr.at(c0), self.ptr.at(c1));
                let mf = self.place(lo, hi).2;
                let mq = z.read("reads/mapq", lo, hi);
                let mut mate = vec![usize::MAX; hi - lo];
                for (i, &m) in mf.iter().enumerate() {
                    if m > 0 {
                        mate[i] = i + m as usize;
                        mate[i + m as usize] = i
                    }
                }
                for i in a..b {
                    if der[i - a] & D_MQ != 0 {
                        o[i - a] = mq[mate[i - lo]] as i32
                    }
                }
            }
            _ => {}
        }
        o
    }
    /// Bases of reads a..b that stand for several possible ones, other than N, in order: read, offset in reference
    /// orientation, and one bit for each of A, C, G and T. In the bases themselves they are 4, like N.
    pub fn ambiguous(&self, a: usize, b: usize) -> Vec<(usize, u16, u8)> {
        let z = &self.z;
        if !z.has("ambiguous/read") || a >= b {
            return vec![];
        }
        let rows = self.ambiguous.get_or_init(|| {
            let r = z.read_alone("ambiguous/read", 0, z.rows("ambiguous/read"));
            r.chunks_exact(8).map(|x| u64::from_le_bytes(x.try_into().unwrap())).collect()
        });
        let (i, j) = (rows.partition_point(|&r| r < a as u64), rows.partition_point(|&r| r < b as u64));
        let (at, code) = (z.u16s("ambiguous/offset", i, j), z.read("ambiguous/code", i, j));
        rows[i..j].iter().zip(at).zip(code).map(|((&r, k), c)| (r as usize, k, c)).collect()
    }
    /// Exact BAM records of one (window, sample) cell.
    pub fn records(&self, w: usize, s: usize) -> Vec<Vec<u8>> {
        self.window_records(w, s, s + 1).pop().unwrap()
    }
    /// Exact BAM records of samples s0..s1 in one window, decoded together.
    pub fn window_records(&self, w: usize, s0: usize, s1: usize) -> Vec<Vec<Vec<u8>>> {
        let cut: Vec<usize> = (s0..=s1).map(|s| self.ptr.at(w * self.ns + s)).collect();
        let mut r = self.rows(w, cut[0], *cut.last().unwrap()).into_iter();
        cut.windows(2).map(|c| r.by_ref().take(c[1] - c[0]).collect()).collect()
    }
    pub(crate) fn rows(&self, w: usize, a: usize, b: usize) -> Vec<Vec<u8>> {
        if a == b {
            return vec![];
        }
        let z = &self.z;
        let n = b - a;
        let e = a / RC * RC;
        let k = a - e;
        let tid = if w == self.nw - 1 { -1 } else { (self.win0.partition_point(|&x| x <= w) - 1) as i32 };
        z.warm(&[
            ("reads/mapq", a, b),
            ("reads/tag_set", e, b),
            ("reads/derived", e, b),
            ("reads/qual", a, b),
            ("corrections/count", a, b),
            ("index/template_ptr", e / RC, e / RC + 1),
            ("index/mate_ptr", e / RC, e / RC + 1),
        ]);
        let mapq = z.read("reads/mapq", a, b);
        let set = z.u16s("reads/tag_set", a, b);
        let der = z.read("reads/derived", e, b);
        let ec = self.ptr.cell(e);
        let cs = self.ptr.at(ec);
        let (pall, fl, mall) = self.place(cs, b);
        let fl = &fl[a - cs..];
        let sp = self.span(a, b, pall[a - cs..].to_vec());
        let nfix =
            if !self.original && z.has("corrections/count") { z.u16s("corrections/count", a, b) } else { vec![0; n] };
        let mf = &mall[e - cs..];
        let l = z.arr("reads/qual")["shape"][1].as_u64().unwrap() as usize;
        let qual = z.read("reads/qual", a, b);
        // templates start at every read that is not the later mate of a pair
        let mut back = vec![0u32; mf.len()];
        for i in 0..mf.len() {
            if mf[i] > 0 && i + (mf[i] as usize) < mf.len() {
                back[i + mf[i] as usize] = mf[i]
            }
        }
        for (i, &m) in mall[..e - cs].iter().enumerate() {
            let t = cs + i + m as usize;
            if m > 0 && t >= e && t < b {
                back[t - e] = m
            }
        } // a cell may begin before chunk edge e
        let t0 = z.u64s("index/template_ptr", e / RC, e / RC + 1)[0] as usize
            + back[..k].iter().filter(|&&x| x == 0).count();
        let nt = back[k..].iter().filter(|&&x| x == 0).count();
        let m0 = z.u64s("index/mate_ptr", e / RC, e / RC + 1)[0] as usize
            + der[..k].iter().filter(|&&d| d & D_MATE == 0).count();
        let nm = der[k..].iter().filter(|&&d| d & D_MATE == 0).count();
        let (mc, mp, ml) =
            (z.i32s("mate/contig", m0, m0 + nm), z.i32s("mate/pos", m0, m0 + nm), z.i32s("mate/tlen", m0, m0 + nm));
        let nmz = z.has("templates/name_len");
        // run, lane and read group of each fragment
        let from = z.has("headers/sources").then(|| self.sources.get_or_init(|| source_table(z)));
        let source = if z.has("templates/source") { z.u16s("templates/source", t0, t0 + nt) } else { vec![0; nt] };
        let (run, lane) = if from.is_some() {
            (vec![], vec![])
        } else {
            (z.u16s("templates/run_id", t0, t0 + nt), z.read("templates/lane", t0, t0 + nt))
        };
        let naming = self.naming.get_or_init(|| Naming::open(z)).as_ref();
        let columns = naming.map(|m| m.read(z, t0, t0 + nt));
        let primers = naming.is_some_and(|m| m.by_genome());
        if primers {
            self.warm_genome(a, &sp.pos, &sp.cid)
        }
        let (tile, tx, ty) = if nmz && naming.is_none() {
            (
                z.u16s("templates/tile", t0, t0 + nt),
                z.u32s("templates/x", t0, t0 + nt),
                z.u32s("templates/y", t0, t0 + nt),
            )
        } else {
            (vec![], vec![], vec![])
        };
        let (nl, nb) = if z.has("templates/name_bytes") {
            let tc = z.u64s("index/template_ptr", e / RC, e / RC + 1)[0] as usize;
            let ln = z.u16s("templates/name_len", tc, t0 + nt);
            let k0 = t0 - tc;
            let s0 = z.u64s("index/name_ptr", e / RC, e / RC + 1)[0] as usize
                + ln[..k0].iter().map(|&x| x as usize).sum::<usize>();
            let s1 = s0 + ln[k0..].iter().map(|&x| x as usize).sum::<usize>();
            (ln[k0..].to_vec(), z.read("templates/name_bytes", s0, s1))
        } else {
            (vec![0; nt], vec![])
        };
        let mut nbi = 0;
        let mfr = if nmz || nm == 0 { vec![] } else { z.u64s("mate/fragment", m0, m0 + nm) };
        let mut mfi = 0;
        let mut names: Vec<Vec<u8>> = vec![];
        let mut groups: Vec<Option<&[u8]>> = Vec::with_capacity(n);
        let mut ti = 0;
        let mut cell = self.ptr.cell(a);
        for i in 0..n {
            while self.ptr.at(cell + 1) <= a + i {
                cell += 1
            }
            let sample = cell % self.ns;
            let bk = back[k + i] as usize;
            let fr = if !nmz && der[k + i] & D_MATE == 0 {
                mfi += 1;
                Some(mfr[mfi - 1] as usize)
            } else {
                None
            };
            let of = if bk > 0 { None } else { Some(from.map(|f| &f[sample][source[ti] as usize])) };
            groups.push(match of {
                None => groups[i - bk],
                Some(Some(x)) => x.2.as_deref(),
                Some(None) => Some(&self.rgs[sample]),
            });
            names.push(if bk > 0 {
                names[i - bk].clone()
            } else {
                let t = ti;
                ti += 1;
                let (run, lane) = of.unwrap().map_or_else(|| (run[t], lane[t]), |x| (x.0, x.1));
                if !nmz {
                    let id = fr.unwrap_or(t0 + t);
                    if run == u16::MAX {
                        format!("{id}").into_bytes()
                    } else {
                        format!("{}:{}:{}", self.pre[run as usize], lane, id).into_bytes()
                    }
                } else if let (Some(m), Some(c)) = (naming, &columns) {
                    let near = |i: usize| before(&*self.rf, tid, sp.pos[i], &self.cig[sp.cid[i] as usize], fl[i]);
                    let next = mf[k + i] as usize;
                    let from =
                        if primers { both(near(i), fl[i], if next > 0 { near(i + next) } else { 0 }) } else { [0; 2] };
                    let n = nl[t] as usize;
                    nbi += n;
                    let run = (run != u16::MAX).then(|| (&self.pre[run as usize][..], run as usize, lane));
                    m.name(c, t, sample, run, from, &nb[nbi - n..nbi])
                } else if run == u16::MAX {
                    let n = nl[t] as usize;
                    nbi += n;
                    nb[nbi - n..nbi].to_vec()
                } else {
                    // up to version 0.4 nothing followed the usual fields
                    let n = nl[t] as usize;
                    nbi += n;
                    let mut o =
                        format!("{}:{}:{}:{}:{}", self.pre[run as usize], lane, tile[t], tx[t], ty[t]).into_bytes();
                    o.extend(&nb[nbi - n..nbi]);
                    o
                }
            })
        }
        let mut ic: HashMap<String, Vec<i32>> = HashMap::new();
        let mut rc: HashMap<String, (Vec<u32>, Vec<u8>, usize)> = HashMap::new();
        let used: std::collections::HashSet<u16> = set.iter().copied().collect();
        for u in used {
            for t in self.sets[u as usize].chunks(3) {
                let nm = String::from_utf8_lossy(&t[..2]).to_string();
                let p = format!("tags/{nm}");
                let bit = tag_bit(nm.as_bytes());
                if z.has(&p) || z.has(&format!("{p}_values")) {
                    ic.entry(nm.clone()).or_insert_with(|| {
                        if z.has(&p) {
                            z.i32s(&p, a, b)
                        } else {
                            self.sparse(&format!("{p}_values"), &nm, bit, a, b)
                                .into_iter()
                                .map(|x| x.map_or(i32::MIN, |x| x as i32))
                                .collect()
                        }
                    });
                } else if ["_bytes", "_at"].iter().any(|x| z.has(&format!("{p}{x}")))
                    || z.has(&format!("dict/tag_{nm}"))
                {
                    rc.entry(nm.clone()).or_insert_with(|| {
                        let (len, text) = self.texts(&nm, bit, a, b);
                        (len, text, 0)
                    });
                }
            }
        }
        // a corrected read can turn X into =, which its mate's MC tag repeats
        let mut ops: HashMap<usize, Vec<u32>> = HashMap::new();
        if self.eqx && nfix.iter().any(|&x| x > 0) {
            self.bases(&sp, a, |i, sq| {
                let c = &self.cig[sp.cid[i] as usize];
                if nfix[i] > 0 && c.iter().any(|&x| matches!(x & 15, 7 | 8)) {
                    ops.insert(i, renew_ops(&*self.rf, tid, sp.pos[i], c, sq));
                }
            })
        }
        let cg_of = |i: usize| -> &Vec<u32> { ops.get(&i).unwrap_or(&self.cig[sp.cid[i] as usize]) };
        let mut mi = 0;
        let mut fi = 0;
        let mut unsure = self.ambiguous(a, b).into_iter().peekable();
        let mut out = Vec::with_capacity(n);
        self.bases(&sp, a, |i, sq| {
            let d = der[k + i];
            let cg = cg_of(i);
            let j = if mf[k + i] > 0 {
                Some(i + mf[k + i] as usize)
            } else if back[k + i] > 0 {
                Some(i - back[k + i] as usize)
            } else {
                None
            };
            let (mt, mpos, tl) = if d & D_MATE != 0 {
                let j = j.unwrap();
                (
                    tid,
                    sp.pos[j],
                    if fl[i] & 12 != 0 { 0 } else { tlen(sp.pos[i], cg, sp.pos[j], cg_of(j), fl[i] & 64 != 0) },
                )
            } else {
                mi += 1;
                (mc[mi - 1], mp[mi - 1], ml[mi - 1])
            };
            let ln = sp.len[i] as usize;
            let mut q = qual[i * l..i * l + ln].to_vec();
            if d & D_NOQ != 0 {
                q = vec![255; ln]
            } else if fl[i] & 16 != 0 {
                q.reverse()
            }
            for _ in 0..sp.nfix[i] {
                q[sp.foff[fi] as usize] = sp.fqual[fi];
                fi += 1
            }
            let mut tg = vec![];
            let mut mdnm = None;
            for t in self.sets[set[i] as usize].chunks(3) {
                let nm = String::from_utf8_lossy(&t[..2]).to_string();
                tg.extend(t);
                let mut int = |v: i64| match t[2] {
                    b'c' | b'C' | b'A' => tg.push(v as u8),
                    b's' | b'S' => tg.extend((v as u16).to_le_bytes()),
                    _ => tg.extend((v as u32).to_le_bytes()),
                };
                match &nm[..] {
                    "MD" if t[2] == b'Z' && (d & D_MD != 0 || nfix[i] > 0) => {
                        let x = mdnm.get_or_insert_with(|| md_nm(&*self.rf, tid, sp.pos[i], cg, sq));
                        tg.extend(&x.0);
                        tg.push(0)
                    }
                    "NM" if isint(t[2]) && (d & D_NM != 0 || nfix[i] > 0) => {
                        let x = mdnm.get_or_insert_with(|| md_nm(&*self.rf, tid, sp.pos[i], cg, sq));
                        int(x.1 as i64)
                    }
                    "MC" if d & D_MC != 0 => {
                        tg.extend(cigar_str(cg_of(j.unwrap())));
                        tg.push(0)
                    }
                    "RG" if d & D_RG != 0 => tg.extend(groups[i].unwrap()),
                    "AS" if d & D_AS != 0 => int(score(&*self.rf, tid, sp.pos[i], cg, sq)),
                    "MQ" if d & D_MQ != 0 => int(mapq[j.unwrap()] as i64),
                    _ => {
                        if let Some(v) = ic.get(&nm) {
                            int(v[i] as i64)
                        } else {
                            let e = rc.get_mut(&nm).unwrap();
                            let n = e.0[i] as usize;
                            tg.extend(&e.1[e.2..e.2 + n]);
                            e.2 += n
                        }
                    }
                }
            }
            if nfix[i] > 0 && !self.sets[set[i] as usize].chunks(3).any(|t| &t[..2] == b"ec") {
                tg.extend(b"ecS");
                tg.extend(nfix[i].to_le_bytes())
            } // marks the read as corrected, with the number of bases
            let mut nib: Vec<u8> = sq.iter().map(|&b| NIB[b as usize]).collect();
            while let Some((_, k, c)) = unsure.next_if(|x| x.0 == a + i) {
                // unless error correction has replaced it
                if sq[k as usize] == 4 {
                    nib[k as usize] = c
                }
            }
            out.push(build(tid, sp.pos[i], mapq[i], fl[i], mt, mpos, tl, &names[i], cg, &nib, &q, &tg))
        });
        out
    }
    pub fn header(&self, s: usize) -> (String, Vec<(String, u32)>) {
        let z = &self.z;
        let text = if z.has("headers/text") {
            let p = z.u64s("headers/ptr", s, s + 2);
            String::from_utf8(z.read("headers/text", p[0] as usize, p[1] as usize)).unwrap()
        } else {
            z.meta["attributes"]["seqzarr"]["headers"][s].as_str().unwrap().into()
        };
        (
            text,
            (0..self.rf.names.len())
                .map(|t| (self.rf.names[t].clone(), (self.rf.start[t + 1] - self.rf.start[t]) as u32))
                .collect(),
        )
    }
    /// Visit every record of samples s0..s1 in file order, a few windows at a time. `f(sample, records)`.
    pub fn each(&self, s0: usize, s1: usize, mut f: impl FnMut(usize, Vec<Vec<u8>>)) {
        let step = rayon::current_num_threads() * 2;
        let last = self.nw - 1;
        for w in (0..last).step_by(step) {
            let r: Vec<_> = (w..(w + step).min(last)).into_par_iter().map(|w| self.window_records(w, s0, s1)).collect();
            for x in r {
                for (i, v) in x.into_iter().enumerate() {
                    f(s0 + i, v)
                }
            }
        }
        // there can be many reads without a position, so they are not all in memory at once
        const PIECE: usize = 1 << 18;
        let mut jobs: Vec<(usize, Rows)> = vec![];
        for s in s0..s1 {
            let (mut a, b) = self.cell(last, s);
            if b - a > PIECE {
                let from = a;
                let mut open = 0;
                for (i, m) in self.place(a, b).2.into_iter().enumerate() {
                    if from + i >= a + PIECE && from + i > open {
                        jobs.push((s, (a, from + i)));
                        a = from + i
                    }
                    open = open.max(from + i + m as usize)
                }
            }
            jobs.push((s, (a, b)))
        }
        let mut n = 0;
        let batches = jobs.chunk_by(|x, _| {
            n += x.1 .1 - x.1 .0;
            let go = n < 4 * PIECE;
            n *= go as usize;
            go
        });
        for j in batches.collect::<Vec<_>>() {
            let r: Vec<_> = j.par_iter().map(|&(_, (a, b))| self.rows(last, a, b)).collect();
            j.iter().zip(r).for_each(|(j, r)| f(j.0, r))
        }
    }
    pub fn export(&self, s: usize) -> Bam {
        let (header, refs) = self.header(s);
        let mut recs = vec![];
        self.each(s, s + 1, |_, mut v| recs.append(&mut v));
        Bam { header, refs, recs }
    }
}

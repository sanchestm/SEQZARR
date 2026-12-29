//! Protein FASTA in a group of its own, `proteins/`. Same arrays, codecs, checksums and range reads as the reads; only the
//! alphabet differs. Stretches that occurred before are found with the syncmers of `map.rs` and stored as places in
//! `proteins/residue`, which plays the part the genome plays for reads. A copy never points to another copy, so one protein
//! needs only its own rows and the residues under them.
use crate::{
    append::{attach, spare},
    map::kmers,
    store::fasta_records,
    zarr::*,
};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

/// The 20 amino acids, then ambiguity codes, selenocysteine, pyrrolysine, stop and gap.
pub const LETTERS: &[u8; 28] = b"ACDEFGHIKLMNPQRSTVWYBZXUOJ*-";
pub const K: usize = 8;
pub const S: usize = 4;
/// Proteins per entry of the `*_ptr` arrays.
const BLOCK: usize = 256;
const NEW: usize = 10; // shortest first copy worth its place
const SLOTS: usize = 4;
/// Bytes per chunk of names and descriptions.
const TEXT: usize = 1 << 20;

pub fn code(b: u8) -> Option<u8> {
    LETTERS.iter().position(|&x| x == b.to_ascii_uppercase()).map(|x| x as u8)
}
#[inline(always)]
pub fn seeds(s: &[u8], mut f: impl FnMut(usize, u64)) {
    kmers::<5, 20, K, S, false>(s, |p, h, _| f(p, h))
}

/// Residues seen for the first time, with their syncmers.
pub struct Pool {
    pub seq: Vec<u8>,
    slot: Vec<u32>,
    shift: u32,
    done: usize,
}
/// `lit` new residues, then `len` residues from place `from` of the pool.
#[derive(Clone, Copy)]
pub struct Copy {
    lit: u32,
    len: u32,
    from: u32,
}
impl Pool {
    pub fn new(residues: usize) -> Self {
        let bits = (residues / 4).max(1024).next_power_of_two().trailing_zeros();
        Pool { seq: vec![], slot: vec![0; SLOTS << bits], shift: 64 - bits, done: 0 }
    }
    fn index(&mut self) {
        let (slot, shift, a) = (&mut self.slot, self.shift, self.done);
        seeds(&self.seq[a..], |p, h| {
            let b = (h >> shift) as usize * SLOTS;
            if let Some(x) = slot[b..b + SLOTS].iter_mut().find(|x| **x == 0) {
                *x = (a + p) as u32 + 1
            }
        });
        self.done = self.seq.len()
    }
    fn same(&self, s: &[u8], i: usize, r: usize) -> usize {
        s[i..].iter().zip(&self.seq[r..]).take_while(|(a, b)| a == b).count()
    }
    /// The next stretch on the same diagonal after a few differences: (differing or skipped residues, length).
    fn resume(&self, s: &[u8], i: usize, r: usize) -> Option<(usize, usize)> {
        (1..=16).find_map(|g| {
            if i + g >= s.len() || r + g >= self.seq.len() {
                return None;
            }
            let n = self.same(s, i + g, r + g);
            (n >= if g < 3 { 4 } else { 6 }).then_some((g, n))
        })
    }
    pub fn add(&mut self, s: &[u8], hits: &[(u32, u64)]) -> Vec<Copy> {
        let mut out = vec![];
        let mut at = 0;
        for &(i, h) in hits {
            let i = i as usize;
            if i < at {
                continue;
            }
            let b = (h >> self.shift) as usize * SLOTS;
            let mut best = (0, 0, 0, 0);
            for &x in self.slot[b..b + SLOTS].iter().take_while(|x| **x > 0) {
                let r = x as usize - 1;
                let n = self.same(s, i, r);
                if n < K {
                    continue; // another k-mer in the same bucket
                }
                let back = (1..=(i - at).min(r)).take_while(|&k| s[i - k] == self.seq[r - k]).count();
                // of several places, the one that goes on best over the next stretches
                let (mut e, mut sum) = (n, n + back);
                for _ in 0..8 {
                    let Some((g, m)) = self.resume(s, i + e, r + e) else { break };
                    e += g + m;
                    sum += m
                }
                if sum > best.0 {
                    best = (sum, i - back, n + back, r - back)
                }
            }
            let (_, mut p, mut n, mut r) = best;
            if n < NEW {
                continue;
            }
            loop {
                out.push(Copy { lit: (p - at) as u32, len: n as u32, from: r as u32 });
                self.seq.extend(&s[at..p]);
                at = p + n;
                let Some((g, m)) = self.resume(s, at, r + n) else { break };
                (p, r, n) = (at + g, r + n + g, m)
            }
        }
        self.seq.extend(&s[at..]);
        self.index();
        out
    }
}

/// Name, description, residues, and the case of the letters of one FASTA record.
struct Record {
    id: Vec<u8>,
    text: Vec<u8>,
    seq: Vec<u8>,
    /// Lengths of capital, small, capital, ... stretches up to the last small letter. Empty for most files.
    case: Vec<u32>,
    width: usize,
}
fn record(head: &[u8], body: &[u8]) -> Record {
    let head = head.strip_suffix(b"\r").unwrap_or(head);
    let k = head.iter().position(|b| b.is_ascii_whitespace()).unwrap_or(head.len());
    let (mut seq, mut case, mut small, mut from) = (Vec::with_capacity(body.len()), vec![], false, 0);
    for &b in body.iter().filter(|b| !b.is_ascii_whitespace()) {
        let Some(c) = code(b) else {
            panic!("{}: {:?} is not an amino acid", String::from_utf8_lossy(&head[..k]), b as char)
        };
        if b.is_ascii_lowercase() != small && b.is_ascii_alphabetic() {
            case.push((seq.len() - from) as u32);
            (small, from) = (!small, seq.len())
        }
        seq.push(c)
    }
    if small {
        case.push((seq.len() - from) as u32)
    }
    let width = body[1.min(body.len())..].iter().filter(|&&b| b != b'\r').position(|&b| b == b'\n').unwrap_or(0);
    Record { id: head[..k].into(), text: head[k..].into(), seq, case, width }
}

/// Stop now if this FASTA could not be added later.
pub fn check(fa: &Path) {
    fasta_records(fa, |head, body| drop(record(head, body)));
}
/// Add a protein FASTA to a finished store, or start a new store that holds only proteins. Returns the size of each array.
/// The proteins are a store of their own in the folder `proteins`, like a batch of appended samples. The root metadata comes
/// last and in one step, so the store stays as it was when this is interrupted.
pub fn add(store: &Path, fa: &Path, profile: Option<Profile>, map: bool) -> Vec<(String, usize)> {
    assert!(
        !crate::remote::is_link(&store.to_string_lossy()) && !store.is_file(),
        "{} is a link or a packed store, and proteins can be added only to a folder on this computer",
        store.display()
    );
    spare([fa], store);
    let recs = fasta_records(fa, record); // before anything on disk changes
    let (root, folder) = (store.join("zarr.json"), store.join("proteins"));
    if !root.exists() {
        let st = Store::create(store, Profile::Fast);
        st.finish(json!({"seqzarr":{"version":VERSION,"layout":"proteins","headers":[]}}))
    }
    let before = std::fs::read(&root).unwrap_or_else(|e| panic!("cannot open the store {}: {e}", store.display()));
    let z = Reader::open(store);
    assert!(
        z.meta["attributes"]["seqzarr"]["selection"].is_null(),
        "{} is a saved selection: add to the whole store",
        store.display()
    );
    assert!(!z.has("proteins"), "{} already holds proteins: choose another store", store.display());
    let like = || {
        let codec = z.arr("reads/qual")["codecs"][0]["configuration"]["codecs"].to_string();
        let own = codec == "null" || codec.contains("\"seqzarr.qualfast\"");
        if own {
            Profile::Fast
        } else if codec.contains("seqzarr.") {
            Profile::Archive
        } else {
            Profile::Open
        }
    };
    // a folder that the root does not know is left from an attempt that was interrupted
    for e in std::fs::read_dir(&folder).into_iter().flatten().flatten() {
        let n = e.file_name();
        let ours = n == "zarr.json" || ARRAYS.iter().any(|a| n == *a);
        assert!(ours, "{} is not part of the store: move it away first", e.path().display())
    }
    let _ = std::fs::remove_dir_all(&folder);
    let part = Part(folder);
    let mut st = Store::create(&part.0, profile.unwrap_or_else(like));
    let (sizes, about) = write(&mut st, recs, map);
    st.finish(json!({"seqzarr":about}));
    let meta = serde_json::from_slice(&std::fs::read(part.0.join("zarr.json")).unwrap()).unwrap();
    assert!(
        std::fs::read(&root).unwrap_or_default() == before,
        "{} was changed while the proteins were being prepared, so they were not added: add them again",
        store.display()
    );
    attach(&root, serde_json::from_slice(&before).unwrap(), "proteins", meta)
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", root.display()));
    std::mem::forget(part);
    sizes
}
/// The folder while it is being written. Removed again after an error.
struct Part(PathBuf);
impl Drop for Part {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}
const ARRAYS: [&str; 15] = [
    "residue",
    "length",
    "n_copy",
    "copy_after",
    "copy_length",
    "copy_step",
    "id",
    "description",
    "n_case",
    "case_length",
    "residue_ptr",
    "copy_ptr",
    "id_ptr",
    "description_ptr",
    "case_ptr",
];
fn write(st: &mut Store, recs: Vec<Record>, map: bool) -> (Vec<(String, usize)>, Value) {
    let width = recs.iter().map(|r| r.width).max().unwrap_or(0);
    let total: usize = recs.iter().map(|r| r.seq.len()).sum();
    assert!(total < 1 << 31, "up to 2.1 billion residues, this file has {total}");
    let mut pool = Pool::new(if map { total } else { 0 });
    let [mut len, mut n_copy, mut lit, mut clen, mut step, mut n_case, mut case]: [Vec<u32>; 7] = Default::default();
    let (mut id, mut text): (Vec<u8>, Vec<u8>) = (vec![], vec![]);
    let mut ptr: [Vec<u64>; 5] = Default::default();
    let mut first = 0;
    for part in recs.chunks(8192) {
        let hits: Vec<Vec<(u32, u64)>> = part
            .par_iter()
            .map(|r| {
                let mut v = vec![];
                if map {
                    seeds(&r.seq, |p, h| v.push((p as u32, h)))
                }
                v
            })
            .collect();
        for (r, hits) in part.iter().zip(&hits) {
            if len.len().is_multiple_of(BLOCK) {
                first = 0;
                for (p, n) in ptr.iter_mut().zip([pool.seq.len(), lit.len(), id.len(), text.len(), case.len()]) {
                    p.push(n as u64)
                }
            }
            let c = if map {
                pool.add(&r.seq, hits)
            } else {
                pool.seq.extend(&r.seq);
                vec![]
            };
            len.push(r.seq.len() as u32);
            n_copy.push(c.len() as u32);
            // where the same diagonal goes on; a protein often starts like the one before it
            let mut next = first;
            if let Some(c) = c.first() {
                first = c.from as i64 - c.lit as i64
            }
            for c in c {
                lit.push(c.lit);
                clen.push(c.len);
                next += c.lit as i64;
                let d = c.from as i64 - next;
                step.push((d << 1 ^ d >> 63) as u32);
                next = (c.from + c.len) as i64
            }
            n_case.push(r.case.len() as u32);
            case.extend(&r.case);
            id.extend(&r.id);
            id.push(b'\n');
            text.extend(&r.text);
            text.push(b'\n')
        }
    }
    for (p, n) in ptr.iter_mut().zip([pool.seq.len(), lit.len(), id.len(), text.len(), case.len()]) {
        p.push(n as u64)
    }
    let mut sizes = vec![];
    let mut put = |name: &str, dt: &str, d: &[u8], chunk: usize, dim: &str, about: &str| {
        if !d.is_empty() {
            assert!(ARRAYS.contains(&name));
            let kind = if chunk == TEXT { Kind::Text } else { Kind::Plain };
            let n = st.array(name, dt, d, None, chunk, kind, json!(0), &[dim], json!({"long_name":about}));
            sizes.push((format!("proteins/{name}"), n))
        }
    };
    let u32s = |v: &[u32]| v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>();
    put(
        "residue",
        "uint8",
        &pool.seq,
        1 << 16,
        "residue",
        "amino acids seen for the first time, numbered as in `letters`",
    );
    put("length", "uint32", &u32s(&len), 1 << 14, "protein", "number of amino acids");
    put("n_copy", "uint32", &u32s(&n_copy), 1 << 14, "protein", "stretches found in earlier proteins");
    put("copy_after", "uint32", &u32s(&lit), 1 << 14, "copy", "new amino acids before the stretch");
    put("copy_length", "uint32", &u32s(&clen), 1 << 14, "copy", "length of the stretch");
    put("copy_step", "uint32", &u32s(&step), 1 << 14, "copy", "its place in residue, from where the last one leads");
    put("id", "uint8", &id, TEXT, "id_byte", "names, one per line");
    put("description", "uint8", &text, TEXT, "text_byte", "rest of the header lines, one per line");
    if !case.is_empty() {
        put("n_case", "uint32", &u32s(&n_case), 1 << 14, "protein", "stretches of equal case");
        put("case_length", "uint32", &u32s(&case), 1 << 14, "case", "lengths of capital, small, capital, ... stretches")
    }
    for (n, p) in ["residue_ptr", "copy_ptr", "id_ptr", "description_ptr", "case_ptr"].iter().zip(&ptr) {
        if *n != "case_ptr" || !case.is_empty() {
            let d: Vec<u8> = p.iter().flat_map(|x| x.to_le_bytes()).collect();
            put(n, "uint64", &d, 1 << 14, "block", "where each block of proteins starts")
        }
    }
    let about = json!({"version":VERSION,"layout":"protein","proteins":len.len(),"letters":String::from_utf8_lossy(LETTERS),
        "block":BLOCK,"line_width":width,"headers":[]});
    (sizes, about)
}

pub struct Proteins {
    pub z: Reader,
    width: usize,
    case: bool,
}
/// Columns of some blocks.
struct Rows {
    len: Vec<u32>,
    n: Vec<u32>,
    lit: Vec<u32>,
    clen: Vec<u32>,
    step: Vec<u32>,
    n_case: Vec<u32>,
    case: Vec<u32>,
    at: usize,
}
/// Goes through the proteins of `Rows` in order.
struct Walk<'a> {
    r: &'a Rows,
    i: usize,
    copy: usize,
    case: usize,
    at: usize,
    first: i64,
}
impl<'a> Iterator for Walk<'a> {
    /// Pieces as (place in `residue`, length), and the case of the letters.
    type Item = (Vec<(usize, usize)>, &'a [u32]);
    fn next(&mut self) -> Option<Self::Item> {
        let r = self.r;
        let mut left = *r.len.get(self.i)? as usize;
        if self.i.is_multiple_of(BLOCK) {
            self.first = 0
        }
        let n = r.n[self.i] as usize;
        let mut o = Vec::with_capacity(2 * n + 1);
        let mut next = self.first;
        for k in self.copy..self.copy + n {
            let (l, m, s) = (r.lit[k] as usize, r.clen[k] as usize, r.step[k]);
            if l > 0 {
                o.push((self.at, l));
                self.at += l
            }
            let from = next + l as i64 + ((s >> 1) as i64 ^ -((s & 1) as i64));
            if k == self.copy {
                self.first = from - l as i64
            }
            o.push((from as usize, m));
            next = from + m as i64;
            left -= l + m
        }
        if left > 0 {
            o.push((self.at, left));
            self.at += left
        }
        self.copy += n;
        let c = self.case;
        self.case += r.n_case.get(self.i).map_or(0, |&n| n as usize);
        self.i += 1;
        Some((o, &r.case[c..self.case]))
    }
}
impl Rows {
    fn walk(&self) -> Walk<'_> {
        Walk { r: self, i: 0, copy: 0, case: 0, at: self.at, first: 0 }
    }
}
fn small_letters(s: &mut [u8], case: &[u32]) {
    let mut at = 0;
    for (k, &n) in case.iter().enumerate() {
        let n = n as usize;
        if k % 2 == 1 {
            s[at..at + n].make_ascii_lowercase()
        }
        at += n
    }
}
/// Sorted ranges of proteins, cut and grouped so that each group lies within 64 blocks and is read at once.
fn sections(ranges: &[(usize, usize)]) -> Vec<Vec<(usize, usize)>> {
    const SIZE: usize = 64 * BLOCK;
    let mut o: Vec<Vec<(usize, usize)>> = vec![];
    for &(mut a, b) in ranges {
        while a < b {
            let e = b.min((a / SIZE + 1) * SIZE);
            match o.last_mut() {
                Some(v) if v[0].0 / SIZE == a / SIZE => v.push((a, e)),
                _ => o.push(vec![(a, e)]),
            }
            a = e
        }
    }
    o
}
/// Lines of a text column.
fn lines(b: &[u8]) -> impl Iterator<Item = &[u8]> {
    b.split_inclusive(|&b| b == b'\n').map(|l| &l[..l.len() - 1])
}
impl Proteins {
    pub fn open(p: &Path) -> Self {
        Self::from_reader(&Reader::open(p))
    }
    pub fn from_reader(store: &Reader) -> Self {
        let z = store.proteins().expect("this store holds no proteins");
        let width = z.meta["attributes"]["seqzarr"]["line_width"].as_u64().unwrap() as usize;
        let case = z.has("n_case");
        Proteins { z, width, case }
    }
    pub fn len(&self) -> usize {
        self.z.rows("length")
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn ids(&self) -> Vec<String> {
        lines(&self.z.all("id")).map(|x| String::from_utf8_lossy(x).into()).collect()
    }
    fn blocks(&self) -> usize {
        self.len().div_ceil(BLOCK)
    }
    /// Columns of blocks b..e.
    fn rows(&self, b: usize, e: usize) -> Rows {
        let z = &self.z;
        let (a, n) = (b * BLOCK, (e * BLOCK).min(self.len()));
        let mut want = vec![("residue_ptr", b, b + 1), ("copy_ptr", b, e + 1), ("length", a, n), ("n_copy", a, n)];
        if self.case {
            want.extend([("case_ptr", b, e + 1), ("n_case", a, n)])
        }
        z.warm(&want);
        let span = |p: &str| {
            let c = z.u64s(p, b, e + 1);
            (c[0] as usize, c[e - b] as usize)
        };
        let (x, y) = span("copy_ptr");
        let (u, v) = if self.case { span("case_ptr") } else { (0, 0) };
        let mut want = vec![("copy_after", x, y), ("copy_length", x, y), ("copy_step", x, y)];
        if u < v {
            want.push(("case_length", u, v))
        }
        z.warm(&want);
        let get = |n: &str| if x < y { z.u32s(n, x, y) } else { vec![] };
        Rows {
            len: z.u32s("length", a, n),
            n: z.u32s("n_copy", a, n),
            lit: get("copy_after"),
            clen: get("copy_length"),
            step: get("copy_step"),
            n_case: if self.case { z.u32s("n_case", a, n) } else { vec![] },
            case: if u < v { z.u32s("case_length", u, v) } else { vec![] },
            at: z.u64s("residue_ptr", b, b + 1)[0] as usize,
        }
    }
    /// Sequences of the proteins in `ranges`, which are sorted and apart. Only the chunks under them are read.
    pub fn sequences(&self, ranges: &[(usize, usize)]) -> Vec<String> {
        type Piece = (Vec<(usize, usize)>, Vec<u32>);
        let found: Vec<Vec<Piece>> = sections(ranges)
            .par_iter()
            .map(|v| {
                let b = v[0].0 / BLOCK;
                let r = self.rows(b, v[v.len() - 1].1.div_ceil(BLOCK));
                let (mut w, mut i, mut o) = (r.walk(), b * BLOCK, vec![]);
                for &(a, e) in v {
                    w.by_ref().take(a - i).for_each(drop);
                    o.extend(w.by_ref().take(e - a).map(|(p, c)| (p, c.to_vec())));
                    i = e
                }
                o
            })
            .collect();
        const R: &str = "residue";
        if !self.z.has(R) {
            return found.iter().flatten().map(|_| String::new()).collect();
        }
        let (size, end) = (self.z.chunk_rows(R), self.z.rows(R));
        let mut need = vec![false; end.div_ceil(size)];
        for &(p, n) in found.iter().flatten().flat_map(|x| &x.0) {
            need[p / size..=(p + n - 1) / size].fill(true)
        }
        // runs of neighbouring chunks, a few dozen requests at a time
        let mut runs: Vec<(&str, usize, usize)> = vec![];
        for k in (0..need.len()).filter(|&k| need[k]) {
            match runs.last_mut() {
                Some(r) if r.2 == k * size => r.2 += size,
                _ => runs.push((R, k * size, (k + 1) * size)),
            }
        }
        runs.chunks(32).for_each(|r| self.z.warm(r));
        let chunk = |k: usize| self.z.read_alone(R, k * size, ((k + 1) * size).min(end));
        let have: Vec<Vec<u8>> = need.par_iter().enumerate().map(|(k, &y)| if y { chunk(k) } else { vec![] }).collect();
        found
            .par_iter()
            .flat_map_iter(|v| v)
            .map(|(pieces, case)| {
                let mut s = Vec::with_capacity(pieces.iter().map(|p| p.1).sum());
                for &(mut p, n) in pieces {
                    let to = p + n;
                    while p < to {
                        let e = to.min((p / size + 1) * size);
                        let d = &have[p / size][p % size..p % size + e - p];
                        s.extend(d.iter().map(|&x| LETTERS[x as usize]));
                        p = e
                    }
                }
                small_letters(&mut s, case);
                String::from_utf8(s).unwrap()
            })
            .collect()
    }
    /// Text after the name in the header lines of the proteins in `ranges`, without the space before it.
    pub fn descriptions(&self, ranges: &[(usize, usize)]) -> Vec<String> {
        let one = |v: &Vec<(usize, usize)>| -> Vec<String> {
            let (b, c) = (v[0].0 / BLOCK, v[v.len() - 1].1.div_ceil(BLOCK));
            let x = self.z.u64s("description_ptr", b, c + 1);
            let t = self.z.read("description", x[0] as usize, x[c - b] as usize);
            let l: Vec<&[u8]> = lines(&t).collect();
            let l = v.iter().flat_map(|&(a, e)| &l[a - b * BLOCK..e - b * BLOCK]);
            l.map(|x| String::from_utf8_lossy(x).trim_start().to_string()).collect()
        };
        sections(ranges).par_iter().flat_map(one).collect()
    }
    /// Run f(number, letters, output) on every protein, in parallel.
    fn each<T: Send>(&self, f: impl Fn(usize, &mut [u8], &[u32], &mut Vec<T>) + Sync) -> Vec<T> {
        let pool = if self.z.has("residue") { self.z.all("residue") } else { vec![] };
        let pool: Vec<u8> = pool.par_iter().with_min_len(1 << 16).map(|&x| LETTERS[x as usize]).collect();
        let nb = self.blocks();
        let v: Vec<Vec<T>> = (0..nb.div_ceil(64))
            .into_par_iter()
            .map(|g| {
                let b = g * 64;
                let (r, mut o, mut s) = (self.rows(b, (b + 64).min(nb)), vec![], vec![]);
                for (i, (pieces, case)) in r.walk().enumerate() {
                    s.clear();
                    pieces.iter().for_each(|&(p, n)| s.extend(&pool[p..p + n]));
                    f(b * BLOCK + i, &mut s, case, &mut o)
                }
                o
            })
            .collect();
        v.into_iter().flatten().collect()
    }
    /// Every place of an exact stretch of amino acids, in capital or small letters: (protein, offset).
    pub fn find(&self, q: &[u8]) -> Vec<(usize, usize)> {
        assert!(!q.is_empty(), "the peptide is empty");
        let q = q.to_ascii_uppercase();
        if let Some(b) = q.iter().find(|&&b| code(b).is_none()) {
            panic!("{:?} is not an amino acid", *b as char)
        }
        self.each(|i, s, _, o| {
            for (k, w) in s.windows(q.len()).enumerate() {
                if w[0] == q[0] && w == q {
                    o.push((i, k))
                }
            }
        })
    }
    /// The whole FASTA. Lines are as long as the longest one was.
    pub fn fasta(&self) -> Vec<u8> {
        let (id, text) = (self.z.all("id"), self.z.all("description"));
        let ids: Vec<&[u8]> = lines(&id).collect();
        let texts: Vec<&[u8]> = lines(&text).collect();
        self.each(|i, s, case, o: &mut Vec<u8>| {
            small_letters(s, case);
            o.push(b'>');
            o.extend(ids[i]);
            o.extend(texts[i]);
            o.push(b'\n');
            for l in s.chunks(self.width.max(1)) {
                o.extend(l);
                o.push(b'\n')
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rng(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x
    }
    /// Families of similar proteins, repeats, empty and tiny ones, and every letter come back exactly, in every profile.
    #[test]
    fn fasta_comes_back() {
        let mut x = 5u64;
        let mut fam: Vec<Vec<u8>> =
            (0..40).map(|i| (0..i * 23).map(|_| LETTERS[rng(&mut x) as usize % 20]).collect()).collect();
        fam.push(LETTERS.to_vec());
        let mut t = String::new();
        let mut want = vec![];
        for i in 0..3000 {
            let mut s = fam[rng(&mut x) as usize % fam.len()].clone();
            for _ in 0..rng(&mut x) % 12 {
                if s.len() > 30 {
                    let p = rng(&mut x) as usize % (s.len() - 20);
                    match rng(&mut x) % 4 {
                        0 => drop(s.drain(p..p + 7)),
                        1 => s.extend_from_within(p..),
                        _ => s[p] = LETTERS[rng(&mut x) as usize % 28],
                    }
                }
            }
            s.truncate(3000);
            if i % 5 == 0 && s.len() > 50 {
                let p = rng(&mut x) as usize % (s.len() - 20);
                s[p..p + 20].make_ascii_lowercase();
                s[..i % 4].make_ascii_lowercase()
            }
            t += &format!(">p{i}{}\n", if i % 3 == 0 { "" } else { " some  protein [Rattus norvegicus]" });
            for l in s.chunks(60) {
                t += std::str::from_utf8(l).unwrap();
                t += "\n"
            }
            want.push(String::from_utf8(s).unwrap())
        }
        let d = std::env::temp_dir().join(format!("seqzarr-proteins-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("p.fa"), &t).unwrap();
        for (k, profile) in [Profile::Open, Profile::Fast, Profile::Archive].into_iter().enumerate() {
            for map in [false, true] {
                let out = d.join(format!("{k}{map}.zarr"));
                add(&out, &d.join("p.fa"), Some(profile), map);
                let p = Proteins::open(&out);
                assert!(p.fasta() == t.as_bytes(), "{profile:?} {map}");
                assert_eq!(p.sequences(&[(0, 3000)]), want);
                for r in [vec![], vec![(0, 0)], vec![(2999, 3000)], vec![(3, 4), (255, 257), (511, 1300), (2900, 2901)]]
                {
                    let v: Vec<String> = r.iter().flat_map(|&(a, b)| want[a..b].to_vec()).collect();
                    assert_eq!(p.sequences(&r), v)
                }
                assert_eq!(
                    p.descriptions(&[(3, 5), (2998, 2999)]),
                    ["", "some  protein [Rattus norvegicus]", "some  protein [Rattus norvegicus]"]
                );
                let q = &want[77][want[77].len() / 2..];
                if q.len() > 5 {
                    let hits = p.find(q.as_bytes());
                    let n: usize = want
                        .iter()
                        .map(|w| w.to_ascii_uppercase())
                        .map(|w| (0..w.len()).filter(|&k| w[k..].starts_with(&q.to_ascii_uppercase())).count())
                        .sum();
                    assert_eq!(hits.len(), n)
                }
            }
        }
        std::fs::remove_dir_all(&d).unwrap()
    }
}

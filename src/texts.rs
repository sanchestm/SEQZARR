//! Text tags such as RG, PG and XA. A value that repeats is stored once and referred to by number, XA is split into
//! columns, and any other value is kept as text.
use crate::{convert::Edge, store::*, zarr::*};
use serde_json::{json, Value};
use std::collections::{HashMap, HashSet};

/// In `tags/XX_id`: this value is not in the dictionary but kept as text.
const KEPT: u16 = u16::MAX;
/// Text of one tag in one cell: bytes per read (0 = no such tag, or it can be recomputed), then the values one after another.
pub(crate) type Column = (Vec<u32>, Vec<u8>);

fn le<const N: usize>(v: impl Iterator<Item = [u8; N]>) -> Vec<u8> {
    v.flatten().collect()
}
/// Numbers for strings, in the order of first appearance.
#[derive(Default)]
struct Names(HashMap<Vec<u8>, u32>, Vec<u8>);
impl Names {
    /// The number of a string that ends with a zero byte.
    fn get(&mut self, v: &[u8], add: bool) -> Option<u32> {
        if let Some(&x) = self.0.get(v) {
            return Some(x);
        }
        let x = self.0.len() as u32;
        if !add || v.last() != Some(&0) || v[..v.len() - 1].contains(&0) {
            return None;
        }
        self.0.insert(v.to_vec(), x);
        self.1.extend(v);
        Some(x)
    }
}

/// Other places where a read fits, as bwa writes them in XA: contig,strand and position,CIGAR,NM; and so on.
struct Hits {
    contigs: HashMap<Vec<u8>, u32>,
    cigars: Names,
    /// Places per text, 0 = kept as text; then contig x 2 + reverse, position, CIGAR and NM of each place.
    cols: [Arr; 5],
    at: Edge,
}
type Hit = (u32, u32, Vec<u8>, u16);
/// Digits without a sign or leading zeros, so that writing the number again gives the same text.
fn number(s: &[u8]) -> Option<u32> {
    let plain = !s.is_empty() && s.iter().all(|c| c.is_ascii_digit()) && (s.len() == 1 || s[0] != b'0');
    std::str::from_utf8(s).ok().filter(|_| plain)?.parse().ok()
}
fn hits(v: &[u8], contigs: &HashMap<Vec<u8>, u32>) -> Option<Vec<Hit>> {
    let v = v.strip_suffix(b";\0")?;
    if v.contains(&0) {
        return None;
    }
    v.split(|&b| b == b';')
        .map(|h| {
            let mut f = h.rsplitn(4, |&b| b == b',');
            let (nm, cigar, pos, contig) = (f.next()?, f.next()?, f.next()?, f.next()?);
            let rev = match pos.first()? {
                b'+' => 0,
                b'-' => 1,
                _ => return None,
            };
            let nm = u16::try_from(number(nm)?).ok()?;
            Some((contigs.get(contig)? * 2 + rev, number(&pos[1..])?, [cigar, &[0]].concat(), nm))
        })
        .collect::<Option<Vec<_>>>()
        .filter(|h| h.len() <= u16::MAX as usize)
}
fn write_hit(o: &mut Vec<u8>, contig: &str, rev: bool, pos: u32, cigar: &[u8], nm: u16) {
    o.extend(contig.bytes());
    o.extend([b',', if rev { b'-' } else { b'+' }]);
    o.extend(pos.to_string().bytes());
    o.push(b',');
    o.extend(cigar);
    o.push(b',');
    o.extend(nm.to_string().bytes());
    o.push(b';')
}

/// One text tag of a store that is being written.
pub(crate) struct Text {
    pub tag: [u8; 2],
    name: String,
    coded: bool,
    /// Length per read and all values as they are. With the codecs of SeqZarr these are only hashed, not stored.
    len: Arr,
    all: Arr,
    /// Values kept as text.
    lens: Arr,
    bytes: Arr,
    lens_at: Edge,
    ptr: Edge,
    /// Values in any form before each chunk edge, and their bytes. The bytes only count towards the content ID.
    at: Edge,
    total: Edge,
    ids: Option<(Names, Arr)>,
    hits: Option<Hits>,
}
impl Text {
    /// `before`: reads already written, none of which has this tag.
    pub fn new(st: &Store, tag: [u8; 2], coded: bool, before: usize, contigs: &[String]) -> Text {
        let name = String::from_utf8_lossy(&tag).to_string();
        let arr = |n: &str, dt: &str, chunk: usize, dim: &str| {
            Arr::new(&format!("tags/{name}_{n}"), dt, None, chunk, Kind::Plain, json!(0), &[dim], json!({}))
        };
        let (text, byte) = (format!("{name}_text"), format!("{name}_byte"));
        let quiet = |mut a: Arr| {
            a.hashed = false;
            a
        };
        let hits = (coded && &tag == b"XA").then(|| {
            let col = |n: &str, dt: &str| quiet(arr(n, dt, WC, "XA_hit"));
            Hits {
                contigs: contigs.iter().enumerate().map(|(i, c)| (c.clone().into_bytes(), i as u32)).collect(),
                cigars: Names::default(),
                cols: [
                    quiet(arr("n", "uint16", WC, &text)),
                    col("contig", "uint32"),
                    col("pos", "uint32"),
                    col("cigar", "uint32"),
                    col("nm", "uint16"),
                ],
                at: Edge::default(),
            }
        });
        let mut t = Text {
            tag,
            coded,
            len: arr("len", "uint32", WC, "read"),
            all: arr("bytes", "uint8", EC, &byte),
            lens: quiet(arr("lens", "uint32", WC, &text)),
            bytes: quiet(arr("bytes", "uint8", EC, &byte)),
            lens_at: Edge::default(),
            ptr: Edge::default(),
            at: Edge::default(),
            total: Edge::default(),
            ids: None,
            hits,
            name,
        };
        t.len.stored = !coded;
        t.all.stored = !coded;
        let mut left = before;
        while left > 0 {
            let n = left.min(1 << 20);
            t.push(st, &[(n, None)]);
            left -= n
        }
        t
    }
    /// Do the values of this window repeat enough for a dictionary? Judged on the first few thousand.
    fn repeats(cells: &[(usize, Option<&Column>)]) -> bool {
        let mut seen = HashSet::new();
        let mut n = 0;
        for c in cells.iter().filter_map(|c| c.1) {
            let mut at = 0;
            for &l in c.0.iter().filter(|&&l| l > 0) {
                seen.insert(&c.1[at..at + l as usize]);
                at += l as usize;
                n += 1;
                if n == 4096 {
                    break;
                }
            }
            if n >= 4096 {
                break;
            }
        }
        n >= 16 && seen.len() * 8 <= n
    }
    /// Reads per cell and their texts, one window at a time.
    pub fn push(&mut self, st: &Store, cells: &[(usize, Option<&Column>)]) {
        let grow = self.coded && self.hits.is_none() && Self::repeats(cells);
        if grow && self.ids.is_none() {
            let p = format!("tags/{}_id", self.name);
            let dim = format!("{}_text", self.name);
            let mut a = Arr::new(&p, "uint16", None, WC, Kind::Plain, json!(0), &[&dim], json!({}));
            a.hashed = false;
            let mut left = self.at.t as usize;
            while left > 0 {
                let n = left.min(1 << 20);
                a.push(st, &KEPT.to_le_bytes().repeat(n));
                left -= n
            }
            self.ids = Some((Names::default(), a))
        }
        for &(n, c) in cells {
            let Some((len, text)) = c else {
                self.len.push(st, &vec![0; n * 4]);
                for e in [&mut self.at, &mut self.total, &mut self.lens_at, &mut self.ptr] {
                    e.feed(std::iter::repeat_n(0, n))
                }
                if let Some(h) = &mut self.hits {
                    h.at.feed(std::iter::repeat_n(0, n))
                }
                continue;
            };
            self.len.push(st, &le(len.iter().map(|x| x.to_le_bytes())));
            self.all.push(st, text);
            self.at.feed(len.iter().map(|&x| (x > 0) as u64));
            self.total.feed(len.iter().map(|&x| x as u64));
            if !self.coded {
                continue;
            }
            // what is left to keep as text, per read
            let mut kept = len.clone();
            let mut rest = vec![];
            let mut ids: Vec<u16> = vec![];
            let mut col: [Vec<u8>; 5] = Default::default();
            let mut places = vec![0u64; if self.hits.is_some() { n } else { 0 }];
            let mut at = 0;
            for (i, k) in kept.iter_mut().enumerate().filter(|x| *x.1 > 0) {
                let v = &text[at..at + *k as usize];
                at += v.len();
                let mut done = false;
                if let Some((names, _)) = &mut self.ids {
                    let add = grow && v.len() <= 1024 && names.0.len() < KEPT as usize;
                    let id = names.get(v, add).map_or(KEPT, |x| x as u16);
                    ids.push(id);
                    done = id != KEPT
                }
                if let Some(h) = &mut self.hits {
                    let found = hits(v, &h.contigs).unwrap_or_default();
                    col[0].extend((found.len() as u16).to_le_bytes());
                    places[i] = found.len() as u64;
                    done = !found.is_empty();
                    for (contig, pos, cigar, nm) in found {
                        col[1].extend(contig.to_le_bytes());
                        col[2].extend(pos.to_le_bytes());
                        col[3].extend(h.cigars.get(&cigar, true).unwrap().to_le_bytes());
                        col[4].extend(nm.to_le_bytes())
                    }
                }
                if done {
                    *k = 0
                } else {
                    rest.extend(v)
                }
            }
            if let Some((_, a)) = &mut self.ids {
                a.push(st, &le(ids.iter().map(|x| x.to_le_bytes())))
            }
            if let Some(h) = &mut self.hits {
                h.at.feed(places.into_iter());
                for (a, d) in h.cols.iter_mut().zip(&col) {
                    a.push(st, d)
                }
            }
            self.lens.push(st, &le(kept.iter().filter(|&&x| x > 0).map(|x| x.to_le_bytes())));
            self.bytes.push(st, &rest);
            self.lens_at.feed(kept.iter().map(|&x| (x > 0) as u64));
            self.ptr.feed(kept.iter().map(|&x| x as u64))
        }
    }
    /// Finish the columns. Returns the size of each stored array.
    pub fn close(self, st: &mut Store) -> Vec<(String, usize)> {
        let n = self.name;
        let mut o = vec![];
        let mut put = |st: &mut Store, name: String, a: Arr| {
            let k = a.close(st);
            if k > 0 {
                o.push((name, k))
            }
        };
        let edge = |st: &Store, name: &str, e: &Edge| {
            let mut a = Arr::new(name, "uint64", None, RC, Kind::Plain, json!(0), &["read_chunk"], json!({}));
            a.hashed = std::ptr::eq(e, &self.total);
            a.stored = !a.hashed || !self.coded;
            a.push(st, &le(e.out.iter().map(|x| x.to_le_bytes())));
            a
        };
        let dict = |st: &Store, name: &str, d: &[u8]| {
            let what = json!({"long_name":"distinct values, each ending with a zero byte"});
            let mut a = Arr::new(name, "uint8", None, 1 << 20, Kind::Plain, json!(0), &["dict_byte"], what);
            a.hashed = false;
            a.push(st, d);
            a
        };
        let mut write = |st: &mut Store, name: String, a: Arr| put(st, name, a);
        write(st, format!("tags/{n}_len"), self.len);
        write(st, format!("tags/{n}_bytes"), self.all);
        let p = format!("tags/{n}_ptr");
        let a = edge(st, &p, &self.total);
        write(st, p.clone(), a);
        if self.coded && self.lens.name_if_used().is_some() {
            write(st, format!("tags/{n}_lens"), self.lens);
            write(st, format!("tags/{n}_bytes"), self.bytes);
            let a = edge(st, &p, &self.ptr);
            write(st, p, a);
            let p = format!("tags/{n}_lens_at");
            let a = edge(st, &p, &self.lens_at);
            write(st, p, a)
        }
        let mut numbered = self.hits.is_some();
        if let Some((names, ids)) = self.ids {
            let p = format!("dict/tag_{n}");
            let a = dict(st, &p, &names.1);
            write(st, p, a);
            // a tag that never changes needs no numbers
            if ids.constant().is_none_or(|x| x != [0, 0]) {
                numbered = true;
                write(st, format!("tags/{n}_id"), ids)
            }
        }
        if let Some(h) = self.hits {
            for (a, c) in h.cols.into_iter().zip(["n", "contig", "pos", "cigar", "nm"]) {
                write(st, format!("tags/{n}_{c}"), a)
            }
            let p = format!("tags/{n}_hit_at");
            let a = edge(st, &p, &h.at);
            write(st, p, a);
            let p = format!("dict/{n}_cigar");
            let a = dict(st, &p, &h.cigars.1);
            write(st, p, a)
        }
        if numbered {
            let p = format!("tags/{n}_at");
            let a = edge(st, &p, &self.at);
            write(st, p, a)
        }
        o
    }
}

impl Cohort {
    /// Which of the reads a..b have a tag that could not be recomputed. `skip` is the bit that says "recomputed".
    pub(crate) fn tagged(&self, tag: &str, skip: u8, a: usize, b: usize) -> Vec<bool> {
        let set = self.z.u16s("reads/tag_set", a, b);
        let der = self.z.read("reads/derived", a, b);
        let has: Vec<bool> = self.sets.iter().map(|s| s.chunks(3).any(|t| &t[..2] == tag.as_bytes())).collect();
        set.iter().zip(&der).map(|(&s, d)| has[s as usize] && d & skip == 0).collect()
    }
    fn dictionary(&self, p: &str) -> Vec<Vec<u8>> {
        self.z.all(p).split_inclusive(|&b| b == 0).map(|x| x.to_vec()).collect()
    }
    /// Values of a text tag for reads a..b, zero byte included: bytes per read, then the values one after another.
    pub(crate) fn texts(&self, tag: &str, skip: u8, a: usize, b: usize) -> Column {
        let z = &self.z;
        let p = |x: &str| format!("tags/{tag}_{x}");
        let (e, c) = (a / RC * RC, a / RC);
        let k = a - e;
        let edge = |x: &str| z.u64s(&p(x), c, c + 1)[0] as usize;
        let sum = |v: &[u32]| v.iter().map(|&x| x as usize).sum::<usize>();
        if z.has(&p("len")) {
            let len = z.u32s(&p("len"), e, b);
            let s = edge("ptr") + sum(&len[..k]);
            return (len[k..].to_vec(), z.read(&p("bytes"), s, s + sum(&len[k..])));
        }
        let (dict, cigars) = (format!("dict/tag_{tag}"), format!("dict/{tag}_cigar"));
        z.warm(&[
            (&p("at"), c, c + 1),
            (&p("hit_at"), c, c + 1),
            (&p("lens_at"), c, c + 1),
            (&p("ptr"), c, c + 1),
            (&dict, 0, usize::MAX),
            (&cigars, 0, usize::MAX),
        ]);
        let on = self.tagged(tag, skip, e, b);
        let n = on.iter().filter(|&&x| x).count();
        let numbers = |x: &str| {
            let s = edge("at");
            z.u16s(&p(x), s, s + n)
        };
        let split = z.has(&p("n"));
        let ids = match (split, z.has(&dict)) {
            (true, _) => numbers("n"),
            (_, true) if z.has(&p("id")) => numbers("id"),
            (_, true) => vec![0; n],
            _ => vec![KEPT; n],
        };
        let kept = |x: u16| if split { x == 0 } else { x == KEPT };
        let nk = ids.iter().filter(|&&x| kept(x)).count();
        let lens = if nk > 0 {
            let s = edge("lens_at");
            z.u32s(&p("lens"), s, s + nk)
        } else {
            vec![]
        };
        // values before read a: how many, how many of them as text, and how many places
        let i0 = on[..k].iter().filter(|&&x| x).count();
        let k0 = ids[..i0].iter().filter(|&&x| kept(x)).count();
        let text = if nk > k0 {
            let s = edge("ptr") + sum(&lens[..k0]);
            z.read(&p("bytes"), s, s + sum(&lens[k0..]))
        } else {
            vec![]
        };
        let words = if z.has(&dict) { self.dictionary(&dict) } else { vec![] };
        let place = if split {
            let total = |v: &[u16]| v.iter().map(|&x| x as usize).sum::<usize>();
            let s = edge("hit_at") + total(&ids[..i0]);
            let t = s + total(&ids[i0..]);
            z.warm(&[(&p("contig"), s, t), (&p("pos"), s, t), (&p("cigar"), s, t), (&p("nm"), s, t)]);
            let col = |x: &str| z.u32s(&p(x), s, t);
            Some((col("contig"), col("pos"), col("cigar"), z.u16s(&p("nm"), s, t), self.dictionary(&cigars)))
        } else {
            None
        };
        let (mut len, mut o) = (Vec::with_capacity(b - a), vec![]);
        let (mut i, mut j, mut at, mut h) = (i0, k0, 0, 0);
        for &x in &on[k..] {
            let from = o.len();
            if x {
                let id = ids[i];
                i += 1;
                if kept(id) {
                    let l = lens[j] as usize;
                    o.extend(&text[at..at + l]);
                    j += 1;
                    at += l
                } else if let Some((contig, pos, cigar, nm, cigars)) = &place {
                    for h in h..h + id as usize {
                        let g = &cigars[cigar[h] as usize];
                        let name = &self.rf.names[contig[h] as usize / 2];
                        write_hit(&mut o, name, contig[h] & 1 == 1, pos[h], &g[..g.len() - 1], nm[h])
                    }
                    h += id as usize;
                    o.push(0)
                } else {
                    o.extend(&words[id as usize])
                }
            }
            len.push((o.len() - from) as u32)
        }
        (len, o)
    }
}

/// Run (the first three fields of a read name), lane, tile, x and y. None when a name is not of that form.
pub(crate) fn name_parts(name: &[u8]) -> Option<(&[u8], u8, u16, u32, u32)> {
    let mut f = name.rsplitn(5, |&b| b == b':');
    let mut n = || number(f.next()?).filter(|&x| x < 1_000_000_000);
    let (y, x, tile, lane) = (n(), n(), n(), n());
    let run = f.next().filter(|q| q.iter().filter(|&&c| c == b':').count() == 2)?;
    Some((run, u8::try_from(lane?).ok()?, u16::try_from(tile?).ok()?, x?, y?))
}
/// Where the reads of one sample come from: each combination of run, lane and read group once, and a number per fragment.
/// Number 0 is the commonest at the start of the file, so a sample from a single lane has only zeros.
#[derive(Default)]
pub(crate) struct Sources {
    known: HashMap<Vec<u8>, u16>,
    /// The first number of each run and lane, for reads without a read group.
    lanes: HashMap<Vec<u8>, u16>,
    list: Vec<(Option<Vec<u8>>, u8, Option<Vec<u8>>)>,
    key: Vec<u8>,
}
impl Sources {
    pub fn new<'a>(first: impl Iterator<Item = (&'a [u8], &'a [u8])>, use_groups: bool) -> Self {
        let (mut all, mut n) = (Sources::default(), vec![]);
        for (name, tags) in first {
            let rg = if use_groups { group(tags) } else { None };
            let k = all.number(name_parts(name).map(|x| (x.0, x.1)), rg) as usize;
            n.resize(n.len().max(k + 1), 0usize);
            n[k] += 1
        }
        let mut o = Sources::default();
        if let Some(k) = (0..n.len()).rev().max_by_key(|&k| n[k]) {
            let (run, lane, rg) = &all.list[k];
            o.number(run.as_ref().map(|r| (&r[..], *lane)), rg.as_deref());
        }
        o
    }
    pub fn number(&mut self, run: Option<(&[u8], u8)>, rg: Option<&[u8]>) -> u16 {
        self.key.clear();
        if let Some((r, l)) = run {
            self.key.extend(r);
            self.key.extend([0, l])
        }
        let lane = self.key.len();
        if rg.is_none() {
            if let Some(&x) = self.lanes.get(&self.key) {
                return x;
            }
        }
        self.key.push(rg.is_some() as u8);
        self.key.extend(rg.unwrap_or(&[]));
        if let Some(&x) = self.known.get(&self.key) {
            return x;
        }
        let x = self.list.len() as u16;
        assert!(x < u16::MAX, "more than 65,000 combinations of run, lane and read group in one sample");
        self.lanes.entry(self.key[..lane].to_vec()).or_insert(x);
        self.known.insert(self.key.clone(), x);
        self.list.push((run.map(|r| r.0.to_vec()), run.map_or(0, |r| r.1), rg.map(|x| x.to_vec())));
        x
    }
    /// The read group of a number, with its zero byte.
    pub fn group(&self, x: u16) -> Option<&[u8]> {
        self.list[x as usize].2.as_deref()
    }
    /// Does a read group occur other than the first one of the header, which older versions also left out?
    pub fn several(&self, first: &[u8]) -> bool {
        self.list.iter().any(|x| x.2.as_ref().is_some_and(|g| g != first))
    }
    /// Run number (65535 = none), lane and read group of every number.
    pub fn json(&self, run: impl Fn(&[u8]) -> u16) -> Value {
        let text = |g: &Vec<u8>| String::from_utf8_lossy(&g[..g.len() - 1]).to_string();
        json!(self
            .list
            .iter()
            .map(|(r, l, g)| json!([r.as_ref().map_or(u16::MAX, |r| run(r)), l, g.as_ref().map(text)]))
            .collect::<Vec<_>>())
    }
}
/// The read group of a read, with its zero byte, if it is ordinary text.
pub(crate) fn group(tags: &[u8]) -> Option<&[u8]> {
    let g = crate::bam::tags(tags).into_iter().find(|t| t.0 == *b"RGZ")?.1;
    std::str::from_utf8(g).ok().map(|_| g)
}
/// Run number, lane and read group per source number, for every sample.
pub(crate) type SourceTable = Vec<Vec<(u16, u8, Option<Vec<u8>>)>>;
pub(crate) fn source_table(z: &Reader) -> SourceTable {
    let v: Vec<Vec<(u16, u8, Option<String>)>> =
        serde_json::from_slice(&z.all("headers/sources")).expect("damaged headers/sources");
    let one = |x: (u16, u8, Option<String>)| (x.0, x.1, x.2.map(|g| g.into_bytes().into_iter().chain([0]).collect()));
    v.into_iter().map(|s| s.into_iter().map(one).collect()).collect()
}

//! Minimal Zarr v3 writer and reader: regular grid, sharding_indexed, consolidated metadata.
use crate::{codec::*, rans::*};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::{
    fs,
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Profile {
    Open,
    Fast,
    Archive,
}
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Kind {
    Plain,
    Qual,
}

pub fn width(dt: &str) -> usize {
    match dt {
        "uint8" | "int8" => 1,
        "uint16" | "int16" => 2,
        "uint32" | "int32" => 4,
        _ => 8,
    }
}
pub struct Store {
    pub root: PathBuf,
    pub profile: Profile,
    pub prior: Option<(QualPrior, Vec<u8>)>,
    pub fast: Option<Fast>,
    pub shard_bytes: usize,
    content: Vec<(String, String)>,
    files: Vec<(String, String)>,
    meta: Vec<(String, Value)>,
}

/// Name of a quality model: its hash. Readers use it to match columns with the model they need.
pub fn model_id(b: &[u8], alphabet: &[u8]) -> String {
    let mut h = blake3::Hasher::new();
    h.update(b);
    h.update(alphabet);
    h.finalize().to_hex()[..16].to_string()
}
impl Store {
    /// Start a store. An existing store is replaced; any other folder that is not empty is left alone.
    pub fn create(root: &Path, profile: Profile) -> Self {
        const OURS: &[&str] = &[
            "zarr.json",
            "reads",
            "templates",
            "pairs",
            "sub",
            "lit",
            "mate",
            "tags",
            "fragments",
            "singles",
            "order",
            "index",
            "dict",
            "models",
            "reference",
            "consensus",
            "corrections",
            "extra",
            "branch",
            "position",
            "contig",
            "common",
            "second",
            "common_count",
            "second_count",
            "seen_base",
            "seen_fragment",
            "seen_quality",
            "seen_sample",
            "seen_site",
        ];
        if root.exists() {
            assert!(root.is_dir(), "{} exists and is not a store", root.display());
            for e in fs::read_dir(root).unwrap() {
                let n = e.unwrap().file_name();
                assert!(
                    OURS.iter().any(|x| n == *x),
                    "{} contains {n:?}, so it is not a SeqZarr store: choose another output folder",
                    root.display()
                )
            }
            fs::remove_dir_all(root).unwrap()
        }
        fs::create_dir_all(root).unwrap();
        Store {
            root: root.into(),
            profile,
            prior: None,
            fast: None,
            shard_bytes: 512 << 20,
            content: vec![],
            files: vec![],
            meta: vec![],
        }
    }
    fn codecs(&self, kind: Kind, w: usize) -> Value {
        let bytes =
            if w == 1 { json!({"name":"bytes"}) } else { json!({"name":"bytes","configuration":{"endian":"little"}}) };
        let crc = json!({"name":"crc32c"}); // every chunk carries its own checksum
        match (self.profile, kind) {
            (Profile::Open, _) => json!([bytes, {"name":"zstd","configuration":{"level":9,"checksum":false}}, crc]),
            (Profile::Fast, Kind::Plain) => json!([{"name":"seqzarr.packfast","configuration":{}}, crc]),
            (Profile::Fast, Kind::Qual) => {
                json!([{"name":"seqzarr.qualfast","configuration":{"tables":"models/qual_fast","id":self.fast.as_ref().map(|f| model_id(&f.to_bytes(), &f.alpha))}}, crc])
            }
            (Profile::Archive, Kind::Plain) => json!([{"name":"seqzarr.pack","configuration":{}}, crc]),
            (Profile::Archive, Kind::Qual) => {
                json!([{"name":"seqzarr.qual","configuration":{"prior": if self.prior.is_some() {"models/qual_prior"} else {""},"id":self.prior.as_ref().map(|p| model_id(&p.0.to_bytes(), &p.1))}}, crc])
            }
        }
    }
    fn encode(&self, c: &[u8], kind: Kind, w: usize, l: usize) -> Vec<u8> {
        let mut e = match (self.profile, kind) {
            (Profile::Fast, Kind::Plain) => pack_fast(c, w),
            (Profile::Fast, Kind::Qual) => self.fast.as_ref().unwrap().encode(c, l),
            (Profile::Open, _) => zstd::bulk::compress(c, 9).unwrap(),
            (_, Kind::Plain) => pack_encode(c, w),
            (_, Kind::Qual) => qual_encode(c, l, self.prior.as_ref().map(|p| (&p.0, &p.1[..]))),
        };
        let k = crc32c::crc32c(&e);
        e.extend(k.to_le_bytes());
        e
    }
    /// Write a whole array at once.
    pub fn array(
        &mut self,
        path: &str,
        dt: &str,
        data: &[u8],
        cols: Option<usize>,
        chunk: usize,
        kind: Kind,
        fill: Value,
        dims: &[&str],
        attrs: Value,
    ) -> usize {
        let mut a = Arr::new(path, dt, cols, chunk, kind, fill, dims, attrs);
        a.push(self, data);
        a.close(self)
    }
    pub fn group(&mut self, path: &str, attrs: Value) {
        let m = json!({"zarr_format":3,"node_type":"group","attributes":attrs});
        let d = self.root.join(path);
        fs::create_dir_all(&d).unwrap();
        fs::write(d.join("zarr.json"), serde_json::to_vec_pretty(&m).unwrap()).unwrap();
        self.meta.push((path.into(), m));
    }
    /// Root group last: a store without it is an unfinished write.
    /// `content_id` hashes the plain values, so it is the same for every profile of the same reads. `files` hashes the bytes on disk.
    pub fn finish(mut self, mut attrs: Value) {
        self.content.sort();
        self.files.sort();
        let mut h = blake3::Hasher::new();
        for (p, d) in &self.content {
            h.update(p.as_bytes());
            h.update(d.as_bytes());
        }
        h.update(attrs["seqzarr"]["headers"].to_string().as_bytes());
        attrs["seqzarr"]["integrity"] = json!({"algorithm":"blake3","content_id":h.finalize().to_hex().to_string(),"arrays":self.content.iter().cloned().collect::<std::collections::BTreeMap<_, _>>(),"files":self.files.iter().cloned().collect::<std::collections::BTreeMap<_, _>>()});
        self.finish_ref(attrs)
    }
    fn finish_ref(&self, attrs: Value) {
        for g in self.meta.iter().filter(|m| m.1["node_type"] == "group").map(|m| m.0.clone()) {
            // each group is consolidated too, so it opens alone
            let pre = format!("{g}/");
            let sub: serde_json::Map<String, Value> = self
                .meta
                .iter()
                .filter(|m| m.0.starts_with(&pre))
                .map(|(k, v)| (k[pre.len()..].into(), v.clone()))
                .collect();
            let mut m = self.meta.iter().find(|m| m.0 == g).unwrap().1.clone();
            m["consolidated_metadata"] = json!({"kind":"inline","must_understand":false,"metadata":sub});
            fs::write(self.root.join(&g).join("zarr.json"), serde_json::to_vec(&m).unwrap()).unwrap();
        }
        let md: serde_json::Map<String, Value> = self.meta.iter().cloned().collect();
        let m = json!({"zarr_format":3,"node_type":"group","attributes":attrs,"consolidated_metadata":{"kind":"inline","must_understand":false,"metadata":md}});
        fs::write(self.root.join("zarr.json"), serde_json::to_vec(&m).unwrap()).unwrap();
    }
}

/// An array that grows. Full chunks are encoded as soon as they arrive and full shards go to disk, so only the current
/// shard stays in memory. Shards hold a power-of-two number of chunks, close to `shard_bytes`.
pub struct Arr {
    path: String,
    dt: String,
    cols: Option<usize>,
    chunk: usize,
    kind: Kind,
    fill: Value,
    dims: Vec<String>,
    attrs: Value,
    raw: Vec<u8>,
    enc: Vec<Vec<u8>>,
    held: usize,
    per: Option<usize>,
    shard: usize,
    bytes: usize,
    h: blake3::Hasher,
    files: Vec<(String, String)>,
    size: usize,
    first: Vec<u8>,
    same: bool,
    /// Keep raw rows until the codec tables have been trained.
    pub hold: bool,
    /// Count towards the content ID.
    pub hashed: bool,
    /// Write to disk. Virtual columns are only hashed.
    pub stored: bool,
}
impl Arr {
    pub fn new(
        path: &str,
        dt: &str,
        cols: Option<usize>,
        chunk: usize,
        kind: Kind,
        fill: Value,
        dims: &[&str],
        attrs: Value,
    ) -> Self {
        let mut h = blake3::Hasher::new();
        h.update(dt.as_bytes());
        h.update(&(cols.unwrap_or(1) as u64).to_le_bytes());
        Arr {
            path: path.into(),
            dt: dt.into(),
            cols,
            chunk,
            kind,
            fill,
            dims: dims.iter().map(|d| d.to_string()).collect(),
            attrs,
            raw: vec![],
            enc: vec![],
            held: 0,
            per: None,
            shard: 0,
            bytes: 0,
            h,
            files: vec![],
            size: 0,
            first: vec![],
            same: true,
            hold: false,
            hashed: !path.starts_with("models/"),
            stored: true,
        }
    }
    fn rb(&self) -> usize {
        width(&self.dt) * self.cols.unwrap_or(1)
    }
    pub fn raw(&self) -> &[u8] {
        &self.raw
    }
    pub fn name_if_used(&self) -> Option<String> {
        if self.bytes > 0 {
            Some(self.path.clone())
        } else {
            None
        }
    }
    pub fn push(&mut self, st: &Store, d: &[u8]) {
        let w = width(&self.dt);
        if self.first.is_empty() && !d.is_empty() {
            self.first = d[..w].to_vec()
        }
        if self.same {
            self.same = d.chunks_exact(w).all(|x| x == &self.first[..])
        }
        self.bytes += d.len();
        if self.hashed {
            if d.len() > 1 << 18 {
                self.h.update_rayon(d); // same hash, split over cores
            } else {
                self.h.update(d);
            }
        }
        if !self.stored {
            return;
        }
        self.raw.extend_from_slice(d);
        if !self.hold {
            self.encode(st, false)
        }
    }
    /// The single value of a column that never changed.
    pub fn constant(&self) -> Option<&[u8]> {
        if self.same && self.bytes > 0 {
            Some(&self.first)
        } else {
            None
        }
    }
    fn encode(&mut self, st: &Store, last: bool) {
        let cb = self.chunk * self.rb();
        let (w, l, kind) = (width(&self.dt), self.cols.unwrap_or(1), self.kind);
        if last && !self.raw.len().is_multiple_of(cb) {
            let fv: Vec<u8> = self.fill.as_i64().map(|v| v.to_le_bytes()[..w].to_vec()).unwrap();
            while !self.raw.len().is_multiple_of(cb) {
                self.raw.extend_from_slice(&fv)
            }
        }
        let n = self.raw.len() / cb * cb;
        if n == 0 {
            return;
        }
        let e: Vec<Vec<u8>> = self.raw[..n].par_chunks(cb).map(|c| st.encode(c, kind, w, l)).collect();
        self.raw.drain(..n);
        self.held += e.iter().map(|x| x.len()).sum::<usize>();
        self.enc.extend(e);
        if self.per.is_none() && self.held >= st.shard_bytes {
            self.per = Some((self.enc.len() + 1).next_power_of_two() / 2)
        }
        while self.per.is_some_and(|p| self.enc.len() >= p) {
            self.flush(st)
        }
    }
    fn flush(&mut self, st: &Store) {
        let per = self.per.unwrap();
        let e: Vec<Vec<u8>> = self.enc.drain(..per.min(self.enc.len())).collect();
        let mut out = Vec::with_capacity(e.iter().map(|x| x.len()).sum::<usize>() + per * 16 + 4);
        let mut ix = Vec::with_capacity(per * 16);
        for e in &e {
            ix.extend((out.len() as u64).to_le_bytes());
            ix.extend((e.len() as u64).to_le_bytes());
            out.extend(e)
        }
        self.held -= out.len();
        for _ in e.len()..per {
            ix.extend([255u8; 16])
        }
        let crc = crc32c::crc32c(&ix);
        out.extend(ix);
        out.extend(crc.to_le_bytes());
        let rel = if self.cols.is_some() {
            format!("{}/c/{}/0", self.path, self.shard)
        } else {
            format!("{}/c/{}", self.path, self.shard)
        };
        self.shard += 1;
        let p = st.root.join(&rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(p, &out).unwrap();
        self.files.push((rel, blake3::Hasher::new().update_rayon(&out).finalize().to_hex().to_string()));
        self.size += out.len()
    }
    pub fn close(mut self, st: &mut Store) -> usize {
        if self.hashed {
            st.content.push((self.path.clone(), self.h.finalize().to_hex().to_string()))
        }
        if !self.stored {
            return 0;
        }
        self.hold = false;
        self.encode(st, true);
        let per = self.per.unwrap_or(self.enc.len().max(1).next_power_of_two());
        self.per = Some(per);
        while !self.enc.is_empty() {
            self.flush(st)
        }
        let rows = self.bytes / self.rb();
        let c = self.chunk;
        let (cs, ss, sh) = match self.cols {
            Some(k) => (json!([c, k]), json!([c * per, k]), json!([rows, k])),
            None => (json!([c]), json!([c * per]), json!([rows])),
        };
        let m = json!({"zarr_format":3,"node_type":"array","shape":sh,"data_type":self.dt,"chunk_grid":{"name":"regular","configuration":{"chunk_shape":ss}},"chunk_key_encoding":{"name":"default","configuration":{"separator":"/"}},
            "fill_value":self.fill,"codecs":[{"name":"sharding_indexed","configuration":{"chunk_shape":cs,"codecs":st.codecs(self.kind, width(&self.dt)),"index_codecs":[{"name":"bytes","configuration":{"endian":"little"}},{"name":"crc32c"}],"index_location":"end"}}],"attributes":self.attrs,"dimension_names":self.dims});
        let dir = st.root.join(&self.path);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("zarr.json"), serde_json::to_vec_pretty(&m).unwrap()).unwrap();
        st.meta.push((self.path, m));
        st.files.extend(self.files);
        self.size
    }
}

/// Read-only handle. One JSON read opens the whole store.
type Shards = std::sync::Mutex<std::collections::HashMap<String, std::sync::Arc<(fs::File, Vec<u8>)>>>;
pub struct Reader {
    cache: Shards,
    pub root: PathBuf,
    pub meta: Value,
    pub prior: Option<QualPrior>,
    pub fast: Option<Fast>,
}
impl Reader {
    pub fn open(root: &Path) -> Self {
        let meta: Value = serde_json::from_slice(&fs::read(root.join("zarr.json")).unwrap()).unwrap();
        let mut r = Reader { cache: Default::default(), root: root.into(), meta, prior: None, fast: None };
        if r.has("models/qual_prior") {
            r.prior = Some(QualPrior::from_bytes(&r.all("models/qual_prior")))
        }
        if r.has("models/qual_fast") {
            let a = r.arr("models/qual_fast")["attributes"]["alphabet"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_u64().unwrap() as u8)
                .collect();
            r.fast = Some(Fast::from_bytes(&r.all("models/qual_fast"), a))
        }
        r
    }
    pub fn arr(&self, p: &str) -> &Value {
        &self.meta["consolidated_metadata"]["metadata"][p]
    }
    pub fn has(&self, p: &str) -> bool {
        self.arr(p).is_object()
    }
    pub fn rows(&self, p: &str) -> usize {
        self.arr(p)["shape"][0].as_u64().unwrap() as usize
    }
    pub fn all(&self, p: &str) -> Vec<u8> {
        self.read(p, 0, self.rows(p))
    }
    /// Plain little-endian bytes of rows a..b; touches only the shard index and the inner chunks it needs.
    pub fn read(&self, p: &str, a: usize, b: usize) -> Vec<u8> {
        if a >= b {
            return vec![];
        }
        let m = self.arr(p);
        let sc = &m["codecs"][0]["configuration"];
        let chunk = sc["chunk_shape"][0].as_u64().unwrap() as usize;
        let shard = m["chunk_grid"]["configuration"]["chunk_shape"][0].as_u64().unwrap() as usize;
        let per = shard / chunk;
        let two = m["shape"].as_array().unwrap().len() == 2;
        let l = if two { m["shape"][1].as_u64().unwrap() as usize } else { 1 };
        let w = width(m["data_type"].as_str().unwrap());
        let rb = w * l;
        let cname = sc["codecs"][0]["name"].as_str().unwrap();
        use std::os::unix::fs::FileExt;
        let mut raw = vec![];
        for s in a / shard..=(b - 1) / shard {
            let key = if two { format!("{p}/c/{s}/0") } else { format!("{p}/c/{s}") };
            let known = self.cache.lock().unwrap().get(&key).cloned();
            let e = known.unwrap_or_else(|| {
                let f = fs::File::open(self.root.join(&key)).unwrap_or_else(|e| panic!("{key}: {e}"));
                let n = f.metadata().unwrap().len();
                let il = per * 16 + 4;
                let mut ix = vec![0; il];
                f.read_exact_at(&mut ix, n - il as u64).unwrap();
                assert_eq!(
                    u32::from_le_bytes(ix[per * 16..].try_into().unwrap()),
                    crc32c::crc32c(&ix[..per * 16]),
                    "shard index checksum"
                );
                let e = std::sync::Arc::new((f, ix));
                self.cache.lock().unwrap().insert(key, e.clone());
                e
            });
            // neighbouring chunks sit side by side in the file: fetch them with one request
            let g = |k: usize| {
                let r = |i: usize| u64::from_le_bytes(e.1[i..i + 8].try_into().unwrap()) as usize;
                (r(k * 16), r(k * 16 + 8))
            };
            let (c0, c1) = ((a / chunk).max(s * per), ((b - 1) / chunk).min(s * per + per - 1));
            let (o0, _) = g(c0 - s * per);
            let (o1, n1) = g(c1 - s * per);
            let mut big = vec![0; o1 + n1 - o0];
            e.0.read_exact_at(&mut big, o0 as u64).unwrap();
            for c in c0..=c1 {
                let (o, n) = g(c - s * per);
                raw.push((c, big[o - o0..o - o0 + n].to_vec()))
            }
        }
        let dec = |(c, mut buf): (usize, Vec<u8>)| {
            let k = buf.len() - 4;
            assert_eq!(crc32c::crc32c(&buf[..k]).to_le_bytes(), buf[k..], "damaged chunk {c} in {p}");
            buf.truncate(k);
            let d = match cname {
                "seqzarr.packfast" => unpack_fast(&buf, w, chunk * rb),
                "seqzarr.qualfast" => self.fast.as_ref().unwrap().decode(&buf, l, chunk),
                "seqzarr.pack" => pack_decode(&buf, w, chunk * rb),
                "seqzarr.qual" => qual_decode(&buf, l, chunk, self.prior.as_ref()),
                _ => zstd::bulk::decompress(&buf, chunk * rb).unwrap(),
            };
            let lo = a.max(c * chunk) - c * chunk;
            let hi = b.min((c + 1) * chunk) - c * chunk;
            d[lo * rb..hi * rb].to_vec()
        };
        if raw.len() > 1 {
            raw.into_par_iter().map(dec).collect::<Vec<_>>().concat()
        } else {
            dec(raw.pop().unwrap())
        }
    }
}
macro_rules! typed {
    ($f:ident, $t:ty) => {
        impl Reader {
            pub fn $f(&self, p: &str, a: usize, b: usize) -> Vec<$t> {
                self.read(p, a, b)
                    .chunks_exact(std::mem::size_of::<$t>())
                    .map(|x| <$t>::from_le_bytes(x.try_into().unwrap()))
                    .collect()
            }
        }
    };
}
typed!(u16s, u16);
typed!(u32s, u32);
typed!(i32s, i32);
typed!(u64s, u64);

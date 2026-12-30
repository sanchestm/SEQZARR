//! Minimal Zarr v3 writer and reader: regular grid, sharding_indexed, consolidated metadata.
use crate::{codec::*, rans::*, remote::*};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::{
    collections::{HashMap, VecDeque},
    fs,
    path::{Path, PathBuf},
    sync::{
        atomic::{AtomicU64, Ordering::Relaxed},
        Mutex, OnceLock,
    },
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
    /// Written like Plain, but as zstd at its strongest: names and descriptions, which are small and rarely written.
    Text,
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
            "batches",
            "headers",
            "selection",
            "reads",
            "proteins",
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
            "ambiguous",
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
            (Profile::Fast, Kind::Plain | Kind::Text) => json!([{"name":"seqzarr.packfast","configuration":{}}, crc]),
            (Profile::Fast, Kind::Qual) => {
                json!([{"name":"seqzarr.qualfast","configuration":{"tables":"models/qual_fast","id":self.fast.as_ref().map(|f| model_id(&f.to_bytes(), &f.alpha))}}, crc])
            }
            (Profile::Archive, Kind::Plain | Kind::Text) => json!([{"name":"seqzarr.pack","configuration":{}}, crc]),
            (Profile::Archive, Kind::Qual) => {
                json!([{"name":"seqzarr.qual","configuration":{"prior": if self.prior.is_some() {"models/qual_prior"} else {""},"id":self.prior.as_ref().map(|p| model_id(&p.0.to_bytes(), &p.1))}}, crc])
            }
        }
    }
    fn encode(&self, c: &[u8], kind: Kind, w: usize, l: usize) -> Vec<u8> {
        let mut e = match (self.profile, kind) {
            (Profile::Fast | Profile::Archive, Kind::Text) => {
                let mut e = vec![5]; // zstd, in both codecs
                e.extend(zstd::bulk::compress(c, 19).unwrap());
                e
            }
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
        // in pieces, so that a whole genome is not held a second time; they are multiples of any chunk
        for piece in data.chunks(a.rb() * chunk << 10) {
            a.push(self, piece)
        }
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
        // with the size of every file, a reader behind a link knows where each shard index is
        let sizes = self.files.iter().map(|f| (f.0.clone(), json!(fs::metadata(self.root.join(&f.0)).unwrap().len())));
        attrs["seqzarr"]["integrity"]["sizes"] = Value::Object(sizes.collect());
        if self.meta.iter().any(|m| m.0 == "headers/text") {
            attrs["seqzarr"].as_object_mut().unwrap().remove("headers");
        }
        self.finish_ref(attrs)
    }
    /// Write some chunks of another store's array as they are. Absent chunks count as empty, which Zarr reads as the fill value.
    pub fn copy(&mut self, path: &str, meta: &Value, chunks: &[usize], read: &dyn Fn(usize) -> Vec<u8>) {
        let mut m = meta.clone();
        let old = m["chunk_grid"]["configuration"]["chunk_shape"][0].as_u64().unwrap() as usize;
        let chunk = m["codecs"][0]["configuration"]["chunk_shape"][0].as_u64().unwrap() as usize;
        // small shards, because each one carries an index of all its chunks
        let per = (old / chunk).min(1024);
        m["chunk_grid"]["configuration"]["chunk_shape"][0] = json!(per * chunk);
        let two = m["shape"].as_array().unwrap().len() == 2;
        let dir = self.root.join(path);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("zarr.json"), serde_json::to_vec_pretty(&m).unwrap()).unwrap();
        for g in chunks.chunk_by(|x, y| x / per == y / per) {
            let mut out = vec![];
            let mut index = vec![255u8; per * 16];
            for &c in g {
                let d = read(c);
                let i = c % per * 16;
                index[i..i + 8].copy_from_slice(&(out.len() as u64).to_le_bytes());
                index[i + 8..i + 16].copy_from_slice(&(d.len() as u64).to_le_bytes());
                out.extend(d)
            }
            let crc = crc32c::crc32c(&index);
            out.extend(index);
            out.extend(crc.to_le_bytes());
            let s = g[0] / per;
            let key = if two { format!("{path}/c/{s}/0") } else { format!("{path}/c/{s}") };
            let f = self.root.join(&key);
            fs::create_dir_all(f.parent().unwrap()).unwrap();
            fs::write(&f, &out).unwrap_or_else(|e| panic!("cannot write {}: {e}", f.display()));
            self.files.push((key, blake3::Hasher::new().update_rayon(&out).finalize().to_hex().to_string()))
        }
        self.meta.push((path.into(), m))
    }
    /// Root of a copied selection. It keeps the content ID of the store it came from. Returns the bytes of all chunks.
    pub fn finish_copy(mut self, mut attrs: Value) -> u64 {
        self.files.sort();
        let size = |f: &String| fs::metadata(self.root.join(f)).unwrap().len();
        let sizes: serde_json::Map<String, Value> =
            self.files.iter().map(|f| (f.0.clone(), json!(size(&f.0)))).collect();
        let n = self.files.iter().map(|f| size(&f.0)).sum();
        let i = &mut attrs["seqzarr"]["integrity"];
        i["files"] = json!(self.files.iter().cloned().collect::<std::collections::BTreeMap<_, _>>());
        i["sizes"] = Value::Object(sizes);
        self.finish_ref(attrs);
        n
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

/// Chunks that were decoded last, of all open stores. At low coverage a window or a sample needs a small part of a chunk, and
/// going through a store would decode each chunk many times.
#[derive(Default)]
struct Recent {
    chunks: HashMap<Key, (std::sync::Arc<OnceLock<Vec<u8>>>, usize)>,
    order: VecDeque<Key>,
    bytes: usize,
}
/// Reader, array and chunk.
type Key = (u64, String, usize);
static RECENT: std::sync::LazyLock<Mutex<Recent>> = std::sync::LazyLock::new(Default::default);
impl Recent {
    const MOST: usize = 64 << 20;
    fn find(k: &Key) -> Option<std::sync::Arc<OnceLock<Vec<u8>>>> {
        RECENT.lock().unwrap().chunks.get(k).map(|x| x.0.clone())
    }
    /// The place for a chunk of this many bytes. The first thread that needs it fills it, and others wait for that.
    fn slot(k: Key, bytes: usize) -> std::sync::Arc<OnceLock<Vec<u8>>> {
        let mut r = RECENT.lock().unwrap();
        if let Some(x) = r.chunks.get(&k) {
            return x.0.clone();
        }
        let x = std::sync::Arc::new(OnceLock::new());
        r.chunks.insert(k.clone(), (x.clone(), bytes));
        r.order.push_back(k);
        r.bytes += bytes;
        while r.bytes > Self::MOST && r.order.len() > 1 {
            let old = r.order.pop_front().unwrap();
            r.bytes -= r.chunks.remove(&old).unwrap().1
        }
        x
    }
}

/// Read-only handle. One JSON read opens the whole store.
type Shards = std::sync::Mutex<std::collections::HashMap<String, std::sync::Arc<(fs::File, Vec<u8>)>>>;
pub struct Reader {
    /// Hash of the root metadata, which lists the hash of every file.
    pub id: String,
    cache: Shards,
    pub root: PathBuf,
    /// Set for stores behind a link, and while a selection is being saved: chunks then go through a cache.
    pub far: Option<std::sync::Arc<Chunks>>,
    /// Folder of an appended batch inside its store, such as "batches/0001-5f3a/". Empty for the first samples.
    pub inside: String,
    pub meta: Value,
    pub prior: Option<QualPrior>,
    pub fast: Option<Fast>,
    partial: bool,
    /// Tells the readers of this process apart, for the chunks they share a cache with.
    serial: u64,
}
/// Version of the store layout that is written, see docs/FORMAT.md. It must change with anything that older readers would
/// misread, because they refuse stores of a later version.
pub const VERSION: &str = "0.3";
/// Version of a store that has batches, ambiguous bases or a genome of more than 4.29 Gb. Older readers would misread it.
pub const BATCHES: &str = "0.4";
/// Version of a store that keeps read names in columns, or names with more than the usual fields.
pub const NEWEST: &str = "0.5";
/// Folders of the appended batches, oldest first.
fn batches(meta: &Value) -> Vec<String> {
    let b = meta["attributes"]["seqzarr"]["batches"].as_array().into_iter().flatten();
    b.map(|x| x.as_str().expect("damaged list of batches").to_string()).collect()
}
fn readable(v: &str) -> bool {
    let n = |v: &str| -> Option<(u32, u32)> {
        let (a, b) = v.split_once('.')?;
        Some((a.parse().ok()?, b.parse().ok()?))
    };
    n(v).is_some_and(|x| x <= n(NEWEST).unwrap())
}
impl Reader {
    pub fn open(root: &Path) -> Self {
        Self::open_with(root, &Access::default(), None)
    }
    /// `spool` collects every chunk that is used, for saving a selection.
    pub fn open_with(root: &Path, access: &Access, spool: Option<Log>) -> Self {
        let at = root.to_string_lossy();
        let files = Files::open(&at, access).unwrap_or_else(|e| panic!("cannot open the store: {e}"));
        let direct = matches!(files, Files::Dir(_));
        let text = files.whole("zarr.json").unwrap_or_else(|e| panic!("cannot open the store: {e}"));
        let meta: Value =
            serde_json::from_slice(&text).unwrap_or_else(|_| panic!("{}/zarr.json is not Zarr metadata", public(&at)));
        assert!(meta["attributes"]["seqzarr"].is_object(), "{} is a Zarr store, but not a SeqZarr one", public(&at));
        let v = meta["attributes"]["seqzarr"]["version"].as_str().unwrap_or("0.1");
        assert!(
            readable(v),
            "{} has format version {v}, and this SeqZarr reads versions up to {NEWEST}: install a newer SeqZarr",
            public(&at)
        );
        let spooled = spool.is_some();
        // Names this very store, and stays when samples are appended. The content ID would not do: it is the same for every
        // profile and chunk size of the same reads.
        let files_known = &meta["attributes"]["seqzarr"]["integrity"]["files"];
        let named = if files_known.is_object() { files_known.to_string().into_bytes() } else { text };
        let id = blake3::hash(&named).to_hex()[..16].to_string();
        let far = (!direct || spooled).then(|| {
            let sizes = |a: &Value, inside: &str| -> Vec<(String, u64)> {
                let sizes = a["seqzarr"]["integrity"]["sizes"].as_object().into_iter().flatten();
                sizes.map(|(k, v)| (format!("{inside}{k}"), v.as_u64().unwrap())).collect()
            };
            let mut all = sizes(&meta["attributes"], "");
            for b in batches(&meta).into_iter().chain(["proteins".into()]) {
                all.extend(sizes(&meta["consolidated_metadata"]["metadata"][&b]["attributes"], &format!("{b}/")))
            }
            let sizes = all.into_iter().collect();
            let log = spool.or_else(|| {
                let d = access.cache_dir.as_ref()?;
                Some(Log::open(d, &id).unwrap_or_else(|e| panic!("cache folder {}: {e}", d.display())))
            });
            Chunks::new(files, sizes, access.cache_bytes.unwrap_or(256 << 20), log, spooled).into()
        });
        Self::ready(id, root.into(), String::new(), far, meta)
    }
    fn ready(id: String, root: PathBuf, inside: String, far: Option<std::sync::Arc<Chunks>>, meta: Value) -> Self {
        static OPENED: AtomicU64 = AtomicU64::new(0);
        let serial = OPENED.fetch_add(1, Relaxed);
        let partial = meta["attributes"]["seqzarr"]["selection"].is_object();
        let mut r =
            Reader { id, cache: Default::default(), root, inside, far, meta, prior: None, fast: None, partial, serial };
        r.warm(&[("models/qual_prior", 0, usize::MAX), ("models/qual_fast", 0, usize::MAX)]);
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
    /// Readers of the samples that were appended to this store, batch by batch. They share its connection and cache.
    pub fn batches(&mut self) -> Vec<Reader> {
        let names = batches(&self.meta);
        let all = self.meta["consolidated_metadata"]["metadata"].as_object_mut().unwrap();
        let mut own: Vec<serde_json::Map<String, Value>> = vec![Default::default(); names.len()];
        let mut attrs = vec![Value::Null; names.len()];
        let mine = std::mem::take(all);
        for (k, v) in mine {
            if let Some(i) =
                names.iter().position(|b| k.strip_prefix(&b[..]).is_some_and(|r| r.is_empty() || r.starts_with('/')))
            {
                match k.get(names[i].len() + 1..) {
                    Some(k) => drop(own[i].insert(k.into(), v)),
                    None => attrs[i] = v["attributes"].clone(),
                }
            } else {
                all.insert(k, v);
            }
        }
        // a saved selection lists the sizes of all files in one place
        let listed = &self.meta["attributes"]["seqzarr"]["integrity"]["sizes"];
        for (b, a) in names.iter().zip(&mut attrs).filter(|x| x.1["seqzarr"]["integrity"]["sizes"].is_null()) {
            let sizes = listed.as_object().into_iter().flatten();
            let own: serde_json::Map<String, Value> = sizes
                .filter_map(|(k, v)| Some((k.strip_prefix(&b[..])?.strip_prefix('/')?.to_string(), v.clone())))
                .collect();
            if !own.is_empty() {
                a["seqzarr"]["integrity"]["sizes"] = Value::Object(own)
            }
        }
        let one = |((b, own), attrs): ((String, _), Value)| {
            let v = attrs["seqzarr"]["version"].as_str().unwrap_or("?").to_string();
            assert!(
                readable(&v),
                "{b} has format version {v}, and this SeqZarr reads versions up to {NEWEST}: install a newer SeqZarr"
            );
            let meta = json!({"attributes":attrs,"consolidated_metadata":{"metadata":own}});
            Reader::ready(self.id.clone(), self.root.join(&b), format!("{b}/"), self.far.clone(), meta)
        };
        names.into_iter().zip(own).zip(attrs).collect::<Vec<_>>().into_par_iter().map(one).collect()
    }
    /// Reader of the proteins in this store. It shares the connection and cache.
    pub fn proteins(&self) -> Option<Reader> {
        let all = self.meta["consolidated_metadata"]["metadata"].as_object()?;
        let attrs = all.get("proteins")?["attributes"].clone();
        let v = attrs["seqzarr"]["version"].as_str().unwrap_or("?");
        assert!(
            readable(v),
            "the proteins have format version {v}, and this SeqZarr reads versions up to {NEWEST}: install a newer SeqZarr"
        );
        let own = all.iter().filter_map(|(k, v)| Some((k.strip_prefix("proteins/")?.to_string(), v.clone())));
        let own: serde_json::Map<String, Value> = own.collect();
        let meta = json!({"attributes":attrs,"consolidated_metadata":{"metadata":own}});
        Some(Reader::ready(self.id.clone(), self.root.join("proteins"), "proteins/".into(), self.far.clone(), meta))
    }
    /// All bytes of one file of the store.
    pub fn whole(&self, file: &str) -> Result<Vec<u8>, String> {
        match &self.far {
            Some(f) => f.files.whole(&format!("{}{file}", self.inside)),
            None => fs::read(self.root.join(file)).map_err(|e| e.to_string()),
        }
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
    /// Rows per chunk and per shard, and whether the array has columns.
    fn grid(&self, p: &str) -> (usize, usize, bool) {
        let m = self.arr(p);
        let chunk = m["codecs"][0]["configuration"]["chunk_shape"][0].as_u64().unwrap() as usize;
        let shard = m["chunk_grid"]["configuration"]["chunk_shape"][0].as_u64().unwrap() as usize;
        (chunk, shard, m["shape"].as_array().unwrap().len() == 2)
    }
    /// Rows per chunk of an array.
    pub fn chunk_rows(&self, p: &str) -> usize {
        self.grid(p).0
    }
    fn fetch(&self, far: &Chunks, p: &str, want: &[usize]) -> Vec<std::sync::Arc<Vec<u8>>> {
        let (chunk, shard, two) = self.grid(p);
        let p = format!("{}{p}", self.inside);
        let file = |s: usize| if two { format!("{p}/c/{s}/0") } else { format!("{p}/c/{s}") };
        far.chunks(&p, want, shard / chunk, &file).unwrap_or_else(|e| panic!("{e}"))
    }
    /// Bring rows of several arrays into the cache at once, instead of one round trip after another. Local stores skip it.
    pub fn warm(&self, want: &[(&str, usize, usize)]) {
        let Some(far) = &self.far else { return };
        let one = |&(p, a, b): &(&str, usize, usize)| {
            if self.has(p) && a < b.min(self.rows(p)) {
                let chunk = self.grid(p).0;
                self.fetch(far, p, &(a / chunk..=(b.min(self.rows(p)) - 1) / chunk).collect::<Vec<_>>());
            }
        };
        if want.len() == 1 {
            one(&want[0])
        } else {
            // plain threads: they only wait, and must not pick up other work meanwhile
            std::thread::scope(|s| {
                let h: Vec<_> = want.iter().map(|w| s.spawn(|| one(w))).collect();
                for h in h {
                    if let Err(e) = h.join() {
                        std::panic::resume_unwind(e)
                    }
                }
            })
        }
    }
    /// Plain little-endian bytes of rows a..b; touches only the shard index and the inner chunks it needs.
    pub fn read(&self, p: &str, a: usize, b: usize) -> Vec<u8> {
        self.load(p, a, b, true)
    }
    /// The same on the calling thread only, for use inside a lock or a one-time initialiser.
    pub fn read_alone(&self, p: &str, a: usize, b: usize) -> Vec<u8> {
        self.load(p, a, b, false)
    }
    fn load(&self, p: &str, a: usize, b: usize, parallel: bool) -> Vec<u8> {
        if a >= b {
            return vec![];
        }
        let m = self.arr(p);
        let (chunk, shard, two) = self.grid(p);
        let per = shard / chunk;
        let l = if two { m["shape"][1].as_u64().unwrap() as usize } else { 1 };
        let w = width(m["data_type"].as_str().unwrap());
        let rb = w * l;
        let cname = m["codecs"][0]["configuration"]["codecs"][0]["name"].as_str().unwrap();
        let missing = || -> ! { panic!("{p}: these reads are not part of this saved selection") };
        let plain = |c: usize, buf: &[u8]| {
            if buf.is_empty() {
                missing()
            }
            let k = buf.len() - 4;
            assert_eq!(crc32c::crc32c(&buf[..k]).to_le_bytes(), buf[k..], "damaged chunk {c} in {p}");
            let buf = &buf[..k];
            match cname {
                "seqzarr.packfast" => unpack_fast(buf, w, chunk * rb),
                "seqzarr.qualfast" => self.fast.as_ref().unwrap().decode(buf, l, chunk),
                "seqzarr.pack" => pack_decode(buf, w, chunk * rb),
                "seqzarr.qual" => qual_decode(buf, l, chunk, self.prior.as_ref()),
                _ => zstd::bulk::decompress(buf, chunk * rb).unwrap(),
            }
        };
        let dec = |c: usize, buf: &[u8]| {
            let lo = a.max(c * chunk) - c * chunk;
            let hi = b.min((c + 1) * chunk) - c * chunk;
            if lo == 0 && hi == chunk {
                return plain(c, buf);
            }
            // the rest of the chunk is likely to be asked for next
            let d = Recent::slot((self.serial, p.to_string(), c), chunk * rb);
            d.get_or_init(|| plain(c, buf))[lo * rb..hi * rb].to_vec()
        };
        let (first, last) = (a / chunk, (b - 1) / chunk);
        if first == last {
            if let Some(d) = Recent::find(&(self.serial, p.to_string(), first)).as_ref().and_then(|d| d.get()) {
                return d[(a - first * chunk) * rb..(b - first * chunk) * rb].to_vec();
            }
        }
        if let Some(far) = &self.far {
            let raw = self.fetch(far, p, &(first..=last).collect::<Vec<_>>());
            let one = |(i, x): (usize, &std::sync::Arc<Vec<u8>>)| dec(first + i, x);
            return if raw.len() == 1 {
                dec(first, &raw[0])
            } else if parallel {
                raw.par_iter().enumerate().map(one).collect::<Vec<_>>().concat()
            } else {
                raw.iter().enumerate().flat_map(one).collect()
            };
        }
        let mut raw = vec![];
        for s in a / shard..=(b - 1) / shard {
            let key = if two { format!("{p}/c/{s}/0") } else { format!("{p}/c/{s}") };
            let known = self.cache.lock().unwrap().get(&key).cloned();
            let e = known.unwrap_or_else(|| {
                let f = fs::File::open(self.root.join(&key)).unwrap_or_else(|e| {
                    if self.partial {
                        missing()
                    }
                    panic!("{key}: {e}")
                });
                let n = f.metadata().unwrap().len();
                let il = per * 16 + 4;
                let mut ix = vec![0; il];
                read_at(&f, &mut ix, n - il as u64).unwrap();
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
                if r(k * 16) == usize::MAX {
                    missing()
                }
                (r(k * 16), r(k * 16 + 8))
            };
            let (c0, c1) = (first.max(s * per), last.min(s * per + per - 1));
            let (o0, _) = g(c0 - s * per);
            let (o1, n1) = g(c1 - s * per);
            let mut big = vec![0; o1 + n1 - o0];
            read_at(&e.0, &mut big, o0 as u64).unwrap();
            raw.push((c0, c1, o0, big, e))
        }
        let find = |c: usize| {
            let (c0, _, o0, big, e) = raw.iter().find(|r| r.0 <= c && c <= r.1).unwrap();
            let _ = c0;
            let k = c % per * 16;
            let r = |i: usize| u64::from_le_bytes(e.1[i..i + 8].try_into().unwrap()) as usize;
            &big[r(k) - o0..r(k) - o0 + r(k + 8)]
        };
        if first == last {
            dec(first, find(first))
        } else if parallel {
            (first..=last).into_par_iter().map(|c| dec(c, find(c))).collect::<Vec<_>>().concat()
        } else {
            (first..=last).flat_map(|c| dec(c, find(c))).collect()
        }
    }
}
impl Reader {
    /// Genome offsets a..b of an array. They take 32 bits, or 64 in genomes of more than 4.29 Gb.
    pub fn offsets(&self, p: &str, a: usize, b: usize) -> Vec<usize> {
        self.wide(p, self.read(p, a, b))
    }
    pub fn wide(&self, p: &str, d: Vec<u8>) -> Vec<usize> {
        if self.arr(p)["data_type"] == "uint64" {
            return d.chunks_exact(8).map(|x| u64::from_le_bytes(x.try_into().unwrap()) as usize).collect();
        }
        d.chunks_exact(4).map(|x| u32::from_le_bytes(x.try_into().unwrap()) as usize).collect()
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

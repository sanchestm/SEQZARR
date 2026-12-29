//! Parts of a store: what a selection costs to download, saving it as a small store, and writing it as BAM.
use crate::{bam::*, joined::Joined, query::Rows, remote::*, store::*, zarr::*};
use rayon::prelude::*;
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};

/// Merge touching row ranges.
fn join(it: impl Iterator<Item = Rows>) -> Vec<Rows> {
    let mut o: Vec<Rows> = vec![];
    for (x, y) in it.filter(|r| r.0 < r.1) {
        match o.last_mut() {
            Some(l) if l.1 == x => l.1 = y,
            _ => o.push((x, y)),
        }
    }
    o
}
/// Ranges closer than one chunk are read together, so that no chunk is decoded twice.
fn groups(r: &[Rows]) -> Vec<&[Rows]> {
    r.chunk_by(|x, y| y.0 - x.1 < RC).collect()
}

impl Reader {
    /// Run `f` on enough threads. Behind a link most of them wait for answers, so there are more than cores.
    pub fn run<T: Send>(&self, f: impl FnOnce() -> T + Send) -> T {
        static POOL: std::sync::OnceLock<rayon::ThreadPool> = std::sync::OnceLock::new();
        if self.far.is_none() {
            return f();
        }
        let n = rayon::current_num_threads().max(16);
        POOL.get_or_init(|| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap()).install(f)
    }
}
impl Cohort {
    pub fn run<T: Send>(&self, f: impl FnOnce() -> T + Send) -> T {
        self.z.run(f)
    }
    pub fn many<T: Send + Sync + Copy>(&self, r: &[Rows], f: impl Fn(usize, usize) -> Vec<T> + Sync) -> Vec<T> {
        let r: Vec<Rows> = r.iter().copied().filter(|r| r.0 < r.1).collect();
        if r.len() == 1 {
            return f(r[0].0, r[0].1);
        }
        let read = |g: &&[Rows]| {
            let (a, b) = (g[0].0, g[g.len() - 1].1);
            let all = f(a, b);
            if g.len() == 1 {
                return all;
            }
            let w = all.len() / (b - a); // values per row
            g.iter().flat_map(|r| &all[(r.0 - a) * w..(r.1 - a) * w]).copied().collect()
        };
        groups(&r).par_iter().map(read).collect::<Vec<_>>().concat()
    }
    /// All reads of these samples (sorted) in these windows.
    pub fn cell_rows(&self, windows: &[usize], samples: &[usize]) -> Vec<Rows> {
        let w: Vec<usize> = windows.iter().copied().filter(|&w| self.here(w)).collect();
        if samples.len() == self.ns {
            let runs = join(w.iter().map(|&w| (w, w + 1)));
            self.ptr.warm(runs.iter().flat_map(|r| [r.0 * self.ns, r.1 * self.ns]));
            return join(runs.into_iter().map(|r| (self.ptr.at(r.0 * self.ns), self.ptr.at(r.1 * self.ns))));
        }
        self.ptr
            .warm(w.iter().flat_map(|&w| samples.iter().flat_map(move |&s| [w * self.ns + s, w * self.ns + s + 1])));
        join(w.iter().flat_map(|&w| samples.iter().map(move |&s| self.cell(w, s))))
    }
    /// Is a window part of this store? Always, unless the store is a saved selection.
    pub fn here(&self, w: usize) -> bool {
        self.only.as_ref().is_none_or(|o| o.contains(&(w as u32)))
    }
    /// The cell of every row, as (window, sample).
    pub fn locate(&self, r: &[Rows]) -> (Vec<u32>, Vec<u32>) {
        let n = r.iter().map(|r| r.1 - r.0).sum();
        let (mut w, mut s) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for &(a, b) in r.iter().filter(|r| r.0 < r.1) {
            let mut c = self.ptr.cell(a);
            let mut x = a;
            while x < b {
                let e = self.ptr.at(c + 1).min(b);
                if e > x {
                    w.resize(w.len() + e - x, (c / self.ns) as u32);
                    s.resize(s.len() + e - x, (c % self.ns) as u32);
                    x = e
                }
                c += 1
            }
        }
        (w, s)
    }
    /// Ambiguous bases of these rows as they were sequenced: place among the rows, offset, and the bases they allow.
    pub fn unsure(&self, r: &[Rows]) -> Vec<(usize, u16, u8)> {
        let mut o = vec![];
        let mut n = 0;
        for &(a, b) in r.iter().filter(|r| r.0 < r.1) {
            for (i, k, c) in self.ambiguous(a, b) {
                let (rev, len) = (self.place(i, i + 1).1[0] & 16 != 0, self.lens(i, i + 1)[0]);
                o.push(if rev { (n + i - a, len - 1 - k, complement(c)) } else { (n + i - a, k, c) })
            }
            n += b - a
        }
        o
    }
    /// The arrays behind a column of the view.
    fn sources(&self, column: &str) -> Vec<String> {
        let z = &self.z;
        let mut o: Vec<&str> = if z.has("reads/flag") {
            vec!["reads/pos", "reads/flag", "reads/mate_fwd"]
        } else if z.has("index/fragment_ptr") {
            vec!["fragments/*", "singles/*", "order/*", "index/fragment_ptr", "index/single_ptr", "index/order_ptr"]
        } else {
            vec!["reads/pos", "reads/pair_code", "pairs/*", "index/pair_ptr"]
        };
        o.push("index/read_ptr");
        let bases = [
            "reads/cigar_id",
            "reads/length",
            "reads/n_extra",
            "extra/*",
            "index/extra_ptr",
            "branch/*",
            "index/branch_ptr",
            "reads/n_sub",
            "sub/*",
            "index/sub_ptr",
            "lit/*",
            "index/lit_ptr",
            "reference/base",
            "consensus/*",
            "index/site_ptr",
            "index/patch_ptr",
        ];
        let tag = column.strip_prefix("tag_").map(|t| [format!("tags/{t}"), format!("tags/{t}_*")]);
        match column {
            "seq" => o.extend(bases),
            "sequence" => {
                o.extend(bases);
                o.push("ambiguous/*")
            }
            "seq_original" => {
                o.extend(bases);
                o.extend(["corrections/*", "index/fix_ptr"])
            }
            "end" | "cigar" => o.push("reads/cigar_id"),
            "ref_pos" => o.extend(["reads/cigar_id", "reads/length"]),
            "qual" => o = vec!["reads/qual", "models/*"],
            "mapq" => o = vec!["reads/mapq"],
            "length" => o = vec!["reads/length"],
            "corrected" | "n_corrected" => o = vec!["corrections/count"],
            "tag_AS" | "tag_NM" => {
                o.extend(bases);
                o.extend(["reads/tag_set", "reads/derived", "corrections/count"])
            }
            "tag_MQ" => o.extend(["reads/mapq", "reads/tag_set", "reads/derived"]),
            _ if tag.is_some() => o = vec!["reads/tag_set", "reads/derived"],
            _ => {}
        }
        let all = z.meta["consolidated_metadata"]["metadata"].as_object().unwrap();
        let mut o: Vec<String> = o.into_iter().map(String::from).collect();
        o.extend(tag.into_iter().flatten());
        let fits = |k: &str, p: &str| p.strip_suffix('*').map_or(k == p, |p| k.starts_with(p));
        all.iter()
            .filter(|(k, v)| v["node_type"] == "array" && o.iter().any(|p| fits(k, p)))
            .map(|(k, _)| k.clone())
            .collect()
    }
    /// About how many compressed bytes each column needs for these rows, by array. None if the store lists no file sizes.
    #[allow(clippy::type_complexity)]
    pub fn estimate(&self, r: &[Rows], columns: &[String]) -> Option<Vec<(String, Vec<(String, u64)>)>> {
        let z = &self.z;
        let sizes = z.meta["attributes"]["seqzarr"]["integrity"]["sizes"].as_object()?;
        let mut total: BTreeMap<&str, u64> = BTreeMap::new();
        for (f, n) in sizes {
            if let Some((a, _)) = f.split_once("/c/") {
                *total.entry(a).or_default() += n.as_u64()?
            }
        }
        let reads = z.rows("reads/mapq").max(1);
        let touched = |step: usize| {
            let mut last = usize::MAX;
            let mut n = 0;
            for &(a, b) in r.iter().filter(|r| r.0 < r.1) {
                let (x, y) = (a / step, (b - 1) / step);
                n += y - x + 1 - (x == last) as usize;
                last = y
            }
            n
        };
        // arrays that follow the reads, but with their own number of chunks
        let along = |n: f64| {
            let per = reads.div_ceil(RC) as f64 / n; // read chunks per chunk of the array
            if per <= 1.0 {
                return touched(RC) as f64 / reads.div_ceil(RC) as f64;
            }
            touched((per * RC as f64) as usize) as f64 / n
        };
        let mut cells = BTreeSet::new();
        let mut windows = BTreeSet::new();
        for &(a, b) in r.iter().filter(|r| r.0 < r.1) {
            let (x, y) = (self.ptr.cell(a), self.ptr.edge(b));
            cells.extend(x / 1024..=y / 1024);
            windows.extend(x / self.ns..=(y - 1) / self.ns)
        }
        let one = |a: &str| -> u64 {
            let t = total.get(a).copied().unwrap_or(0) as f64;
            let n = z.rows(a).div_ceil(z.chunk_rows(a)).max(1) as f64;
            let dim = z.arr(a)["dimension_names"][0].as_str().unwrap_or("");
            let part = match dim {
                "read" => touched(z.chunk_rows(a)) as f64 / n,
                "cell_edge" => cells.len() as f64 / n,
                "ref_pos" => (windows.len() * self.window) as f64 / (z.rows(a) as f64),
                "site" | "patch" | "genome_block_edge" => windows.len() as f64 / self.nw as f64,
                "code_byte" | "cigar_edge" => 1.0,
                _ if a.starts_with("models/") => 1.0,
                _ => along(n),
            };
            if r.iter().all(|r| r.0 >= r.1) {
                return 0;
            }
            if t <= SMALL as f64 {
                return t as u64; // fetched whole
            }
            (t * part.max(1.0 / n).min(1.0)) as u64
        };
        Some(
            columns
                .iter()
                .map(|c| (c.clone(), self.sources(c).into_iter().map(|a| (a.clone(), one(&a))).collect()))
                .collect(),
        )
    }
    /// Read what a column needs for rows a..b, for its side effect on the chunk store.
    fn touch(&self, column: &str, a: usize, b: usize) {
        let l = self.z.arr("reads/qual")["shape"][1].as_u64().unwrap() as usize;
        match column {
            "seq" => drop(self.seq_matrix(a, b, l)),
            "sequence" => {
                self.seq_matrix(a, b, l);
                self.ambiguous(a, b);
            }
            "seq_original" => {
                let mut c = self.clone();
                c.original = true;
                drop(c.seq_matrix(a, b, l))
            }
            "ref_pos" => drop(self.ref_positions(a, b, l)),
            "end" | "cigar" => self.z.warm(&[("reads/cigar_id", a, b)]),
            "qual" => self.z.warm(&[("reads/qual", a, b)]),
            "mapq" => self.z.warm(&[("reads/mapq", a, b)]),
            "length" => self.z.warm(&[("reads/length", a, b)]),
            "corrected" | "n_corrected" => self.z.warm(&[("corrections/count", a, b)]),
            _ => {
                if let Some(t) = column.strip_prefix("tag_") {
                    self.int_tag(t, a, b);
                }
            }
        }
    }
    /// BAM records of the given rows, all of one sample.
    pub fn export_rows(&self, r: &[Rows], sample: usize, out: &Path) {
        let (h, refs) = self.header(sample);
        let mut w = Writer::create(out, &h, &refs);
        let mut cells: Vec<(usize, Vec<Rows>)> = vec![];
        for &(a, b) in r.iter().filter(|r| r.0 < r.1) {
            for c in self.ptr.cell(a)..self.ptr.edge(b) {
                let part = (a.max(self.ptr.at(c)), b.min(self.ptr.at(c + 1)));
                if part.0 < part.1 {
                    assert!(c % self.ns == sample, "rows of another sample");
                    match cells.last_mut() {
                        Some(l) if l.0 == c => l.1.push(part),
                        _ => cells.push((c, vec![part])),
                    }
                }
            }
        }
        for batch in cells.chunks(rayon::current_num_threads() * 2) {
            let recs: Vec<Vec<Vec<u8>>> = batch
                .par_iter()
                .map(|(c, parts)| {
                    // names and mates are resolved within a whole cell
                    let from = self.ptr.at(*c);
                    let mut all = self.rows(c / self.ns, from, self.ptr.at(c + 1));
                    parts.iter().flat_map(|p| p.0..p.1).map(|i| std::mem::take(&mut all[i - from])).collect()
                })
                .collect();
            for r in recs {
                w.push(&r)
            }
        }
        w.finish()
    }
}

/// Save rows of a store as a smaller store. The chunks under the selection are copied as they are, a few at a time, so
/// neither the size of the source nor that of the selection has to fit in memory. `bam` adds what BAM export needs.
/// An interrupted run continues where it stopped. Returns the bytes of the new store.
#[allow(clippy::too_many_arguments)]
pub fn save(
    from: &Path,
    fasta: Option<&Path>,
    access: &Access,
    rows: &[Rows],
    columns: &[String],
    bam: bool,
    out: &Path,
    progress: impl Fn(usize, usize) + Sync,
) -> u64 {
    crate::append::spare([from], out);
    crate::append::outside(from, out);
    let rows = join(rows.iter().copied());
    let spool = PathBuf::from(format!("{}.part", out.to_string_lossy().trim_end_matches('/')));
    let log = Log::open(&spool, "part").unwrap_or_else(|e| panic!("cannot write to {}: {e}", spool.display()));
    let access = Access { cache_bytes: Some(64 << 20), cache_dir: None, ..access.clone() };
    let j = Joined::from_reader(Reader::open_with(from, &access, Some(log)), fasta);
    let z = &j.parts[0].z;
    // a spool of another selection of the same store is still useful; one of another store is not
    let id = spool.join("part-store.txt");
    match std::fs::read_to_string(&id) {
        Ok(t) if t == z.id => {}
        Ok(_) => panic!("{} holds an unfinished download of another store: delete it first", spool.display()),
        Err(_) => std::fs::write(&id, &z.id).unwrap(),
    }
    let far = z.far.as_ref().unwrap();
    // one of these reads all that the others need
    let covers = |x: &str| match x {
        "sequence" => &["seq", "seq_original"][..],
        "seq" => &["seq_original"],
        "end" | "cigar" | "reverse" | "flag" | "mate_fwd" => &["seq", "sequence", "seq_original", "ref_pos"],
        "n_corrected" => &["corrected"],
        _ => &[],
    };
    let visit: Vec<&String> =
        columns.iter().filter(|x| !columns.iter().any(|y| covers(x).contains(&y.as_str()))).collect();
    let split = j.split(&rows);
    let total = rows.iter().map(|r| r.1 - r.0).sum();
    let done = AtomicUsize::new(0);
    let mut windows = BTreeSet::new();
    for (i, rows) in &split {
        let c = &j.parts[*i];
        for &(a, b) in rows {
            windows.extend((c.ptr.cell(a)..c.ptr.edge(b)).map(|k| (k / c.ns) as u32))
        }
    }
    j.run(|| {
        for (i, rows) in &split {
            gather(&j.parts[*i], rows, &visit, bam, &|n| progress(done.fetch_add(n, Relaxed) + n, total))
        }
        // the edges of every selected window, for later selections inside this one
        for c in &j.parts {
            for p in windows.iter().flat_map(|&w| [w as usize * c.ns, (w as usize + 1) * c.ns]) {
                c.ptr.at(p);
            }
        }
    });
    let mut chunks: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (p, n) in far.watched() {
        chunks.entry(p.to_string()).or_default().push(n as usize)
    }
    let mut st = Store::create(out, Profile::Fast);
    let w: Vec<u8> = windows.iter().flat_map(|w| w.to_le_bytes()).collect();
    for c in &j.parts {
        let inside = &c.z.inside;
        if !inside.is_empty() {
            let mut a = c.z.meta["attributes"].clone();
            a["seqzarr"]["selection"] = json!({});
            // the root lists the files of all batches
            a["seqzarr"]["integrity"] = json!({"content_id":c.content_id()});
            st.group(inside.trim_end_matches('/'), a)
        }
        for (p, m) in c.z.meta["consolidated_metadata"]["metadata"].as_object().unwrap() {
            if p.split('/').next() == Some("proteins") {
                continue; // a selection of reads leaves them out
            }
            let p = format!("{inside}{p}");
            if m["node_type"] == "group" {
                st.group(&p, m["attributes"].clone())
            } else {
                let read =
                    |k: usize| far.log.as_ref().unwrap().get(&(p.as_str().into(), k as u64)).expect("spooled chunk");
                st.copy(&p, m, chunks.get(&p).map_or(&[][..], |v| v), &read)
            }
        }
        let name = format!("{inside}selection/windows");
        let what = json!({"long_name":"genome windows with saved reads"});
        let mut a = Arr::new(&name, "uint32", None, 65536, Kind::Plain, json!(0), &["saved_window"], what);
        a.push(&st, &w);
        a.close(&mut st);
    }
    let r: Vec<u8> = rows.iter().flat_map(|r| [r.0 as u64, r.1 as u64]).flat_map(|x| x.to_le_bytes()).collect();
    let what = json!({"long_name":"saved rows of the read table: start, end, start, end, ..."});
    let mut a = Arr::new("selection/rows", "uint64", None, 65536, Kind::Plain, json!(0), &["saved_edge"], what);
    a.push(&st, &r);
    a.close(&mut st);
    for c in &j.parts {
        st.group(&format!("{}selection", c.z.inside), json!({}))
    }
    let mut attrs = z.meta["attributes"].clone();
    attrs["seqzarr"]["selection"] =
        json!({"source":public(&from.to_string_lossy()),"reads":total,"columns":columns,"bam":bam});
    let n = st.finish_copy(attrs);
    drop(j);
    for e in std::fs::read_dir(&spool).into_iter().flatten().flatten() {
        if e.file_name().to_string_lossy().starts_with("part-") {
            let _ = std::fs::remove_file(e.path());
        }
    }
    let _ = std::fs::remove_dir(&spool);
    n
}

/// Read what the columns need for these rows of one part, a few pieces at a time, for the side effect on the chunk store.
fn gather(c: &Cohort, rows: &[Rows], visit: &[&String], bam: bool, tell: &(dyn Fn(usize) + Sync)) {
    let z = &c.z;
    let mut steps: Vec<Rows> = vec![];
    for g in groups(rows) {
        let (mut a, b) = (g[0].0, g[g.len() - 1].1);
        while a < b {
            let e = ((a / (RC * 8) + 1) * RC * 8).min(b);
            steps.push((a, e));
            a = e
        }
    }
    let edges: Vec<String> = z.meta["consolidated_metadata"]["metadata"]
        .as_object()
        .unwrap()
        .iter()
        .filter(|(_, m)| m["dimension_names"][0] == "read_chunk")
        .map(|(k, _)| k.clone())
        .collect();
    let wanted = |a: usize, b: usize| rows.iter().map(|r| r.1.min(b).saturating_sub(r.0.max(a))).sum();
    for batch in steps.chunks(8) {
        batch.par_iter().for_each(|&(a, b)| {
            let mut w: Vec<(&str, usize, usize)> = edges.iter().map(|p| (&p[..], a / RC, b / RC + 2)).collect();
            w.push(("reads/cigar_id", a, b));
            z.warm(&w);
            c.place(a, b);
            for x in visit {
                c.touch(x, a, b)
            }
            if bam {
                for k in c.ptr.cell(a)..c.ptr.edge(b) {
                    c.rows(k / c.ns, c.ptr.at(k), c.ptr.at(k + 1));
                }
            }
            tell(wanted(a, b))
        })
    }
    if bam {
        let mut samples = BTreeSet::new();
        for &(a, b) in rows {
            samples.extend((c.ptr.cell(a)..c.ptr.edge(b)).map(|k| k % c.ns))
        }
        for s in samples {
            c.header(s);
        }
    }
}

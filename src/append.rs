//! Adding samples to a store. The new samples become a batch: a complete set of arrays in `batches/` inside the store.
//! Nothing that is stored already is changed. The root metadata comes last and in one step, so an append that is
//! interrupted leaves the store as it was.
use crate::{
    convert::*,
    ingest::{ingest, Files},
    joined::Joined,
    zarr::*,
};
use serde_json::{json, Value};
use std::{
    fs,
    path::{Path, PathBuf},
};

/// A batch that is being written.
pub struct Batch<'a> {
    pub store: &'a Path,
    pub known: &'a Joined,
    /// Where it is written until it is complete. Removed again after an error.
    pub folder: PathBuf,
}
impl Drop for Batch<'_> {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.folder);
        let _ = fs::remove_dir(self.folder.parent().unwrap()); // only when it is empty
    }
}
pub enum Input {
    Bams(Vec<PathBuf>),
    /// Names and files.
    Fastq(Vec<String>, Vec<Files>),
}
impl Input {
    pub fn files(&self) -> Vec<&Path> {
        match self {
            Input::Bams(b) => b.iter().map(|x| x.as_path()).collect(),
            Input::Fastq(_, p) => p.iter().flat_map(|p| [Some(p.0.as_path()), p.1.as_deref()]).flatten().collect(),
        }
    }
    fn samples(&self) -> Vec<String> {
        match self {
            Input::Bams(b) => b.iter().map(|b| stem(b)).collect(),
            Input::Fastq(n, _) => n.clone(),
        }
    }
    /// Write the samples. Returns the size of every array, and for FASTQ how many reads were placed, and how many there are.
    pub fn store(&self, to: Target, o: &Opts) -> (Vec<(String, usize)>, usize, usize) {
        match self {
            Input::Bams(b) => (convert(b, to, o), 0, 0),
            Input::Fastq(n, p) => ingest(p, n, to, o),
        }
    }
}

/// Absolute path without links. The last parts of it need not exist.
fn real(p: &Path) -> PathBuf {
    let p = std::path::absolute(p).unwrap_or(p.into());
    let mut rest = vec![];
    let mut at = p.as_path();
    loop {
        if let Ok(r) = at.canonicalize() {
            return rest.iter().rev().fold(r, |r, x| r.join(x));
        }
        match (at.file_name(), at.parent()) {
            (Some(n), Some(up)) => {
                rest.push(n);
                at = up
            }
            _ => return p,
        }
    }
}
/// Refuse to write where an input lies: over it, or over a folder that holds it.
pub fn spare<'a>(inputs: impl IntoIterator<Item = &'a Path>, out: &Path) {
    let to = real(out);
    for p in inputs {
        if !crate::remote::is_link(&p.to_string_lossy()) && real(p).starts_with(&to) {
            panic!("{} is an input, and writing {} would destroy it: choose another output", p.display(), out.display())
        }
    }
}
/// Refuse to write a file into a folder that is an input, such as a BAM into the store it is made from.
pub fn outside(store: &Path, out: &Path) {
    let inside = !crate::remote::is_link(&store.to_string_lossy()) && real(out).starts_with(real(store));
    assert!(!inside, "{} is inside the store {}: choose another output", out.display(), store.display())
}

/// The options that make new samples like those in the store, as on the command line.
fn like(known: &Joined) -> (Vec<String>, bool) {
    let a = &known.parts[0].z.meta["attributes"]["seqzarr"];
    let asked = &a["asked"];
    let (policy, correct) = if asked.is_object() {
        (&asked["quality_policy"], asked["correct"].as_f64())
    } else {
        (&a["quality_policy"], a["base_correction"]["min_probability"].as_f64())
    };
    let mut o =
        vec![format!("--qual={}", policy.as_str().expect("quality policy")), format!("--window={}", a["window"])];
    o.push(correct.map_or("--no-correct".into(), |p| format!("--correct={p}")));
    let drop: Vec<&str> = a["dropped_tags"].as_array().into_iter().flatten().filter_map(|x| x.as_str()).collect();
    o.push(format!("--drop-tags={}", drop.join(",")));
    let mut on = |yes: bool, flag: &str| {
        if yes {
            o.push(flag.into())
        }
    };
    let codec = known.parts[0].z.arr("reads/qual")["codecs"][0]["configuration"]["codecs"].to_string();
    on(codec.contains("\"seqzarr.qual\""), "--archive");
    on(!codec.contains("seqzarr."), "--open");
    on(a["read_names"] == "exact", "--exact-names");
    on(asked["consensus"] == true, "--consensus");
    on(a["base_correction"]["undo_log"] == false, "--no-undo");
    on(a["dropped_duplicates"].is_array(), "--drop-duplicates");
    (o, asked["by_depth"] == true)
}

/// Add samples to a store. `more` are options that do not come from the store, such as the folder for temporary files.
pub fn append(
    store: &Path,
    fasta: Option<&Path>,
    input: &Input,
    more: &[String],
) -> (Vec<(String, usize)>, usize, usize) {
    let root = store.join("zarr.json");
    assert!(
        !crate::remote::is_link(&store.to_string_lossy()) && !store.is_file(),
        "{} is a link or a packed store, and samples can be appended only to a folder on this computer. Append there, then \
         pack or upload it again",
        store.display()
    );
    let before = fs::read(&root).unwrap_or_else(|e| panic!("cannot open the store {}: {e}", store.display()));
    let known = Joined::open(store, fasta);
    spare(input.files(), store);
    let info = &known.parts[0].z.meta["attributes"]["seqzarr"];
    assert!(info["selection"].is_null(), "{} is a saved selection: append to the whole store", store.display());
    let samples: Vec<String> = input.samples();
    for (i, s) in samples.iter().enumerate() {
        assert!(!known.samples.contains(s), "the store has a sample {s} already");
        assert!(!samples[..i].contains(s), "two of the new samples are called {s}")
    }
    let (mut args, by_depth) = like(&known);
    args.extend(more.iter().cloned());
    let mut o = crate::cli::opts(&args, &|| known.parts[known.parts.len() - 1].rf.reference());
    o.auto_fallback = by_depth;
    let all = store.join("batches");
    for e in fs::read_dir(&all).into_iter().flatten().flatten() {
        if e.file_name().to_string_lossy().starts_with(PART) {
            eprintln!(
                "note: {} is left from an append that did not finish. Delete it, unless another append is running now",
                e.path().display()
            )
        }
    }
    let batch = Batch { store, known: &known, folder: all.join(format!("{PART}{}", std::process::id())) };
    let r = input.store(Target::Append(&batch), &o);
    let meta: Value = serde_json::from_slice(&fs::read(batch.folder.join("zarr.json")).unwrap()).unwrap();
    // the name has a hash of the content, so that chunks that were cached from a link never belong to another batch
    let id = blake3::hash(meta["attributes"]["seqzarr"]["integrity"]["files"].to_string().as_bytes()).to_hex();
    let name = format!("batches/{:04}-{}", known.parts.len(), &id[..8]);
    let now = fs::read(&root).unwrap_or_default();
    assert!(
        now == before,
        "{} was changed while these samples were being prepared, so they were not added: append them again",
        store.display()
    );
    let to = store.join(&name);
    let _ = fs::remove_dir_all(&to); // the same samples, from an append that stopped just before it was listed
    fs::rename(&batch.folder, &to).unwrap_or_else(|e| panic!("cannot write {}: {e}", to.display()));
    list(&root, &before, &name, meta).unwrap_or_else(|e| {
        let _ = fs::remove_dir_all(&to);
        panic!("cannot write {}: {e}", root.display())
    });
    r
}
const PART: &str = "part-";
/// Add a finished batch to the root metadata.
fn list(root: &Path, before: &[u8], name: &str, batch: Value) -> std::io::Result<()> {
    let mut m: Value = serde_json::from_slice(before)?;
    let a = &mut m["attributes"]["seqzarr"];
    // the versions so far all compare like text
    let of = |v: &Value| v["version"].as_str().unwrap_or("").to_string();
    a["version"] = json!([of(a), of(&batch["attributes"]["seqzarr"]), BATCHES.into()].into_iter().max());
    match a["batches"].as_array_mut() {
        Some(b) => b.push(json!(name)),
        None => a["batches"] = json!([name]),
    }
    let all = m["consolidated_metadata"]["metadata"].as_object_mut().unwrap();
    if !all.contains_key("batches") {
        let g = group(&json!({}));
        fs::write(root.with_file_name("batches").join("zarr.json"), serde_json::to_vec_pretty(&g)?)?;
        all.insert("batches".into(), g);
    }
    attach(root, m, name, batch)
}
fn group(attrs: &Value) -> Value {
    json!({"zarr_format":3,"node_type":"group","attributes":attrs})
}
/// Replace the root metadata by `m`, with the finished store in folder `name` as a group. `part` is the metadata of that store.
pub fn attach(root: &Path, mut m: Value, name: &str, part: Value) -> std::io::Result<()> {
    let all = m["consolidated_metadata"]["metadata"].as_object_mut().unwrap();
    all.insert(name.into(), group(&part["attributes"]));
    for (k, v) in part["consolidated_metadata"]["metadata"].as_object().unwrap() {
        all.insert(format!("{name}/{k}"), v.clone());
    }
    let new = root.with_file_name(format!("zarr.json.{PART}{}", std::process::id()));
    let write = || {
        let mut f = fs::File::create(&new)?;
        std::io::Write::write_all(&mut f, &serde_json::to_vec(&m)?)?;
        f.sync_all()?;
        fs::rename(&new, root)
    };
    write().inspect_err(|_| drop(fs::remove_file(&new)))
}

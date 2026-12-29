//! Genomes kept on this computer under a name, such as `rat`, and which of them the reads of a FASTQ file are from.
use crate::{ingest::Fastq, map::syncmers, store::*};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::{
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
};

/// One in this many syncmers of a genome is kept to recognise it: about 1.5 MB for a mammal.
const SPARSE: u64 = 2000;
/// Reads of a sample that are looked at.
const READS: usize = 100_000;
/// Distinct syncmers needed to judge a sample or to recognise a genome.
pub const ENOUGH: usize = 50;
/// A genome is chosen when it has at least this share of a sample's syncmers, and leads the next one by at least `LEAD`.
const SHARE: f64 = 0.6;
const LEAD: f64 = 0.08;
/// Bases per compressed piece.
const PIECE: usize = 1 << 22;

/// Where the genomes are kept. The variable SEQZARR_GENOMES names another folder.
pub fn folder() -> PathBuf {
    let var = |k: &str| std::env::var_os(k).filter(|v| !v.is_empty()).map(PathBuf::from);
    if let Some(p) = var("SEQZARR_GENOMES") {
        return p;
    }
    let base = if cfg!(windows) {
        var("LOCALAPPDATA")
    } else if cfg!(target_os = "macos") {
        var("HOME").map(|h| h.join("Library/Application Support"))
    } else {
        var("XDG_DATA_HOME").or_else(|| var("HOME").map(|h| h.join(".local/share")))
    };
    base.expect("no home folder: set SEQZARR_GENOMES to a folder for genomes").join("seqzarr").join("genomes")
}
fn part(name: &str, end: &str) -> PathBuf {
    folder().join(format!("{name}.{end}"))
}
/// The FASTA file of a genome that is kept under this name.
pub fn find(name: &Path) -> Option<PathBuf> {
    let name = name.to_str().filter(|n| valid(n))?;
    part(name, "json").is_file().then(|| part(name, "fa.zst"))
}
fn valid(name: &str) -> bool {
    let plain = |c: char| c.is_ascii_alphanumeric() || "._-".contains(c);
    name.starts_with(|c: char| c.is_ascii_alphanumeric()) && name.chars().all(plain) && name != "auto"
}
/// What is known about each genome: name, bases, contigs and source.
pub fn list() -> Vec<Value> {
    let files = fs::read_dir(folder()).into_iter().flatten().flatten().map(|f| f.path());
    let info = files.filter(|p| p.extension().is_some_and(|e| e == "json"));
    let mut all: Vec<Value> = info.filter_map(|p| serde_json::from_slice(&fs::read(p).ok()?).ok()).collect();
    all.sort_by_key(|g| g["name"].as_str().unwrap_or("").to_string());
    all
}
pub fn names() -> Vec<String> {
    list().iter().filter_map(|g| g["name"].as_str().map(String::from)).collect()
}
/// Syncmers of some bases that belong to the sparse sample.
fn sample(s: &[u8], out: &mut Vec<u64>) {
    syncmers(s, |_, h, _| {
        if h < u64::MAX / SPARSE {
            out.push(h)
        }
    })
}
fn distinct(mut v: Vec<u64>) -> Vec<u64> {
    v.par_sort_unstable();
    v.dedup();
    v
}

/// Keep a FASTA file, plain or compressed, on disk or behind a link, under a name.
pub fn add(name: &str, from: &str) -> Value {
    assert!(
        valid(name),
        "{name:?} cannot be the name of a genome: use letters, digits, - _ and . only, and not \"auto\""
    );
    assert!(
        find(Path::new(name)).is_none(),
        "there is a genome {name} already: choose another name, or remove it first with `seqzarr genome remove {name}`"
    );
    let raw = if crate::remote::is_link(from) {
        let (mut f, size) = crate::remote::Tail::open(from).unwrap_or_else(|e| panic!("{e}"));
        let mut raw = Vec::with_capacity(size as usize);
        f.read_to_end(&mut raw).unwrap_or_else(|e| panic!("{}: {e}", crate::remote::public(from)));
        raw
    } else {
        fs::read(from).unwrap_or_else(|e| panic!("{from}: {e}"))
    };
    let mut text = fasta_text(raw, Path::new(crate::remote::public(from)));
    // lower case marks repeats, which nothing here uses, and takes space
    let contigs: Vec<(usize, Vec<u64>)> = records(&text, |_, body| {
        let s: Vec<u8> = body.iter().filter(|b| !b.is_ascii_whitespace()).map(base).collect();
        let mut v = vec![];
        sample(&s, &mut v);
        (s.len(), v)
    });
    let bases: usize = contigs.iter().map(|c| c.0).sum();
    assert!(bases > 0, "{from} holds no bases");
    let n = contigs.len();
    let marks = distinct(contigs.into_iter().flat_map(|c| c.1).collect());
    upper(&mut text);
    let dir = folder();
    let fail = |p: &Path, e: std::io::Error| -> ! { panic!("cannot write {}: {e}", p.display()) };
    fs::create_dir_all(&dir).unwrap_or_else(|e| fail(&dir, e));
    let write = |end: &str, f: &dyn Fn(&mut fs::File) -> std::io::Result<()>| {
        // under another name until it is complete
        let (to, tmp) = (part(name, end), part(name, &format!("{end}.tmp-{}", std::process::id())));
        let done = fs::File::create(&tmp).and_then(|mut x| f(&mut x)).and_then(|_| fs::rename(&tmp, &to));
        if let Err(e) = done {
            let _ = fs::remove_file(&tmp);
            fail(&to, e)
        }
    };
    write("fa.zst", &|f| {
        for some in text.chunks(PIECE * 32) {
            let z: Vec<_> = some.par_chunks(PIECE).map(|x| zstd::bulk::compress(x, 1)).collect();
            for x in z {
                f.write_all(&x?)?
            }
        }
        Ok(())
    });
    write("marks", &|f| f.write_all(&marks.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()));
    let source = if crate::remote::is_link(from) {
        crate::remote::public(from).to_string()
    } else {
        std::path::absolute(from).map_or(from.into(), |p| p.to_string_lossy().to_string())
    };
    let info = json!({"name":name,"bases":bases,"contigs":n,"source":source,"marks":marks.len()});
    write("json", &|f| f.write_all(info.to_string().as_bytes())); // last: with it the genome counts as there
    info
}
/// Upper case, except in header lines.
fn upper(text: &mut [u8]) {
    let mut head = false;
    let mut start = true;
    for b in text {
        head = if start { *b == b'>' } else { head };
        start = *b == b'\n';
        if !head {
            b.make_ascii_uppercase()
        }
    }
}
pub fn remove(name: &str) {
    assert!(find(Path::new(name)).is_some(), "{}", unknown(name));
    for end in ["json", "marks", "fa.zst"] {
        let p = part(name, end);
        fs::remove_file(&p).unwrap_or_else(|e| panic!("cannot remove {}: {e}", p.display()))
    }
}
/// Message for a genome that is neither a file nor a name.
pub fn unknown(name: &str) -> String {
    let have = names();
    let have = if have.is_empty() { "none yet".into() } else { have.join(", ") };
    format!("{name} is neither a file nor the name of a genome on this computer ({have}). Add one with `seqzarr genome add NAME FASTA`")
}

/// The share of a sample's distinct syncmers that each genome has, best first, and how many there were to judge by.
pub fn compare(fastq: &Path, marks: &[(String, Vec<u64>)]) -> (Vec<(String, f64)>, usize) {
    let mut f = Fastq::open(fastq);
    let mut v = vec![];
    let mut left = READS;
    while left > 0 {
        let b = f.batch(left.min(10_000));
        if b.len() == 0 {
            break;
        }
        for i in 0..b.len() {
            sample(&b.line(i, 1).iter().map(base).collect::<Vec<u8>>(), &mut v)
        }
        left -= b.len()
    }
    let v = distinct(v);
    let share = |m: &[u64]| v.iter().filter(|h| m.binary_search(h).is_ok()).count() as f64 / v.len().max(1) as f64;
    let mut r: Vec<(String, f64)> = marks.iter().map(|(n, m)| (n.clone(), share(m))).collect();
    r.sort_by(|a, b| b.1.total_cmp(&a.1));
    (r, v.len())
}
/// Names and syncmers of all genomes that can be recognised.
pub fn marks() -> Vec<(String, Vec<u64>)> {
    let read = |n: String| {
        let p = part(&n, "marks");
        let b = fs::read(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
        (n, b.chunks_exact(8).map(|x| u64::from_le_bytes(x.try_into().unwrap())).collect::<Vec<u64>>())
    };
    names().into_iter().map(read).filter(|x| x.1.len() >= ENOUGH).collect()
}
fn clear(r: &[(String, f64)], n: usize) -> bool {
    let next = r.get(1).map_or(0.0, |x| x.1);
    n >= ENOUGH && r.first().is_some_and(|x| x.1 >= SHARE && x.1 - next >= LEAD)
}
/// "rat 88%, mouse 16%"
fn words(r: &[(String, f64)]) -> String {
    r.iter().take(2).map(|x| format!("{} {:.0}%", x.0, 100.0 * x.1)).collect::<Vec<_>>().join(", ")
}
/// The genome that samples are from. Stops when none fits clearly, or when samples are from different ones. `files` holds
/// the first file of each sample.
pub fn guess(samples: &[String], files: &[&Path]) -> Value {
    let marks = marks();
    let name_it = "Name the genome instead of \"auto\"";
    assert!(!marks.is_empty(), "no genome is kept on this computer yet, so none can be recognised. {name_it}, or add one with `seqzarr genome add NAME FASTA`");
    let all: Vec<_> = files.par_iter().map(|f| compare(f, &marks)).collect();
    let mut best: Option<usize> = None;
    let mut unsure = vec![];
    for (i, (r, n)) in all.iter().enumerate() {
        if !clear(r, *n) {
            unsure.push(format!("{} ({})", samples[i], if *n < ENOUGH { "too few reads".into() } else { words(r) }));
            continue;
        }
        let k = *best.get_or_insert(i);
        assert!(
            all[k].0[0].0 == r[0].0,
            "sample {} looks like {} and sample {} like {}: put them into separate stores, or name the genome",
            samples[k],
            all[k].0[0].0,
            samples[i],
            r[0].0
        );
    }
    let list = unsure.iter().take(5).cloned().collect::<Vec<_>>().join("; ")
        + &if unsure.len() > 5 { format!("; and {} more", unsure.len() - 5) } else { String::new() };
    let Some(k) = best else {
        panic!("cannot tell which genome the reads are from: {list}. {name_it}, or add the right one with `seqzarr genome add NAME FASTA`")
    };
    let r = &all[k].0;
    eprintln!("genome: {}, recognised from the reads (21-mers found: {})", r[0].0, words(r));
    if !unsure.is_empty() {
        eprintln!("warning: not clearly from {}: {list}", r[0].0)
    }
    let round = |x: f64| (x * 1000.0).round() / 1000.0;
    json!({"name":r[0].0,"chosen":"from the reads","found":round(r[0].1),"next":r.get(1).map(|x| json!({"name":x.0,"found":round(x.1)}))})
}

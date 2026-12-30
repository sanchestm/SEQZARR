//! Guess the platform from the first 2,000 reads and pick an encoding preset.
//! A preset is only an expectation: the encoder checks every read and falls back when one does not fit.
use serde_json::{json, Value};
use std::{
    collections::BTreeSet,
    io::{BufRead, BufReader},
    path::Path,
};
const N: usize = 2000;
fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}
fn scheme(n: &str) -> &'static str {
    // more fields may follow, such as a barcode or UMI
    if crate::names::parts(n.as_bytes()).is_some() {
        "illumina"
    } else if n.len() == 36 && n.as_bytes()[8] == b'-' && n.as_bytes()[13] == b'-' {
        "nanopore_uuid"
    } else if n.starts_with('m') && n.split('/').nth(1).is_some_and(digits) {
        "pacbio_zmw"
    } else if ["SRR", "ERR", "DRR"].iter().any(|p| n.starts_with(p)) && n.split('.').nth(1).is_some_and(digits) {
        "sra_serial"
    } else {
        "other"
    }
}
/// Instrument-ID prefixes are a convention, not a standard, so this is a label and never changes decoding.
fn model(id: &str) -> &'static str {
    for (p, m) in [
        ("LH", "NovaSeq X"),
        ("VH", "NextSeq 1000/2000"),
        ("NS", "NextSeq 500"),
        ("NB", "NextSeq 550"),
        ("MN", "MiniSeq"),
        ("FS", "iSeq"),
        ("HWI", "HiSeq or GA"),
        ("A", "NovaSeq 6000"),
        ("M", "MiSeq"),
        ("K", "HiSeq 3000/4000"),
        ("J", "HiSeq 3000/4000"),
        ("E", "HiSeq X"),
        ("D", "HiSeq 2500"),
    ] {
        if id.strip_prefix(p).is_some_and(|r| r.starts_with(|c: char| c.is_ascii_digit() || c == '-')) {
            return m;
        }
    }
    "unknown"
}
pub fn detect(p: &Path) -> Value {
    let mut names = vec![];
    let mut lens = vec![];
    let mut q: BTreeSet<u8> = BTreeSet::new();
    let mut pl = String::new();
    if p.extension().is_some_and(|e| e == "bam") {
        let b = crate::bam::read_n(p, N);
        pl = b
            .header
            .split("\tPL:")
            .nth(1)
            .map_or(String::new(), |x| x.split(['\t', '\n']).next().unwrap().to_lowercase());
        for r in &b.recs {
            let v = crate::bam::view(r);
            names.push(String::from_utf8_lossy(v.name).to_string());
            lens.push(v.seq.len());
            q.extend(v.qual)
        }
    } else {
        let f = BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(p).unwrap()));
        for (i, l) in f.lines().map_while(Result::ok).take(4 * N).enumerate() {
            match i % 4 {
                0 => names.push(
                    l[1..].split_whitespace().next().unwrap().trim_end_matches("/1").trim_end_matches("/2").to_string(),
                ),
                3 => {
                    lens.push(l.len());
                    q.extend(l.bytes().map(|b| b - 33))
                }
                _ => {}
            }
        }
    }
    let s: BTreeSet<&str> = names.iter().map(|n| scheme(n)).collect();
    let s = if s.len() == 1 { *s.first().unwrap() } else { "other" };
    let mx = *lens.iter().max().unwrap_or(&0);
    let long = mx > 1000 || s == "nanopore_uuid" || s == "pacbio_zmw";
    q.remove(&255);
    json!({"file":p.file_name().unwrap().to_string_lossy(),"platform":match s { "illumina" => "illumina", "nanopore_uuid" => "nanopore", "pacbio_zmw" => "pacbio", _ => if pl.is_empty() { "unknown" } else { &pl } },"instrument":if s == "illumina" { model(names[0].split(':').next().unwrap()) } else { "unknown" },"names":s,
        "read_length":[lens.iter().min(), mx],"quality_levels":q.len(),"layout":if long {"long"} else {"short"},"quality_bits_open_profile":match q.len() { 0 => 0, 1..=4 => 2, _ => 8 }})
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn names() {
        assert_eq!(scheme("A00111:245:HGKNTDMXX:1:1101:3206:1000"), "illumina");
        assert_eq!(scheme("A00953:161:HLGVKDSXY:3:1101:6442:14779:CAAGCTTG:TTTGTGTACCCT-ACAGTTAG"), "illumina");
        assert_eq!(scheme("SRR6357070.25017281"), "sra_serial");
        assert_eq!(scheme("5e9eb7c7-33f1-4113-8796-acdbbb5e630c"), "nanopore_uuid");
        assert_eq!(scheme("m64014_190506_005857/85/46658_49177"), "pacbio_zmw");
        assert_eq!(scheme("normal#21#251697#3938"), "other");
        assert_eq!(model("A00111"), "NovaSeq 6000");
        assert_eq!(model("MN00100"), "MiniSeq")
    }
}

//! The command line. `run` is also what the Python package calls.
use crate::{
    append::{append, outside, spare, Input},
    bam,
    convert::*,
    genomes,
    joined::Joined,
    proteins::Proteins,
    store::*,
    zarr::*,
};
use std::{
    path::{Path, PathBuf},
    time::Instant,
};
/// Defaults: qualities kept only where they can matter, sequencing errors corrected with an undo log, XA and XS dropped, row numbers as names.
/// --lossless keeps everything but the names; --exact keeps those too.
pub fn opts(a: &[String], genome: &dyn Fn() -> Reference) -> Opts {
    let has = |f: &str| a.iter().any(|x| x == f);
    let text = |k: &str| a.iter().find_map(|x| x.strip_prefix(k)).unwrap_or("").to_string();
    let val = |k: &str, d: usize| a.iter().find_map(|x| x.strip_prefix(k)).map_or(d, |v| v.parse().expect("number"));
    let full = has("--lossless") || has("--exact");
    let q = text("--qual=");
    let c = text("--correct=");
    let mut o = Opts {
        read_len: a.iter().find_map(|x| x.strip_prefix("--read-length=")).map(|x| x.parse().expect("number")),
        auto_fallback: q.is_empty() && c.is_empty() && !has("--correct"),
        shard_bytes: val("--shard-mb=", 512) << 20,
        sort_bytes: val("--sort-mb=", 512) << 20,
        temp: a.iter().find_map(|x| x.strip_prefix("--temp=")).map(PathBuf::from),
        profile: if has("--open") {
            Profile::Open
        } else if has("--archive") {
            Profile::Archive
        } else {
            Profile::Fast
        },
        window: val("--window=", 250_000),
        prior: !has("--no-prior"),
        embed_ref: !has("--ref-external"),
        consensus: has("--consensus"),
        names: has("--exact") || has("--exact-names"),
        quals: true,
        correct: if !c.is_empty() {
            Some(c.parse().expect("probability"))
        } else if has("--correct") || !(full || has("--no-correct")) {
            Some(0.99)
        } else {
            None
        },
        undo_log: !has("--no-undo"),
        policy: Quals::Exact,
        policy_text: "exact".into(),
        drop_tags: if full || has("--keep-tags") { vec![] } else { vec!["XA".into(), "XS".into()] },
        drop_duplicates: has("--drop-duplicates"),
        genome: serde_json::Value::Null,
    };
    if a.iter().any(|x| x.starts_with("--drop-tags=")) {
        o.drop_tags = text("--drop-tags=").split(',').filter(|x| !x.is_empty()).map(|x| x.to_string()).collect()
    }
    let q = if q.is_empty() {
        if full {
            "exact".into()
        } else {
            "auto".to_string()
        }
    } else {
        q
    };
    o.policy_text = q.clone();
    let num = |k: &str, d: u32| q.split(',').find_map(|x| x.strip_prefix(k)).map_or(d, |v| v.parse().expect("number"));
    // exact | auto[,min:3][,below:20] | bins:10,20,30,35 | sites:FILE[,below:N]
    o.policy = if q == "exact" {
        Quals::Exact
    } else if q == "auto" || q.starts_with("auto,") {
        Quals::Auto { min: num("min:", 3), below: num("below:", 0) as u8 }
    } else if let Some(c) = q.strip_prefix("bins:") {
        let e: Vec<u8> = c.split(',').map(|x| x.parse().expect("bin edge")).collect();
        let mut m: Vec<u8> = (0..=255).collect();
        for x in 0..=93u8 {
            let k = e.iter().filter(|&&t| x >= t).count();
            let lo = if k == 0 { 2 } else { e[k - 1] };
            m[x as usize] = if k == e.len() { lo.max(37) } else { ((lo as u16 + e[k] as u16) / 2) as u8 }
        }
        Quals::Bins(m)
    } else if let Some(c) = q.strip_prefix("sites:") {
        let (f, below) = c.split_once(",below:").map_or((c, 0), |(f, n)| (f, n.parse().expect("below:N")));
        Quals::Sites { keep: site_map(Path::new(f), &genome()), below }
    } else {
        panic!("--qual must be exact, auto, bins:... or sites:FILE")
    };
    o
}
/// Proteins into a store of their own, or next to the reads of a finished one.
fn add_proteins(store: &Path, fa: &Path, a: &[String], t: Instant) {
    let has = |f: &str| a.iter().any(|x| x == f);
    let named = [("--open", Profile::Open), ("--archive", Profile::Archive), ("--fast", Profile::Fast)];
    let profile = named.into_iter().find(|x| has(x.0)).map(|x| x.1); // else that of the store
    let mut s = crate::proteins::add(store, fa, profile, !has("--no-map"));
    s.sort_by_key(|x| std::cmp::Reverse(x.1));
    for (k, n) in &s {
        println!("{n:>12}  {k}")
    }
    println!("{:>12}  TOTAL protein arrays in {:.1}s", s.iter().map(|x| x.1).sum::<usize>(), t.elapsed().as_secs_f64())
}
/// Run one command. Returns the exit code; problems are raised as panics with a readable message.
pub fn run(a: &[String]) -> i32 {
    let has = |f: &str| a.iter().any(|x| x == f);
    let pos: Vec<&String> = a.iter().filter(|x| !x.starts_with("--")).collect();
    if pos.iter().any(|p| crate::remote::is_link(p)) {
        // most threads wait for the network, so use more of them than there are cores
        let n = std::thread::available_parallelism().map_or(1, |n| n.get()).max(16);
        let _ = rayon::ThreadPoolBuilder::new().num_threads(n).build_global();
    }
    let t = Instant::now();
    // a mistyped --lossless must not quietly produce a lossy store
    const KNOWN: &[&str] = &[
        "--exact",
        "--lossless",
        "--exact-names",
        "--open",
        "--archive",
        "--no-prior",
        "--ref-external",
        "--consensus",
        "--correct",
        "--no-correct",
        "--no-undo",
        "--keep-tags",
        "--original",
        "--reads",
        "--read-length=",
        "--shard-mb=",
        "--window=",
        "--qual=",
        "--correct=",
        "--drop-tags=",
        "--drop-duplicates",
        "--sort-mb=",
        "--temp=",
        "--fastq",
        "--reference=",
        "--min-quality=",
        "--min-mapq=",
        "--mismatches=",
        "--proteins=",
        "--no-map",
        "--fast",
    ];
    if let Some(x) =
        a.iter().find(|x| x.starts_with("--") && !KNOWN.iter().any(|k| x == k || k.ends_with('=') && x.starts_with(k)))
    {
        eprintln!("unknown option {x}");
        return 2;
    }
    let need = match pos.first().map_or("", |s| s.as_str()) {
        "convert" => 4,
        "append" => 3,
        "ingest" => 6,
        "genome" => 2,
        "export" => 4,
        "fastq" => 4,
        "proteins" | "peptide" | "fasta" => 3,
        "counts" | "find" | "verify" | "read" => 3,
        "check" | "detect" => 2,
        "bench" => 4,
        "depth" => 3,
        "" => 0,
        x => {
            eprintln!("unknown command {x}; run seqzarr without arguments for help");
            return 2;
        }
    };
    if pos.len() < need {
        eprintln!("{} needs more arguments; run seqzarr without arguments for help", pos[0]);
        return 2;
    }
    if has("--drop-duplicates") && (has("--exact") || pos.first().is_none_or(|x| *x != "convert")) {
        eprintln!("--drop-duplicates is for convert, and leaves out reads that --exact promises to keep");
        return 2;
    }
    let proteins = a.iter().find_map(|x| x.strip_prefix("--proteins=")).map(PathBuf::from);
    if let Some(p) = &proteins {
        if !matches!(pos[0].as_str(), "convert" | "ingest") {
            eprintln!(
                "--proteins is for convert and ingest; seqzarr proteins STORE P.fa adds them to a finished store"
            );
            return 2;
        }
        crate::proteins::check(p) // before the reads, which may take hours
    }
    match pos.first().map(|s| s.as_str()) {
        Some("convert" | "ingest" | "append") => {
            let new = pos[0] != "append";
            let (store, rest) = (Path::new(pos[1]), &pos[if new { 3 } else { 2 }..]);
            let input = if pos[0] == "ingest" || has("--fastq") {
                assert!(rest.len().is_multiple_of(3), "FASTQ files are given as NAME R1 R2 for every sample, or NAME R1 - without mates");
                let files = |c: &[&String]| (PathBuf::from(c[1]), (c[2] != "-").then(|| PathBuf::from(c[2])));
                Input::Fastq(rest.chunks(3).map(|c| c[0].clone()).collect(), rest.chunks(3).map(files).collect())
            } else {
                Input::Bams(rest.iter().map(|s| s.into()).collect())
            };
            let (mut s, placed, total) = if new {
                let mut known = serde_json::Value::Null;
                if pos[2] == "auto" {
                    let Input::Fastq(names, files) = &input else {
                        panic!("only ingest can recognise the genome: name the one that the BAMs were aligned to")
                    };
                    let first: Vec<&Path> = files.iter().map(|f| f.0.as_path()).collect();
                    known = genomes::guess(names, &first)
                } else if !Path::new(pos[2]).exists() && genomes::find(Path::new(pos[2])).is_some() {
                    known = serde_json::json!({"name":pos[2],"chosen":"by name"})
                }
                let genome = Path::new(known["name"].as_str().unwrap_or(pos[2]));
                spare(input.files().into_iter().chain([genome]).chain(proteins.as_deref()), store);
                let mut o = opts(a, &|| Reference::fasta(genome));
                o.genome = known.clone();
                input.store(Target::New { genome, out: store }, &o)
            } else {
                let fa = a.iter().find_map(|x| x.strip_prefix("--reference="));
                let own = ["--temp=", "--sort-mb=", "--shard-mb=", "--read-length="];
                let like = ["--fastq", "--reference="];
                let (more, other): (Vec<String>, Vec<String>) =
                    a.iter().filter(|x| x.starts_with("--")).cloned().partition(|x| own.iter().any(|k| x.starts_with(k)));
                if let Some(x) = other.iter().find(|x| !like.iter().any(|k| x.starts_with(k))) {
                    eprintln!("append takes {x} from the store: new samples are stored like the ones that are there");
                    return 2;
                }
                append(store, fa.map(Path::new), &input, &more)
            };
            s.sort_by_key(|x| std::cmp::Reverse(x.1));
            for (k, n) in &s {
                println!("{n:>12}  {k}")
            }
            if total > 0 {
                println!("{total} reads, {:.2}% placed", 100.0 * placed as f64 / total as f64)
            }
            println!("{:>12}  TOTAL arrays in {:.1}s", s.iter().map(|x| x.1).sum::<usize>(), t.elapsed().as_secs_f64());
            if let Some(p) = &proteins {
                add_proteins(Path::new(pos[1]), p, &[], Instant::now())
            }
        }
        Some("proteins") => add_proteins(Path::new(pos[1]), Path::new(pos[2]), a, t),
        Some("fasta") => {
            outside(Path::new(pos[1]), Path::new(pos[2]));
            let p = Proteins::open(Path::new(pos[1]));
            std::fs::write(pos[2], p.fasta()).unwrap_or_else(|e| panic!("cannot write {}: {e}", pos[2]));
            println!("{} proteins in {:.2}s", p.len(), t.elapsed().as_secs_f64())
        }
        Some("peptide") => {
            let p = Proteins::open(Path::new(pos[1]));
            let (ids, r) = (p.ids(), p.find(pos[2].as_bytes()));
            for (i, at) in &r {
                println!("{}\t{}", ids[*i], at + 1)
            }
            println!("{} places among {} proteins in {:.2}s", r.len(), p.len(), t.elapsed().as_secs_f64())
        }
        Some("genome") => match (pos[1].as_str(), pos.len()) {
            ("add", 4) => {
                let g = genomes::add(pos[2], pos[3]);
                println!("{}: {} bases in {} contigs, kept in {}", pos[2], g["bases"], g["contigs"], genomes::folder().display());
                if g["marks"].as_u64() < Some(genomes::ENOUGH as u64) {
                    println!("it is too small to be recognised from reads: name it in ingest")
                }
            }
            ("list", 2) => genomes::list().iter().for_each(|g| {
                let text = |k: &str| g[k].as_str().unwrap_or("").to_string();
                println!("{}\t{} bases\t{} contigs\t{}", text("name"), g["bases"], g["contigs"], text("source"))
            }),
            ("remove", 3) => genomes::remove(pos[2]),
            ("guess", 3..) => {
                let marks = genomes::marks();
                for f in &pos[2..] {
                    let (r, n) = genomes::compare(Path::new(f), &marks);
                    let r: Vec<String> = r.iter().map(|x| format!("{} {:.1}%", x.0, 100.0 * x.1)).collect();
                    println!("{f}\t{}\t{n} 21-mers", r.join(", "))
                }
            }
            _ => {
                eprintln!("seqzarr genome add NAME FASTA | list | remove NAME | guess FASTQ...");
                return 2;
            }
        },
        Some("counts") => {
            spare([Path::new(pos[1])], Path::new(pos[2]));
            outside(Path::new(pos[1]), Path::new(pos[2]));
            let c = Joined::open(Path::new(pos[1]), pos.get(3).map(|p| Path::new(p.as_str())));
            let g = |k: &str, d: u8| a.iter().find_map(|x| x.strip_prefix(k)).map_or(d, |v| v.parse().expect("number"));
            let (s, n) = crate::counts::counts(
                &c,
                Path::new(pos[2]),
                g("--min-quality=", 20),
                g("--min-mapq=", 20),
                has("--reads"),
            );
            println!("{s} sites x {} samples from {n} observations in {:.2}s", c.samples.len(), t.elapsed().as_secs_f64())
        }
        Some("find") => {
            let c = Joined::open(Path::new(pos[1]), None);
            let q: Vec<u8> = pos[2]
                .bytes()
                .map(|b| match b | 32 {
                    b'a' => 0,
                    b'c' => 1,
                    b'g' => 2,
                    b't' => 3,
                    _ => panic!("A, C, G and T only"),
                })
                .collect();
            let mm = a.iter().find_map(|x| x.strip_prefix("--mismatches=")).map_or(2, |v| v.parse().expect("number"));
            let t = Instant::now();
            let r = crate::counts::find(&c, &q, mm);
            for (p, rev, m, cov, full) in &r {
                let rf = &c.parts[0].rf;
                let k = rf.start.partition_point(|&x| x <= *p) - 1;
                println!(
                    "{}:{}\t{}\t{m} mismatches\t{} reads cover it in {} samples\t{} reads match it fully in {} samples",
                    rf.names[k],
                    p - rf.start[k] + 1,
                    if *rev { '-' } else { '+' },
                    cov.iter().sum::<u32>(),
                    cov.iter().filter(|&&x| x > 0).count(),
                    full.iter().sum::<u32>(),
                    full.iter().filter(|&&x| x > 0).count()
                )
            }
            println!("{} place(s) in {:.0} ms", r.len(), t.elapsed().as_secs_f64() * 1e3)
        }
        Some("detect") => {
            for p in &pos[1..] {
                println!("{}", crate::detect::detect(Path::new(p)))
            }
        }
        Some("check") => {
            if crate::remote::is_link(pos[1]) {
                println!("check reads every byte, so it works on a local copy; chunks from a link are checked as they arrive");
                return 1;
            }
            let mut r = Reader::open(Path::new(pos[1]));
            let mut parts = r.batches();
            let proteins = r.proteins();
            parts.insert(0, r);
            let (mut n, mut bad) = (0, 0);
            for r in parts.iter().chain(&proteins) {
                let i = &r.meta["attributes"]["seqzarr"]["integrity"];
                for (p, h) in i["files"].as_object().into_iter().flatten() {
                    let ok = r.whole(p).is_ok_and(|b| blake3::hash(&b).to_hex().as_str() == h.as_str().unwrap());
                    n += 1;
                    if !ok {
                        bad += 1;
                        println!("DAMAGED OR MISSING {}{p}", r.inside)
                    }
                }
            }
            let c: Vec<_> =
                parts.iter().map(|r| r.meta["attributes"]["seqzarr"]["integrity"]["content_id"].as_str().unwrap()).collect();
            println!("{n} files checked, {bad} bad; content {}", crate::joined::joined_id(&c));
            if bad > 0 {
                return 1;
            }
        }
        Some("read") => {
            let c = Joined::open(Path::new(pos[1]), None);
            let (id, row) = pos[2].rsplit_once(':').expect("CONTENT_ID:ROW");
            // addresses from before an append stay valid
            let from = c.parts.iter().position(|p| p.content_id().starts_with(id)).map(|i| c.row[i]);
            let from = from.or(c.content_id().starts_with(id).then_some(0)).filter(|_| id.len() >= 8);
            let from = from.unwrap_or_else(|| panic!("this store is {}", c.content_id()));
            let (s, r) = c.read(from + row.parse::<usize>().unwrap());
            let v = bam::view(&r);
            println!(
                "{}\t{}\t{}:{}\t{}\t{}",
                c.samples[s],
                String::from_utf8_lossy(v.name),
                c.parts[0].rf.names.get(v.tid as usize).map_or("*", |x| x),
                v.pos + 1,
                String::from_utf8_lossy(&cigar_str(&v.cigar)),
                v.seq.iter().map(|&b| LETTERS[b as usize] as char).collect::<String>()
            )
        }
        // timings: SAMPLE LO HI = one region, all rats; then one rat, all windows
        Some("bench") => {
            let c = Joined::open(Path::new(pos[1]), None).parts.swap_remove(0);
            let (lo, hi): (usize, usize) = (pos[2].parse().unwrap(), pos[3].parse().unwrap());
            let best = |f: &dyn Fn() -> usize| {
                let mut b = (f64::MAX, 0);
                for _ in 0..5 {
                    let t = Instant::now();
                    let n = f();
                    b = (b.0.min(t.elapsed().as_secs_f64()), n)
                }
                format!("{} reads {:.2} ms", b.1, b.0 * 1e3)
            };
            let l = c.z.arr("reads/qual")["shape"][1].as_u64().unwrap() as usize;
            let rows = || (lo / c.window, (hi - 1) / c.window);
            let span = || {
                let (a, b) = rows();
                (c.cell(a, 0).0, c.cell(b, c.ns - 1).1)
            };
            println!(
                "region, all rats, positions, flags, mates: {}",
                best(&|| {
                    let (a, b) = span();
                    std::hint::black_box(c.place(a, b)).0.len()
                })
            );
            println!(
                "region, all rats, bases+quals: {}",
                best(&|| {
                    let (a, b) = span();
                    std::hint::black_box((c.seq_matrix(a, b, l), c.z.read("reads/qual", a, b)));
                    b - a
                })
            );
            println!(
                "one rat, everything, bases+quals: {}",
                best(&|| {
                    let mut n = 0;
                    for w in 0..c.nw {
                        let (a, b) = c.cell(w, 1);
                        if b > a {
                            n += b - a;
                            std::hint::black_box((c.seq_matrix(a, b, l), c.z.read("reads/qual", a, b)));
                        }
                    }
                    n
                })
            )
        }
        Some("fastq") => {
            use std::io::Write;
            let out = &pos[3..pos.len().min(5)];
            assert!(out.len() == 1 || out[0] != out[1], "write the two mates to different files");
            out.iter().for_each(|p| outside(Path::new(pos[1]), Path::new(p)));
            let c = Joined::open(Path::new(pos[1]), None);
            let s = c.sample_named(pos[2]);
            let b = c.export(s);
            let paired = b.recs.iter().any(|r| bam::view(r).flag & 1 == 1);
            assert!(!paired || out.len() == 2, "sample {} has read pairs: give two files", pos[2]);
            assert!(paired || out.len() == 1, "the reads of sample {} have no mates: give one file", pos[2]);
            let mut w: Vec<_> =
                out.iter().map(|p| std::io::BufWriter::new(std::fs::File::create(p).unwrap())).collect();
            let mut m: std::collections::HashMap<Vec<u8>, (bool, String)> = Default::default();
            for r in &b.recs {
                let v = bam::view(r);
                if v.flag & 0x900 != 0 {
                    continue;
                }
                let rev = v.flag & 16 != 0;
                let mut q: Vec<u8> = v.qual.iter().map(|x| x + 33).collect();
                let mut sq = v.seq.clone();
                if rev {
                    q.reverse();
                    sq.reverse();
                    sq.iter_mut().for_each(|x| *x = complement(*x))
                }
                let sq: Vec<u8> = sq.iter().map(|&x| LETTERS[x as usize]).collect();
                let t = format!(
                    "@{}\n{}\n+\n{}\n",
                    String::from_utf8_lossy(v.name),
                    String::from_utf8(sq).unwrap(),
                    String::from_utf8(q).unwrap()
                );
                if v.flag & 1 == 0 {
                    w[0].write_all(t.as_bytes()).unwrap();
                    continue;
                }
                let one = v.flag & 64 != 0;
                match m.remove(v.name) {
                    None => {
                        m.insert(v.name.to_vec(), (one, t));
                    }
                    Some((_, o)) => {
                        let (a, b) = if one { (&t, &o) } else { (&o, &t) };
                        w[0].write_all(a.as_bytes()).unwrap();
                        w[1].write_all(b.as_bytes()).unwrap()
                    }
                }
            }
            assert!(m.is_empty(), "{} reads have no mate", m.len())
        }
        Some("export") => {
            outside(Path::new(pos[1]), Path::new(pos[3]));
            let c = Joined::open(Path::new(pos[1]), pos.get(4).map(|p| Path::new(p.as_str()))).original(has("--original"));
            let all = pos[2] == "all";
            let (s0, s1) = if all {
                std::fs::create_dir_all(pos[3]).unwrap();
                (0, c.samples.len())
            } else {
                let s = c.sample_named(pos[2]);
                (s, s + 1)
            };
            let mut w: Vec<bam::Writer> = (s0..s1)
                .map(|s| {
                    let (h, r) = c.header(s);
                    bam::Writer::create(
                        &if all { Path::new(pos[3]).join(format!("{}.bam", c.samples[s])) } else { pos[3].into() },
                        &h,
                        &r,
                    )
                })
                .collect();
            c.each(s0, s1, |s, r| w[s - s0].push(&r));
            for x in w {
                x.finish()
            }
            eprintln!("exported {} sample(s) in {:.2}s", s1 - s0, t.elapsed().as_secs_f64())
        }
        Some("verify") => {
            let c = Joined::open(Path::new(pos[1]), None).original(true);
            let at: Vec<usize> =
                pos[2..].iter().map(|p| c.sample_named(&crate::convert::stem(Path::new(p)))).collect();
            let mut b: Vec<Option<bam::Stream>> = (0..c.samples.len()).map(|_| None).collect();
            for (p, &s) in pos[2..].iter().zip(&at) {
                let x = bam::Stream::open(Path::new(p));
                assert_eq!(x.header, c.header(s).0);
                b[s] = Some(x)
            }
            let (mut n, mut bins) = (0, 0);
            c.each(0, c.samples.len(), |s, r| {
                if let Some(b) = &mut b[s] {
                    for y in r {
                        let mut x = b.record().expect("store has more reads than the BAM");
                        // the bin field only repeats the position for BAM indexes; the store writes the standard value
                        if x[10..12] != y[10..12] {
                            x[10..12].copy_from_slice(&y[10..12]);
                            bins += 1
                        }
                        if x != y {
                            panic!(
                                "sample {s} differs\n{:?}\n{:?}",
                                String::from_utf8_lossy(&x),
                                String::from_utf8_lossy(&y)
                            )
                        }
                        n += 1
                    }
                }
            });
            for x in b.iter_mut().flatten() {
                assert!(x.record().is_none(), "BAM has more reads than the store")
            }
            println!("{n} records in {} files: every byte identical", at.len());
            if bins > 0 {
                println!("{bins} records had a nonstandard index bin, which the store replaces with the standard one")
            }
        }
        // depth of one window for every sample: BAM route and store route give the same matrix
        Some("depth") => {
            let c = Joined::open(Path::new(pos[1]), None).parts.swap_remove(0);
            let w: usize = pos[2].parse().unwrap();
            let t = Instant::now();
            let (a, b) = (c.cell(w, 0).0, c.cell(w, c.ns - 1).1);
            let p = c.place(a, b).0;
            let mut s = 0u64;
            for x in &p {
                s = s.wrapping_add(*x as u64)
            }
            println!("store: {} reads of {} samples in {:.4}s (sum {s})", p.len(), c.ns, t.elapsed().as_secs_f64());
            let t = Instant::now();
            let m = c.seq_matrix(a, b, 90);
            let q = c.z.read("reads/qual", a, b);
            println!(
                "store: bases and qualities of the same reads in {:.3}s ({} {})",
                t.elapsed().as_secs_f64(),
                m.len(),
                q.len()
            )
        }
        _ => eprintln!(
            "seqzarr convert OUT.zarr REF.fa IN.bam...          many BAMs into one store
seqzarr ingest  OUT.zarr REF.fa NAME R1 R2 [...]     FASTQ into a store, no aligner; - for R2 if there is none
seqzarr append  STORE IN.bam...                      add samples; the ones in the store stay as they are
seqzarr append  STORE --fastq NAME R1 R2 [...]
seqzarr genome  add NAME FASTA | list | remove NAME | guess FASTQ...   genomes to use by name; REF.fa can be a name, or for
                ingest the word auto, which finds the genome from the reads
seqzarr export  STORE SAMPLE OUT.bam | STORE all DIR  back to BAM (--original undoes corrections)
seqzarr fastq   STORE SAMPLE R1.fq R2.fq             or one file for reads without mates
seqzarr counts  STORE OUT.zarr [--reads]             allele counts per site and sample
seqzarr find    STORE SEQUENCE [--mismatches=2]
seqzarr proteins STORE P.fa                          protein FASTA into a new store, or next to the reads of one
seqzarr fasta   STORE OUT.fa                         all proteins back as FASTA
seqzarr peptide STORE SEQUENCE                       which proteins hold it, and where
seqzarr verify  STORE IN.bam...                      compare every byte (stores made with --exact)
seqzarr pack    STORE OUT.zarr.zip                   one file, for signed links (Python package only)
seqzarr check   STORE | read STORE CONTENT_ID:ROW | detect FILE...

convert and ingest keep qualities where they can matter, correct sequencing errors with an undo log, drop XA and XS, and
use row numbers as read names. --lossless keeps everything but the names; --exact keeps those too. Also:
  --qual=exact | auto[,min:3][,below:20] | bins:10,20,30,35 | sites:FILE   --keep-tags | --drop-tags=XA,XS
  --no-correct | --correct=0.8 | --no-undo   --archive (smallest) | --open (stock Zarr codecs)
  --proteins=P.fa (add a protein FASTA to the same store)
  --drop-duplicates (convert; leaves out reads marked as duplicates, for good)
  --window=250000  --shard-mb=512  --read-length=N  --ref-external  --consensus
append takes these options from the store. ingest, and convert for unsorted BAMs, sort reads on disk next to the store: --temp=DIR puts them elsewhere, --sort-mb=512 is the memory for sorting"
        ),
    }
    0
}

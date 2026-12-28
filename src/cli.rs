//! The command line. `run` is also what the Python package calls.
use crate::{bam, convert::*, ingest::ingest, store::*, zarr::*};
use std::{
    path::{Path, PathBuf},
    time::Instant,
};
/// Defaults: qualities kept only where they can matter, sequencing errors corrected with an undo log, XA and XS dropped, row numbers as names.
/// --lossless keeps everything but the names; --exact keeps those too.
fn opts(a: &[String], fa: Option<&str>) -> Opts {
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
        Quals::Sites { keep: site_map(Path::new(f), &Reference::fasta(Path::new(fa.expect("REF.fa")))), below }
    } else {
        panic!("--qual must be exact, auto, bins:... or sites:FILE")
    };
    o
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
        "--min-quality=",
        "--min-mapq=",
        "--mismatches=",
    ];
    if let Some(x) =
        a.iter().find(|x| x.starts_with("--") && !KNOWN.iter().any(|k| x == k || k.ends_with('=') && x.starts_with(k)))
    {
        eprintln!("unknown option {x}");
        return 2;
    }
    let need = match pos.first().map_or("", |s| s.as_str()) {
        "convert" => 4,
        "ingest" => 6,
        "export" => 4,
        "fastq" => 5,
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
    match pos.first().map(|s| s.as_str()) {
        Some("convert") => {
            let o = opts(a, pos.get(2).map(|x| x.as_str()));
            let b: Vec<PathBuf> = pos[3..].iter().map(|s| s.into()).collect();
            let mut s = convert(&b, Path::new(pos[2]), Path::new(pos[1]), &o);
            s.sort_by_key(|x| std::cmp::Reverse(x.1));
            for (k, n) in &s {
                println!("{n:>12}  {k}")
            }
            println!("{:>12}  TOTAL arrays in {:.1}s", s.iter().map(|x| x.1).sum::<usize>(), t.elapsed().as_secs_f64())
        }
        Some("counts") => {
            let c = Cohort::open(Path::new(pos[1]), pos.get(3).map(|p| Path::new(p.as_str())));
            let g = |k: &str, d: u8| a.iter().find_map(|x| x.strip_prefix(k)).map_or(d, |v| v.parse().expect("number"));
            let (s, n) = crate::counts::counts(
                &c,
                Path::new(pos[2]),
                g("--min-quality=", 20),
                g("--min-mapq=", 20),
                has("--reads"),
            );
            println!("{s} sites x {} samples from {n} observations in {:.2}s", c.ns, t.elapsed().as_secs_f64())
        }
        Some("find") => {
            let c = Cohort::open(Path::new(pos[1]), None);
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
                let k = c.rf.start.partition_point(|&x| x <= *p) - 1;
                println!(
                    "{}:{}\t{}\t{m} mismatches\t{} reads cover it in {} samples\t{} reads match it fully in {} samples",
                    c.rf.names[k],
                    p - c.rf.start[k] + 1,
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
            let r = Reader::open(Path::new(pos[1]));
            let f = r.meta["attributes"]["seqzarr"]["integrity"]["files"].as_object().unwrap();
            let mut bad = 0;
            for (p, h) in f {
                let ok = r.whole(p).is_ok_and(|b| blake3::hash(&b).to_hex().as_str() == h.as_str().unwrap());
                if !ok {
                    bad += 1;
                    println!("DAMAGED OR MISSING {p}")
                }
            }
            println!(
                "{} files checked, {bad} bad; content {}",
                f.len(),
                r.meta["attributes"]["seqzarr"]["integrity"]["content_id"].as_str().unwrap()
            );
            if bad > 0 {
                return 1;
            }
        }
        Some("read") => {
            let c = Cohort::open(Path::new(pos[1]), None);
            let (id, row) = pos[2].rsplit_once(':').expect("CONTENT_ID:ROW");
            assert!(id.len() >= 8 && c.content_id().starts_with(id), "this store is {}", c.content_id());
            let (s, r) = c.read(row.parse().unwrap());
            let v = bam::view(&r);
            println!(
                "{}\t{}\t{}:{}\t{}\t{}",
                c.samples[s],
                String::from_utf8_lossy(v.name),
                c.rf.names.get(v.tid as usize).map_or("*", |x| x),
                v.pos + 1,
                String::from_utf8_lossy(&cigar_str(&v.cigar)),
                v.seq.iter().map(|&b| b"=ACMGRSVTWYHKDBN"[b as usize] as char).collect::<String>()
            )
        }
        // timings: SAMPLE LO HI = one region, all rats; then one rat, all windows
        Some("bench") => {
            let c = Cohort::open(Path::new(pos[1]), None);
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
        Some("ingest") => {
            let o = opts(a, pos.get(2).map(|x| x.as_str()));
            let mut n = vec![];
            let mut p = vec![];
            for c in pos[3..].chunks(3) {
                n.push(PathBuf::from(c[0]));
                p.push((PathBuf::from(c[1]), PathBuf::from(c.get(2).expect("NAME R1 R2"))))
            }
            let (s, pl, tot) = ingest(&p, &n, Path::new(pos[2]), Path::new(pos[1]), &o);
            println!(
                "{:>12}  TOTAL arrays; {tot} reads, {:.2}% placed, {:.1}s",
                s.iter().map(|x| x.1).sum::<usize>(),
                100.0 * pl as f64 / tot as f64,
                t.elapsed().as_secs_f64()
            )
        }
        Some("fastq") => {
            use std::io::Write;
            let c = Cohort::open(Path::new(pos[1]), None);
            let s = c.samples.iter().position(|x| x == pos[2]).expect("no such sample");
            let b = c.export(s);
            let mut w: Vec<_> =
                [pos[3], pos[4]].iter().map(|p| std::io::BufWriter::new(std::fs::File::create(p).unwrap())).collect();
            let mut m: std::collections::HashMap<Vec<u8>, (bool, String)> = Default::default();
            for r in &b.recs {
                let v = bam::view(r);
                if v.flag & 0x900 != 0 {
                    continue;
                }
                let rev = v.flag & 16 != 0;
                let mut q: Vec<u8> = v.qual.iter().map(|x| x + 33).collect();
                let mut sq: Vec<u8> = v.seq.iter().map(|&x| b"=ACMGRSVTWYHKDBN"[x as usize]).collect();
                if rev {
                    q.reverse();
                    sq.reverse();
                    for x in &mut sq {
                        *x = match *x {
                            b'A' => b'T',
                            b'C' => b'G',
                            b'G' => b'C',
                            b'T' => b'A',
                            y => y,
                        }
                    }
                }
                let t = format!(
                    "@{}\n{}\n+\n{}\n",
                    String::from_utf8_lossy(v.name),
                    String::from_utf8(sq).unwrap(),
                    String::from_utf8(q).unwrap()
                );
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
            let mut c = Cohort::open(Path::new(pos[1]), pos.get(4).map(|p| Path::new(p.as_str())));
            c.original = has("--original");
            let all = pos[2] == "all";
            let (s0, s1) = if all {
                std::fs::create_dir_all(pos[3]).unwrap();
                (0, c.ns)
            } else {
                let s = c.samples.iter().position(|x| x == pos[2]).expect("no such sample");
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
            let mut c = Cohort::open(Path::new(pos[1]), None);
            c.original = true;
            let at: Vec<usize> = pos[2..]
                .iter()
                .map(|p| {
                    c.samples.iter().position(|x| *x == crate::convert::stem(Path::new(p))).expect("no such sample")
                })
                .collect();
            let mut b: Vec<Option<bam::Stream>> = (0..c.ns).map(|_| None).collect();
            for (p, &s) in pos[2..].iter().zip(&at) {
                let x = bam::Stream::open(Path::new(p));
                assert_eq!(x.header, c.header(s).0);
                b[s] = Some(x)
            }
            let (mut n, mut bins) = (0, 0);
            c.each(0, c.ns, |s, r| {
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
            let c = Cohort::open(Path::new(pos[1]), None);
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
seqzarr ingest  OUT.zarr REF.fa NAME R1 R2 [...]     paired FASTQ into a store, no aligner
seqzarr export  STORE SAMPLE OUT.bam | STORE all DIR  back to BAM (--original undoes corrections)
seqzarr fastq   STORE SAMPLE R1.fq R2.fq
seqzarr counts  STORE OUT.zarr [--reads]             allele counts per site and sample
seqzarr find    STORE SEQUENCE [--mismatches=2]
seqzarr verify  STORE IN.bam...                      compare every byte (stores made with --exact)
seqzarr pack    STORE OUT.zarr.zip                   one file, for signed links (Python package only)
seqzarr check   STORE | read STORE CONTENT_ID:ROW | detect FILE...

convert and ingest keep qualities where they can matter, correct sequencing errors with an undo log, drop XA and XS, and
use row numbers as read names. --lossless keeps everything but the names; --exact keeps those too. Also:
  --qual=exact | auto[,min:3][,below:20] | bins:10,20,30,35 | sites:FILE   --keep-tags | --drop-tags=XA,XS
  --no-correct | --correct=0.8 | --no-undo   --archive (smallest) | --open (stock Zarr codecs)
  --drop-duplicates (convert; leaves out reads marked as duplicates, for good)
  --window=250000  --shard-mb=512  --read-length=N  --ref-external  --consensus
ingest sorts reads on disk next to the store: --temp=DIR puts them elsewhere, --sort-mb=512 is the memory for sorting"
        ),
    }
    0
}

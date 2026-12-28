// Speed and accuracy of read placement. Read names carry the true 0-based genome offsets of both mates: NAME_POS1_POS2.
// mapbench ref.fa r1.fq r2.fq
use seqzarr::{map::*, store::Reference};
use std::{path::Path, time::Instant};
fn fq(p: &str) -> Vec<(String, Vec<u8>)> {
    let s = std::fs::read_to_string(p).unwrap();
    let mut l = s.lines();
    let mut o = vec![];
    while let (Some(n), Some(q), _, _) = (l.next(), l.next(), l.next(), l.next()) {
        o.push((
            n[1..].to_string(),
            q.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => 4,
                })
                .collect(),
        ))
    }
    o
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let rf = Reference::fasta(Path::new(&a[1]));
    let t = Instant::now();
    let ix = Index::new(&rf);
    println!(
        "index: {:.2}s, {:.0} MB for {:.0} Mb",
        t.elapsed().as_secs_f64(),
        ix.bytes() as f64 / 1e6,
        rf.seq.len() as f64 / 1e6
    );
    let (x, y) = (fq(&a[2]), fq(&a[3]));
    let mut best = f64::MAX;
    let mut r = vec![];
    for _ in 0..3 {
        let t = Instant::now();
        r = x.iter().zip(&y).map(|(p, q)| ix.pair(&p.1, &q.1)).collect::<Vec<_>>();
        best = best.min(t.elapsed().as_secs_f64())
    }
    let (mut n, mut ok, mut un, mut hi, mut bad) = (0, 0, 0, 0, 0);
    for ((p, _), h) in x.iter().zip(&r) {
        let f: Vec<&str> = p.split('_').collect();
        for k in 0..2 {
            n += 1;
            let tr: i64 = f[1 + k].parse().unwrap();
            match h[k] {
                None => un += 1,
                Some(z) => {
                    let g = (z.pos as i64 - tr).abs() <= 40;
                    ok += g as u32;
                    if z.mapq >= 20 {
                        hi += 1;
                        bad += !g as u32
                    }
                }
            }
        }
    }
    println!("seqzarr: {:.2}s mapping, {:.0} reads/s; correct {:.2}% unplaced {:.2}%; MAPQ>=20: {:.2}% of reads, wrong {:.4}%", best, n as f64 / best, 100.0 * ok as f64 / n as f64, 100.0 * un as f64 / n as f64, 100.0 * hi as f64 / n as f64, 100.0 * bad as f64 / hi as f64)
}

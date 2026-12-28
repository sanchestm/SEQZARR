// qfast reads.fq.gz...
// size and single-thread decode speed: slow model against rANS, per chunk size
use seqzarr::{codec::*, rans::*};
use std::{
    io::{BufRead, BufReader},
    time::Instant,
};
fn main() {
    for f in std::env::args().skip(1) {
        let q: Vec<Vec<u8>> = BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(&f).unwrap()))
            .lines()
            .map_while(Result::ok)
            .skip(3)
            .step_by(4)
            .take(49152)
            .map(|l| l.bytes().map(|b| b - 33).collect())
            .collect();
        let l = q[0].len();
        let mut v = vec![PAD; q.len() * l];
        for (i, x) in q.iter().enumerate() {
            v[i * l..i * l + x.len()].copy_from_slice(x)
        }
        let h = v.len() / 2 / (l * 4096) * (l * 4096);
        let (tr, te) = v.split_at(h);
        let nb = te.iter().filter(|&&x| x != PAD).count() as f64;
        let fa = Fast::train(tr, l);
        let (p, a) = qual_train(tr, l);
        println!("{}", f.rsplit('/').next().unwrap());
        for rows in [1024usize, 4096, 16384] {
            let e: Vec<_> = te.chunks(rows * l).map(|x| fa.encode(x, l)).collect();
            let s: Vec<_> = te.chunks(rows * l).map(|x| qual_encode(x, l, Some((&p, &a)))).collect();
            let mut bf = f64::MAX;
            for _ in 0..9 {
                let t = Instant::now();
                for (x, y) in te.chunks(rows * l).zip(&e) {
                    let d = fa.decode(y, l, x.len() / l);
                    std::hint::black_box(&d);
                }
                bf = bf.min(t.elapsed().as_secs_f64())
            }
            for (x, y) in te.chunks(rows * l).zip(&e) {
                assert_eq!(fa.decode(y, l, x.len() / l), x)
            }
            let t = Instant::now();
            for (x, y) in te.chunks(rows * l).zip(&s) {
                std::hint::black_box(qual_decode(y, l, x.len() / l, Some(&p)));
            }
            let bs = t.elapsed().as_secs_f64();
            let sz = |e: &Vec<Vec<u8>>| e.iter().map(|x| x.len()).sum::<usize>() as f64 * 8.0 / nb;
            println!(
                "  chunk {rows:5}: model {:.3} b/q {:.0} MB/s | fast {:.3} b/q {:.0} MB/s",
                sz(&s),
                nb / bs / 1e6,
                sz(&e),
                nb / bf / 1e6
            )
        }
    }
}

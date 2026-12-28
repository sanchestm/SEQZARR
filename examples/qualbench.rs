// qualbench reads.fq.gz...
// Real quality strings: bits per base for the qual codec in 16,384-read chunks.
use seqzarr::codec::*;
use std::io::{BufRead, BufReader};
use std::time::Instant;
fn main() {
    for f in std::env::args().skip(1) {
        let r = BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(&f).unwrap()));
        let q: Vec<Vec<u8>> =
            r.lines().map_while(Result::ok).skip(3).step_by(4).map(|l| l.bytes().map(|b| b - 33).collect()).collect();
        let l = q.iter().map(|x| x.len()).max().unwrap();
        let nb: usize = q.iter().map(|x| x.len()).sum();
        let mut v = vec![PAD; q.len() * l];
        for (i, x) in q.iter().enumerate() {
            v[i * l..i * l + x.len()].copy_from_slice(x)
        }
        let c = 16384 * l;
        let bpb = |n: usize| n as f64 * 8.0 / nb as f64;
        let t = Instant::now();
        let e: Vec<_> = v.chunks(c).map(|x| qual_encode(x, l, None)).collect();
        let te = t.elapsed().as_secs_f64();
        let t = Instant::now();
        for (x, y) in v.chunks(c).zip(&e) {
            assert_eq!(qual_decode(y, l, x.len() / l, None), x)
        }
        let td = t.elapsed().as_secs_f64();
        let whole = qual_encode(&v, l, None).len();
        let z: usize = v.chunks(c).map(|x| zstd::bulk::compress(x, 9).unwrap().len()).sum();
        // prior trained on the first half, applied to the second half only
        let h = (q.len() / 2) * l;
        let (p, a) = qual_train(&v[..h], l);
        let hb: usize = q[q.len() / 2..].iter().map(|x| x.len()).sum();
        let mut line = String::new();
        for rows in [1024usize, 4096, 16384] {
            let c = rows * l;
            let no: usize = v[h..].chunks(c).map(|x| qual_encode(x, l, None).len()).sum();
            let yes: usize = v[h..].chunks(c).map(|x| qual_encode(x, l, Some((&p, &a))).len()).sum();
            line += &format!(
                " | chunk {rows}: no prior {:.4} prior {:.4}",
                no as f64 * 8.0 / hb as f64,
                yes as f64 * 8.0 / hb as f64
            )
        }
        println!(
            "{}\n reads {} len {} | zstd9 {:.4} | cm16k {:.4} | whole {:.4} b/base | enc {:.1} dec {:.1} MB/s{}",
            f.rsplit('/').next().unwrap(),
            q.len(),
            l,
            bpb(z),
            bpb(e.iter().map(|x| x.len()).sum()),
            bpb(whole),
            nb as f64 / te / 1e6,
            nb as f64 / td / 1e6,
            line
        );
    }
}

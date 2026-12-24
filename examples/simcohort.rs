// Rat-like cohort: real rodent sequence, 8 founders (founder 0 = the reference strain), real NovaSeq qualities and names.
// simcohort ref.fa quals.fq.gz outdir nsamples coverage
use std::io::{BufRead, BufReader, Write};
struct R(u64);
impl R {
    fn n(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn f(&mut self) -> f64 {
        (self.n() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn k(&mut self, n: usize) -> usize {
        (self.f() * n as f64) as usize
    }
    fn norm(&mut self) -> f64 {
        (-2.0 * self.f().max(1e-12).ln()).sqrt() * (std::f64::consts::TAU * self.f()).cos()
    }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ns: usize = a[4].parse().unwrap();
    let cov: f64 = a[5].parse().unwrap();
    let mut r = R(20261223);
    let g: Vec<u8> = std::fs::read_to_string(&a[1])
        .unwrap()
        .lines()
        .skip(1)
        .flat_map(|l| l.bytes().map(|b| b.to_ascii_uppercase()).collect::<Vec<_>>())
        .collect();
    let fq = BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(&a[2]).unwrap()));
    let q: Vec<Vec<u8>> = fq.lines().map_while(Result::ok).skip(3).step_by(4).map(|l| l.into_bytes()).collect();
    let l = q[0].len();
    // founder haplotypes: about 1 SNP / 500 bp and 1 indel / 3 kb
    let mut f = vec![g.clone(); 8];
    let mut ins: Vec<Vec<(usize, i32)>> = vec![vec![]; 8];
    let mut p = 0usize;
    let mut nsnp = 0;
    let mut sf = std::io::BufWriter::new(std::fs::File::create(format!("{}/sites.tsv", a[3])).unwrap());
    let ctg = std::fs::read_to_string(&a[1]).unwrap().lines().next().unwrap()[1..].to_string();
    loop {
        p += (-(r.f().max(1e-12)).ln() * 330.0) as usize + 1;
        if p >= g.len() - 10 {
            break;
        }
        let carriers = (r.n() % 127 + 1) << 1;
        let indel = r.f() < 0.11;
        let alt = b"ACGT"[r.k(4)];
        let d = r.k(4) as i32 + 1;
        let d = if r.f() < 0.5 { d } else { -d };
        if !indel && alt != g[p] {
            nsnp += 1;
            writeln!(sf, "{ctg}\t{}", p + 1).unwrap()
        }
        for h in 1..8 {
            if carriers >> h & 1 == 1 {
                if indel {
                    ins[h].push((p, d))
                } else {
                    f[h][p] = alt
                }
            }
        }
    }
    let hap: Vec<Vec<u8>> = (0..8)
        .map(|h| {
            let mut o = Vec::with_capacity(g.len() + 9000);
            let mut at = 0;
            for &(p, d) in &ins[h] {
                if p < at {
                    continue;
                }
                o.extend(&f[h][at..p]);
                if d > 0 {
                    for _ in 0..d {
                        o.push(b"ACGT"[r.k(4)])
                    }
                    at = p
                } else {
                    at = p + (-d) as usize
                }
            }
            o.extend(&f[h][at..]);
            o
        })
        .collect();
    eprintln!("genome {} snps {} reads/sample {}", g.len(), nsnp, (g.len() as f64 * cov / l as f64) as usize);
    let comp = |b: u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    };
    let mut ef = std::io::BufWriter::new(std::fs::File::create(format!("{}/errors.tsv", a[3])).unwrap());
    for s in 0..ns {
        let mut w: Vec<_> = (1..3)
            .map(|m| std::io::BufWriter::new(std::fs::File::create(format!("{}/s{s:03}_{m}.fq", a[3])).unwrap()))
            .collect();
        // two mosaic haplotypes, ~2 Mb founder segments
        let mos: Vec<Vec<(usize, usize)>> = (0..2)
            .map(|_| {
                let mut v = vec![];
                let mut p = 0.0;
                while (p as usize) < g.len() {
                    v.push((p as usize, r.k(8)));
                    p += -r.f().max(1e-9).ln() * 2e6
                }
                v
            })
            .collect();
        let mut qi: Vec<u32> = (0..q.len() as u32).collect();
        for i in 0..qi.len() {
            let j = i + r.k(qi.len() - i);
            qi.swap(i, j)
        }
        let mut qn = 0;
        let lane = 1 + r.k(4);
        let np = (g.len() as f64 * cov / (2 * l) as f64) as usize;
        for _ in 0..np {
            let fl = (350.0 + 60.0 * r.norm()).max(l as f64 + 5.0) as usize;
            let m = &mos[r.k(2)];
            let p = r.k(g.len() - fl - 100);
            let h = m.iter().rev().find(|x| x.0 <= p).unwrap().1;
            let hp = &hap[h];
            if p + fl >= hp.len() {
                continue;
            }
            let frag = &hp[p..p + fl];
            if frag.contains(&b'N') {
                continue;
            }
            let fw = r.f() < 0.5;
            let nm = format!(
                "A00111:245:HGKNTDMXX:{lane}:{}{}{:02}:{}:{}",
                1 + r.k(2),
                1 + r.k(4),
                1 + r.k(78),
                1000 + r.k(31800),
                1000 + r.k(36100)
            );
            let a5: Vec<u8> = frag[..l].to_vec();
            let b5: Vec<u8> = frag[fl - l..].iter().rev().map(|&b| comp(b)).collect();
            let pair = if fw { [a5, b5] } else { [b5, a5] };
            for (k, mut sq) in pair.into_iter().enumerate() {
                let qs = &q[qi[qn % qi.len()] as usize];
                qn += 1;
                for (at, (b, &c)) in sq.iter_mut().zip(qs).enumerate() {
                    if c == b'#' {
                        writeln!(ef, "{s}\t{nm}\t{k}\t{at}\t{}\tN", *b as char).unwrap();
                        *b = b'N';
                        continue;
                    }
                    let e = 10f64.powf(-((c - 33) as f64) / 10.0).min(0.7) + 5e-4;
                    let t = *b;
                    if r.f() < e {
                        *b = b"ACGT"[r.k(4)]
                    }
                    if *b != t {
                        writeln!(ef, "{s}\t{nm}\t{k}\t{at}\t{}\t{}", t as char, *b as char).unwrap()
                    }
                }
                writeln!(w[k], "@{nm}\n{}\n+\n{}", String::from_utf8(sq).unwrap(), std::str::from_utf8(qs).unwrap())
                    .unwrap()
            }
        }
    }
}

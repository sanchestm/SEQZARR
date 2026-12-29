//! Small derived products: allele counts per site and rat, and sequence search.
use crate::{bam::*, joined::Joined, store::*, zarr::*};
use rayon::prelude::*;
use serde_json::json;
use std::{collections::VecDeque, path::Path};

/// One base seen at a variable position: (site, sample, base, quality, fragment).
pub(crate) type Seen = (u32, u32, u8, u8, u64);
impl Cohort {
    /// Good bases at the given genome offsets, from the reads that start in window w. A fragment counts once per site.
    pub(crate) fn at_sites(
        &self,
        w: usize,
        s0: usize,
        s1: usize,
        sites: &[usize],
        min_q: u8,
        min_mapq: u8,
    ) -> Vec<Seen> {
        let mut o: Vec<Seen> = vec![];
        let (a, b) = (self.cell(w, s0).0, self.cell(w, s1 - 1).1);
        let tid = self.contig(a);
        if a == b || tid < 0 {
            return o;
        }
        let z = &self.z;
        let l = z.arr("reads/qual")["shape"][1].as_u64().unwrap() as usize;
        z.warm(&[("reads/mapq", a, b), ("reads/derived", a, b), ("reads/qual", a, b)]);
        let (mapq, derived, qual) =
            (z.read("reads/mapq", a, b), z.read("reads/derived", a, b), z.read("reads/qual", a, b));
        let (pos, flag, mate) = self.place(a, b);
        // both reads of a pair carry the row of the first one
        let mut id: Vec<u64> = (a as u64..b as u64).collect();
        for i in 0..mate.len() {
            if mate[i] > 0 {
                id[i + mate[i] as usize] = id[i]
            }
        }
        let start = self.rf.start[tid as usize];
        let sp = self.span(a, b, pos);
        let mut per: Vec<Vec<Seen>> = vec![vec![]; s1 - s0];
        let mut s = s0;
        self.bases(&sp, a, |r, seq| {
            while self.cell(w, s).1 <= a + r {
                s += 1
            }
            if flag[r] & 0xF04 != 0 || mapq[r] < min_mapq || derived[r] & D_NOQ != 0 {
                return;
            }
            let q8 = &qual[r * l..r * l + seq.len()];
            let (mut g, mut q) = (start + sp.pos[r] as usize, 0usize);
            for &x in &self.cigars()[sp.cid[r] as usize] {
                let n = (x >> 4) as usize;
                match x & 15 {
                    0 | 7 | 8 => {
                        let mut k = sites.partition_point(|&p| p < g);
                        while k < sites.len() && sites[k] < g + n {
                            let i = q + sites[k] - g;
                            // qualities are stored in sequencing order
                            let v = if flag[r] & 16 != 0 { q8[seq.len() - 1 - i] } else { q8[i] };
                            if seq[i] < 4 && v >= min_q {
                                per[s - s0].push((k as u32, s as u32, seq[i], v, id[r]))
                            }
                            k += 1
                        }
                        g += n;
                        q += n
                    }
                    1 | 4 => q += n,
                    2 | 3 => g += n,
                    _ => {}
                }
            }
        });
        for mut t in per {
            let t = &mut t[..];
            // both mates over one site are one observation: keep the better base
            t.sort_unstable_by_key(|x| (x.0, x.4, std::cmp::Reverse(x.3)));
            let mut last = (u32::MAX, 0);
            let mut keep: Vec<Seen> = vec![];
            for x in t.iter() {
                if (x.0, x.4) != last {
                    keep.push(*x);
                    last = (x.0, x.4)
                }
            }
            o.extend(keep)
        }
        o
    }
}
/// Write a stand-alone store that any Zarr reader opens: [site, sample] counts of the cohort's two main bases.
pub fn counts(c: &Joined, out: &Path, min_q: u8, min_mapq: u8, detail: bool) -> (usize, usize) {
    let known = c.sites();
    assert!(
        c.parts.iter().any(|c| c.z.has("consensus/variable_position")),
        "this store has no variable positions: convert with --qual=auto, --correct or --consensus"
    );
    let (sites, common) = (&known.at, c.site_bases(0, known.at.len(), true));
    let ns = c.samples.len();
    let first = &c.parts[0]; // all parts have the same windows
    let mut st = Store::create(out, Profile::Open);
    let none = json!({});
    let new = |p: &str, dt: &str, cols: Option<usize>, ch: usize, dims: &[&str], a: serde_json::Value| {
        Arr::new(p, dt, cols, ch, Kind::Plain, json!(0), dims, a)
    };
    let base = json!({"flag_values":[0,1,2,3],"flag_meanings":"A C G T"});
    let mut a = [
        new(
            "common_count",
            "uint8",
            Some(ns),
            16384,
            &["site", "sample"],
            json!({"long_name":"reads showing the cohort's most common base"}),
        ),
        new(
            "second_count",
            "uint8",
            Some(ns),
            16384,
            &["site", "sample"],
            json!({"long_name":"reads showing the second base"}),
        ),
    ];
    let mut sec = new("second", "uint8", None, 65536, &["site"], base.clone());
    let mut d = [
        new("seen_site", "uint32", None, 65536, &["observation"], none.clone()),
        new("seen_sample", "uint16", None, 65536, &["observation"], none.clone()),
        new(
            "seen_fragment",
            "uint64",
            None,
            65536,
            &["observation"],
            json!({"long_name":"reads with the same number come from one DNA fragment"}),
        ),
        new("seen_base", "uint8", None, 65536, &["observation"], base.clone()),
        new("seen_quality", "uint8", None, 65536, &["observation"], none.clone()),
    ];
    let (mut act, mut lo): (VecDeque<Vec<(u32, u8, u8, u64)>>, usize) = (VecDeque::new(), 0);
    let mut nobs = 0;
    let step = rayon::current_num_threads() * 2;
    let nw = first.nw - 1;
    for w in (0..nw).step_by(step) {
        let e = (w + step).min(nw);
        let r: Vec<Vec<Seen>> = (w..e)
            .into_par_iter()
            .flat_map(|w| (0..c.parts.len()).into_par_iter().map(move |i| (w, i)))
            .map(|(w, i)| {
                let mut v = c.parts[i].at_sites(w, 0, c.parts[i].ns, sites, min_q, min_mapq);
                for x in &mut v {
                    x.1 += c.first[i] as u32;
                    x.4 += c.row[i] as u64
                }
                v
            })
            .collect();
        for x in r.into_iter().flatten() {
            let i = x.0 as usize - lo;
            while act.len() <= i {
                act.push_back(vec![])
            }
            act[i].push((x.1, x.2, x.3, x.4))
        }
        // sites before the next unread window are complete
        let end = if e == nw {
            sites.len()
        } else {
            let t = first.win0.partition_point(|&x| x <= e) - 1;
            let g = first.rf.start[t] + (e - first.win0[t]) * first.window;
            sites.partition_point(|&p| p < g)
        };
        let (mut m, mut n, mut sb) = (vec![], vec![], vec![]);
        let mut o: [Vec<u8>; 5] = Default::default();
        while lo < end {
            let mut v = act.pop_front().unwrap_or_default();
            v.sort_unstable();
            let com = common[lo];
            let mut k = [0u32; 4];
            for x in &v {
                k[x.1 as usize] += 1
            }
            let s2 = (0..4u8).filter(|&b| b != com).max_by_key(|&b| (k[b as usize], std::cmp::Reverse(b))).unwrap();
            sb.push(s2);
            let (z0, z1) = (m.len(), n.len());
            m.resize(z0 + ns, 0u8);
            n.resize(z1 + ns, 0u8);
            for x in &v {
                if x.1 == com {
                    m[z0 + x.0 as usize] = m[z0 + x.0 as usize].saturating_add(1)
                } else if x.1 == s2 {
                    n[z1 + x.0 as usize] = n[z1 + x.0 as usize].saturating_add(1)
                }
                if detail {
                    o[0].extend((lo as u32).to_le_bytes());
                    o[1].extend((x.0 as u16).to_le_bytes());
                    o[2].extend(x.3.to_le_bytes());
                    o[3].push(x.1);
                    o[4].push(x.2)
                }
                nobs += 1
            }
            lo += 1
        }
        a[0].push(&st, &m);
        a[1].push(&st, &n);
        sec.push(&st, &sb);
        for (d, o) in d.iter_mut().zip(&o) {
            d.push(&st, o)
        }
    }
    for x in a {
        x.close(&mut st);
    }
    sec.close(&mut st);
    if detail {
        for x in d {
            x.close(&mut st);
        }
    }
    let start = &first.rf.start;
    let t = |p: usize| start.partition_point(|&x| x <= p) - 1;
    st.array(
        "contig",
        "uint16",
        &sites.iter().flat_map(|&p| (t(p) as u16).to_le_bytes()).collect::<Vec<u8>>(),
        None,
        65536,
        Kind::Plain,
        json!(0),
        &["site"],
        none.clone(),
    );
    st.array(
        "position",
        "int32",
        &sites.iter().flat_map(|&p| ((p - start[t(p)]) as i32).to_le_bytes()).collect::<Vec<u8>>(),
        None,
        65536,
        Kind::Plain,
        json!(0),
        &["site"],
        json!({"long_name":"0-based position on the contig"}),
    );
    st.array(
        "reference",
        "uint8",
        &c.site_bases(0, sites.len(), false),
        None,
        65536,
        Kind::Plain,
        json!(0),
        &["site"],
        base.clone(),
    );
    st.array("common", "uint8", &common, None, 65536, Kind::Plain, json!(0), &["site"], base);
    st.finish(json!({"seqzarr":{"version":"0.1","layout":"counts","headers":[],"samples":c.samples,"contigs":first.rf.names,"min_quality":min_q,"min_mapping_quality":min_mapq,"source":c.content_id()}}));
    (sites.len(), nobs)
}

/// Find a DNA sequence: scan the 2-bit genome for its places, then ask only the reads there. Returns (genome offset, reverse, mismatches, per-sample reads that cover it, per-sample reads that agree fully).
pub fn find(c: &Joined, q: &[u8], max_mm: u32) -> Vec<(usize, bool, u32, Vec<u32>, Vec<u32>)> {
    let l = q.len();
    assert!(l >= 20, "give at least 20 bases");
    let rc: Vec<u8> = q.iter().rev().map(|&b| 3 - b).collect();
    let ns = c.samples.len();
    let rf = &c.parts[c.parts.len() - 1].rf; // knows the common bases of every batch
    let g = &rf.reference().code[..];
    let k = 16usize;
    let mask = u32::MAX;
    let key = |s: &[u8]| s[..k].iter().fold(0u32, |a, &b| a << 2 | (b & 3) as u32);
    // any place with at most max_mm mismatches keeps one of max_mm + 1 separate 16-mers intact, when the query is long enough
    let seeds: Vec<(u32, usize, bool)> = [(q, false), (&rc[..], true)]
        .iter()
        .flat_map(|&(s, r)| (0..l / k).map(move |i| (key(&s[i * k..]), i * k, r)))
        .collect();
    let mut pre = vec![false; 1 << 16];
    for s in &seeds {
        pre[(s.0 >> 16) as usize] = true
    }
    let size = 1usize << 22;
    let mut hit: Vec<(usize, bool)> = (0..g.len().div_ceil(size))
        .into_par_iter()
        .flat_map_iter(|b| {
            let (a, e) = (b * size, ((b + 1) * size + k).min(g.len()));
            let mut h = 0u32;
            let mut o = vec![];
            for i in a..e {
                h = (h << 2 | (g[i] & 3) as u32) & mask;
                if i + 1 >= a + k && pre[(h >> 16) as usize] {
                    for s in &seeds {
                        if s.0 == h {
                            let p = i + 1 - k;
                            if p >= s.1 && p - s.1 + l <= g.len() {
                                o.push((p - s.1, s.2))
                            }
                        }
                    }
                }
            }
            o
        })
        .collect();
    hit.sort_unstable();
    hit.dedup();
    hit.into_iter()
        .filter_map(|(p, r)| {
            let s = if r { &rc[..] } else { q };
            let mm = s.iter().zip(&g[p..]).filter(|(a, b)| a != b).count() as u32;
            if mm > max_mm {
                return None;
            }
            let t = rf.start.partition_point(|&x| x <= p) - 1;
            if p + l > rf.start[t + 1] {
                return None;
            }
            let (mut cov, mut full) = (vec![0; ns], vec![0; ns]);
            let x = p - rf.start[t];
            let (lw, window) = (c.parts[0].win0[t], c.parts[0].window);
            for w in lw + x.saturating_sub(1000) / window..=lw + (x + l - 1) / window {
                let all = c.parts.iter().flat_map(|c| c.window_records(w, 0, c.ns));
                for (n, rs) in all.enumerate() {
                    for r in &rs {
                        let v = view(r);
                        if v.flag & 0xF04 != 0 {
                            continue;
                        }
                        let (mut gp, mut qp) = (v.pos as usize, 0usize);
                        for &y in &v.cigar {
                            let m = (y >> 4) as usize;
                            match y & 15 {
                                0 | 7 | 8 => {
                                    if gp <= x && x + l <= gp + m {
                                        cov[n] += 1;
                                        full[n] += (0..l).all(|i| CODE[v.seq[qp + x - gp + i] as usize] == s[i]) as u32
                                    }
                                    gp += m;
                                    qp += m
                                }
                                1 | 4 => qp += m,
                                2 | 3 => gp += m,
                                _ => {}
                            }
                        }
                    }
                }
            }
            Some((p, r, mm, cov, full))
        })
        .collect()
}

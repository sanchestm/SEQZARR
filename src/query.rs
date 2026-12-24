//! Queries behind the xarray view: which rows match a genome range and a set of samples, and allele counts on demand.
use crate::{bam::*, store::*};
use rayon::prelude::*;

/// Row numbers from..to of the read table.
pub type Rows = (usize, usize);

/// Join neighbouring samples into runs, because their reads lie side by side.
fn runs(samples: &[usize]) -> Vec<(usize, usize)> {
    let mut o: Vec<(usize, usize)> = vec![];
    for &s in samples {
        match o.last_mut() {
            Some(l) if l.1 == s => l.1 = s + 1,
            _ => o.push((s, s + 1)),
        }
    }
    o
}

impl Cohort {
    /// Longest stretch of genome that one read covers.
    pub fn max_span(&self) -> usize {
        self.cigars().iter().map(|c| ref_span(c)).max().unwrap_or(0) as usize
    }
    /// Reads of `samples` (sorted) on contig `tid` that start in a..b, or with `overlap` that cover any base of a..b.
    pub fn find_rows(&self, tid: usize, a: usize, b: usize, samples: &[usize], overlap: bool) -> Vec<Rows> {
        let len = self.rf.start[tid + 1] - self.rf.start[tid];
        let b = b.min(len);
        if a >= b || samples.is_empty() {
            return vec![];
        }
        let from = if overlap { a.saturating_sub(self.max_span()) } else { a };
        let (w0, w1) = (from / self.window, (b - 1) / self.window);
        let runs = runs(samples);
        let parts: Vec<Vec<Rows>> = (w0..=w1)
            .into_par_iter()
            .map(|w| {
                let g = self.win0[tid] + w;
                let whole = a <= w * self.window && ((w + 1) * self.window).min(len) <= b;
                let mut o = vec![];
                for &(s0, s1) in &runs {
                    if whole {
                        o.push((self.cell(g, s0).0, self.cell(g, s1 - 1).1));
                        continue;
                    }
                    // neighbouring samples share chunks, so decode the whole run once
                    let (x0, y0) = (self.cell(g, s0).0, self.cell(g, s1 - 1).1);
                    if x0 == y0 {
                        continue;
                    }
                    let all = self.place(x0, y0).0;
                    let id = if overlap { self.z.u32s("reads/cigar_id", x0, y0) } else { vec![] };
                    for s in s0..s1 {
                        let (x, y) = self.cell(g, s);
                        let pos = &all[x - x0..y - x0];
                        let hi = pos.partition_point(|&p| (p as usize) < b);
                        if !overlap {
                            o.push((x + pos.partition_point(|&p| (p as usize) < a), x + hi));
                            continue;
                        }
                        for i in 0..hi {
                            let c = &self.cigars()[id[x - x0 + i] as usize];
                            if pos[i] as usize + (ref_span(c) as usize).max(1) > a {
                                o.push((x + i, x + i + 1))
                            }
                        }
                    }
                }
                o
            })
            .collect();
        let mut o: Vec<Rows> = vec![];
        for (x, y) in parts.into_iter().flatten().filter(|r| r.0 < r.1) {
            match o.last_mut() {
                Some(l) if l.1 == x => l.1 = y,
                _ => o.push((x, y)),
            }
        }
        o
    }
    /// Reads per sample that show the common and the second base at variable sites s0..s1: two [site, sample] tables.
    /// Uses good bases only, and a fragment counts once per site.
    pub fn alleles(&self, s0: usize, s1: usize, samples: &[usize], min_q: u8, min_mapq: u8) -> (Vec<u16>, Vec<u16>) {
        let n = samples.len();
        let mut o = (vec![0u16; (s1 - s0) * n], vec![0u16; (s1 - s0) * n]);
        if s0 == s1 || n == 0 {
            return o;
        }
        let sites = self.z.u32s("consensus/variable_position", s0, s1);
        let second = self.z.read("consensus/second_base", s0, s1);
        let mut column = vec![usize::MAX; self.ns];
        for (i, &s) in samples.iter().enumerate() {
            column[s] = i
        }
        let span = self.max_span();
        let mut windows = vec![];
        for t in 0..self.rf.names.len() {
            let (a, b) = (self.rf.start[t], self.rf.start[t + 1]);
            let (i, j) = (sites.partition_point(|&p| (p as usize) < a), sites.partition_point(|&p| (p as usize) < b));
            if i < j {
                let from = (sites[i] as usize - a).saturating_sub(span) / self.window;
                windows.extend((from..=(sites[j - 1] as usize - a) / self.window).map(|w| self.win0[t] + w))
            }
        }
        let runs = runs(samples);
        let jobs: Vec<(usize, (usize, usize))> =
            windows.iter().flat_map(|&w| runs.iter().map(move |&r| (w, r))).collect();
        let seen: Vec<_> =
            jobs.into_par_iter().map(|(w, (a, b))| self.at_sites(w, a, b, &sites, min_q, min_mapq)).collect();
        for (k, s, base, _, _) in seen.into_iter().flatten() {
            let at = k as usize * n + column[s as usize];
            if base == self.rf.common(sites[k as usize] as usize) {
                o.0[at] = o.0[at].saturating_add(1)
            } else if base == second[k as usize] {
                o.1[at] = o.1[at].saturating_add(1)
            }
        }
        o
    }
}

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
    /// First and last cell of rows x..y.
    fn cells(&self, x: usize, y: usize) -> (usize, usize) {
        let first = if x == 0 { 0 } else { self.ptr.cell(x) };
        let last = if y >= self.n_reads() { self.nw * self.ns } else { self.ptr.edge(y) };
        (first, last - 1)
    }
    pub fn n_reads(&self) -> usize {
        self.z.rows("reads/mapq")
    }
    /// Contigs that have reads among the given rows.
    pub fn contigs_of_rows(&self, within: &[Rows]) -> Vec<usize> {
        let mut o = vec![];
        for &(x, y) in within.iter().filter(|r| r.0 < r.1) {
            let (c0, c1) = self.cells(x, y);
            for t in 0..self.rf.names.len() {
                let (a, b) = ((self.win0[t] * self.ns).max(c0), (self.win0[t + 1] * self.ns).min(c1 + 1));
                if a < b && self.ptr.at(a).max(x) < self.ptr.at(b).min(y) {
                    o.push(t)
                }
            }
        }
        o.sort_unstable();
        o.dedup();
        o
    }
    /// Rows of `samples` (sorted) on `contigs` (sorted; the number after the last contig stands for reads without a
    /// position). With `pos`, reads that start in a..b, or with `overlap` that cover any base of it. Looks only at cells
    /// that `within` (sorted) touches, so narrowing a selection reads nothing outside it.
    pub fn select(
        &self,
        contigs: &[usize],
        pos: Option<Rows>,
        samples: &[usize],
        overlap: bool,
        within: &[Rows],
    ) -> Vec<Rows> {
        let (ns, nc) = (self.ns, self.rf.names.len());
        let runs = runs(samples);
        let all = runs == [(0, ns)];
        // stretches of windows, and the contig positions to compare with where a window is cut
        let mut windows: Vec<(usize, usize, Option<Rows>)> = vec![];
        for &t in contigs {
            if t == nc {
                windows.push((self.nw - 1, self.nw, None));
                continue;
            }
            let (first, len) = (self.win0[t], self.rf.start[t + 1] - self.rf.start[t]);
            let Some((a, b)) = pos else {
                windows.push((first, self.win0[t + 1], None));
                continue;
            };
            let b = b.min(len);
            if a >= b {
                continue;
            }
            let from = if overlap { a.saturating_sub(self.max_span()) } else { a };
            for w in from / self.window..=(b - 1) / self.window {
                let whole = a <= w * self.window && ((w + 1) * self.window).min(len) <= b;
                match windows.last_mut() {
                    Some(l) if whole && l.2.is_none() && l.1 == first + w => l.1 += 1,
                    _ => windows.push((first + w, first + w + 1, if whole { None } else { Some((a, b)) })),
                }
            }
        }
        // groups of neighbouring cells, each with the rows to stay inside
        let mut groups: Vec<(usize, usize, Rows, Option<Rows>)> = vec![];
        let within: Vec<(Rows, (usize, usize))> =
            within.iter().filter(|r| r.0 < r.1).map(|&r| (r, self.cells(r.0, r.1))).collect();
        for &(w0, w1, cut) in &windows {
            for &(r, (c0, c1)) in &within {
                let mut add = |a: usize, b: usize| {
                    if a.max(c0) < b.min(c1 + 1) {
                        groups.push((a.max(c0), b.min(c1 + 1), r, cut))
                    }
                };
                if all {
                    add(w0 * ns, w1 * ns);
                    continue;
                }
                for w in w0.max(c0 / ns)..w1.min(c1 / ns + 1) {
                    runs.iter().for_each(|&(s0, s1)| add(w * ns + s0, w * ns + s1))
                }
            }
        }
        self.ptr.warm(groups.iter().flat_map(|g| [g.0, g.1]));
        let one = |&(c0, c1, r, cut): &(usize, usize, Rows, Option<Rows>)| {
            let (x0, y0) = (self.ptr.at(c0).max(r.0), self.ptr.at(c1).min(r.1));
            let Some((a, b)) = cut else { return vec![(x0, y0)] };
            if x0 >= y0 {
                return vec![];
            }
            // neighbouring samples share chunks, so decode the whole run once
            let all = self.place(x0, y0).0;
            let id = if overlap { self.z.u32s("reads/cigar_id", x0, y0) } else { vec![] };
            let mut o = vec![];
            for c in c0..c1 {
                let (x, y) = (self.ptr.at(c).max(x0), self.ptr.at(c + 1).min(y0));
                if x >= y {
                    continue;
                }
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
            o
        };
        let parts: Vec<Vec<Rows>> = groups.par_iter().map(one).collect();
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

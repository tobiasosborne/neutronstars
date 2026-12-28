//! X-ray spectra folded through the instrument responses, and the Poisson
//! likelihood of the counts. The observables are counts, never fitted fluxes.

use crate::fits::*;
use crate::ism::EDGES_KEV;
use std::io::{Read, Write};
use std::path::Path;

/// Photon energies on which a model spectrum is tabulated. Segments are split
/// at the absorption edges, so each segment holds a smooth function.
#[derive(Clone, Debug, PartialEq)]
pub struct Nodes {
    pub e_kev: Vec<f64>,
    /// first index of each segment, plus the end
    pub seg: Vec<usize>,
}

impl Nodes {
    pub fn new(lo: f64, hi: f64, dln: f64) -> Nodes {
        assert!(lo > 0.03 && hi > lo && dln > 0.0, "Nodes: [{lo}, {hi}] step {dln}");
        let mut cuts = vec![lo];
        cuts.extend(EDGES_KEV.into_iter().filter(|e| *e > lo && *e < hi));
        cuts.push(hi);
        let (mut e, mut seg) = (Vec::new(), vec![0]);
        for w in cuts.windows(2) {
            let n = (((w[1] / w[0]).ln() / dln).ceil() as usize).max(4);
            for i in 0..=n {
                // both ends of a segment lie strictly inside it
                let t = (i as f64 / n as f64).clamp(1e-9, 1.0 - 1e-9);
                e.push(w[0] * (w[1] / w[0]).powf(t));
            }
            seg.push(e.len());
        }
        Nodes { e_kev: e, seg }
    }
    /// Four-point Lagrange weights in ln E at energy `e`: (first index, w).
    pub fn weights(&self, e: f64) -> Option<(usize, [f64; 4])> {
        let k = (0..self.seg.len() - 1)
            .find(|&k| e >= self.e_kev[self.seg[k]] * (1.0 - 2e-8) && e <= self.e_kev[self.seg[k + 1] - 1] * (1.0 + 2e-8))?;
        let (a, b) = (self.seg[k], self.seg[k + 1]);
        let n = b - a;
        let (l0, l1) = (self.e_kev[a].ln(), self.e_kev[b - 1].ln());
        let pos = (e.ln() - l0) / (l1 - l0) * (n - 1) as f64;
        let i = (pos.floor() as isize - 1).clamp(0, n as isize - 4) as usize;
        let mut w = [1.0; 4];
        let x: [f64; 4] = std::array::from_fn(|j| self.e_kev[a + i + j].ln());
        for j in 0..4 {
            for m in 0..4 {
                if m != j {
                    w[j] *= (e.ln() - x[m]) / (x[j] - x[m]);
                }
            }
        }
        Some((a + i, w))
    }
}

/// One stacked spectrum: counts, background and the linear response from
/// photon flux density at the nodes (photons cm^-2 s^-1 keV^-1) to counts.
#[derive(Clone, Debug)]
pub struct Spectrum {
    pub label: String,
    /// bin edges: wavelength in Angstrom (LETG) or energy in keV (pn)
    pub edges: Vec<f64>,
    pub src: Vec<f64>,
    pub bkg: Vec<f64>,
    /// expected background counts in the source region per background count
    pub alpha: f64,
    pub nodes: Nodes,
    /// row-major [bin][node]
    pub resp: Vec<f64>,
}

impl Spectrum {
    pub fn bins(&self) -> usize {
        self.src.len()
    }
    pub fn fold(&self, flux: &[f64], out: &mut [f64]) {
        let n = self.nodes.e_kev.len();
        assert!(flux.len() == n && out.len() == self.bins(), "fold: {} nodes, {} bins", flux.len(), out.len());
        for (row, o) in self.resp.chunks_exact(n).zip(out.iter_mut()) {
            *o = dot(row, flux);
        }
    }
    /// Drop the nodes outside [lo, hi] keV. Returns the largest share of any
    /// bin's counts that is lost for the photon spectrum `f`.
    pub fn trim(&mut self, lo: f64, hi: f64, f: &[f64], used: &dyn Fn(f64) -> bool) -> f64 {
        let n = self.nodes.e_kev.len();
        let keep: Vec<usize> = (0..n).filter(|&i| self.nodes.e_kev[i] >= lo && self.nodes.e_kev[i] <= hi).collect();
        let (a, b) = (keep[0], *keep.last().unwrap() + 1);
        let mut lost = 0.0f64;
        for (k, row) in self.resp.chunks_exact(n).enumerate() {
            if used(0.5 * (self.edges[k] + self.edges[k + 1])) {
                let all = dot(row, f);
                if all > 0.0 {
                    lost = lost.max(1.0 - dot(&row[a..b], &f[a..b]) / all);
                }
            }
        }
        self.resp = self.resp.chunks_exact(n).flat_map(|r| r[a..b].to_vec()).collect();
        let mut seg: Vec<usize> = self.nodes.seg.iter().map(|s| (*s).clamp(a, b) - a).collect();
        seg.dedup();
        self.nodes = Nodes { e_kev: self.nodes.e_kev[a..b].to_vec(), seg };
        lost
    }
    /// Add another spectrum taken with the same binning and node grid.
    pub fn stack(&mut self, o: &Spectrum) {
        assert!(self.edges == o.edges && self.nodes == o.nodes, "stack: grids differ");
        assert!((self.alpha - o.alpha).abs() < 1e-12, "stack: background scales differ");
        for (a, b) in self.src.iter_mut().zip(&o.src) {
            *a += b;
        }
        for (a, b) in self.bkg.iter_mut().zip(&o.bkg) {
            *a += b;
        }
        for (a, b) in self.resp.iter_mut().zip(&o.resp) {
            *a += b;
        }
    }
    pub fn write(&self, path: &Path) {
        let mut f = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
        let head = format!("NSFOLD1 {} {} {} {} {}\n", self.bins(), self.nodes.e_kev.len(), self.nodes.seg.len(), self.alpha, self.label);
        f.write_all(head.as_bytes()).unwrap();
        for v in self.edges.iter().chain(&self.src).chain(&self.bkg).chain(&self.nodes.e_kev) {
            f.write_all(&v.to_le_bytes()).unwrap();
        }
        for v in &self.nodes.seg {
            f.write_all(&(*v as f64).to_le_bytes()).unwrap();
        }
        for v in &self.resp {
            f.write_all(&(*v as f32).to_le_bytes()).unwrap();
        }
    }
    pub fn read(path: &Path) -> Spectrum {
        let mut b = Vec::new();
        std::fs::File::open(path).and_then(|mut f| f.read_to_end(&mut b)).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        Spectrum::parse(&b)
    }
    pub fn parse(b: &[u8]) -> Spectrum {
        let nl = b.iter().position(|c| *c == b'\n').expect("fold file: no header");
        let head = std::str::from_utf8(&b[..nl]).unwrap();
        let mut it = head.splitn(6, ' ');
        assert_eq!(it.next(), Some("NSFOLD1"), "fold file: bad magic");
        let mut int = || it.next().unwrap().parse::<usize>().unwrap();
        let (k, n, s) = (int(), int(), int());
        let alpha: f64 = it.next().unwrap().parse().unwrap();
        let label = it.next().unwrap().to_string();
        let mut p = nl + 1;
        let mut take = |m: usize| -> Vec<f64> {
            let v = b[p..p + 8 * m].chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
            p += 8 * m;
            v
        };
        let (edges, src, bkg, e) = (take(k + 1), take(k), take(k), take(n));
        let seg = take(s).into_iter().map(|x| x as usize).collect();
        assert_eq!(b.len() - p, 4 * k * n, "fold file: response size");
        let resp = b[p..].chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect();
        Spectrum { label, edges, src, bkg, alpha, nodes: Nodes { e_kev: e, seg }, resp }
    }
}

/// Dot product in eight independent lanes, so that the compiler vectorises it.
#[inline]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = [0.0; 8];
    let (ca, cb) = (a.chunks_exact(8), b.chunks_exact(8));
    let tail: f64 = ca.remainder().iter().zip(cb.remainder()).map(|(x, y)| x * y).sum();
    for (x, y) in ca.zip(cb) {
        for i in 0..8 {
            s[i] += x[i] * y[i];
        }
    }
    s.iter().sum::<f64>() + tail
}

/// Add area * redistribution of one ARF/RMF pair to a response matrix.
/// `chan_bin[c]` is the output bin of channel index c (0-based), or None.
pub fn add_response(arf: &Path, rmf: &Path, exposure: f64, chan_bin: &[Option<usize>], nodes: &Nodes, resp: &mut [f64]) {
    let a = read_table(arf, &["SPECRESP"]);
    let m = read_table(rmf, &["MATRIX", "SPECRESP MATRIX"]);
    let (alo, ahi, area) = (a.column("ENERG_LO"), a.column("ENERG_HI"), a.column("SPECRESP"));
    let (mlo, mhi) = (m.column("ENERG_LO"), m.column("ENERG_HI"));
    assert_eq!(alo.len(), mlo.len(), "ARF {} and RMF {} have different energy grids", arf.display(), rmf.display());
    let first = m.cols_first_channel();
    let n = nodes.e_kev.len();
    for i in 0..alo.len() {
        assert!((alo[i] / mlo[i] - 1.0).abs() < 2e-3, "ARF/RMF energy grids differ at row {i}: {} vs {}", alo[i], mlo[i]);
        if area[i] <= 0.0 {
            continue;
        }
        // Three-point Gauss inside each photon-energy bin (pn bins are wide).
        let (mid, half) = (0.5 * (mlo[i] + mhi[i]), 0.5 * (mhi[i] - mlo[i]));
        let mut row: Vec<(usize, f64)> = Vec::with_capacity(12);
        for (z, wz) in [(-0.7745966692414834, 5.0 / 18.0), (0.0, 8.0 / 18.0), (0.7745966692414834, 5.0 / 18.0)] {
            if let Some((j0, w)) = nodes.weights(mid + z * half) {
                row.extend((0..4).map(|q| (j0 + q, wz * w[q])));
            }
        }
        let amp = area[i] * (ahi[i] - alo[i]) * exposure;
        let (fc, nc, mat) = (m.cell("F_CHAN", i), m.cell("N_CHAN", i), m.cell("MATRIX", i));
        let groups = m.cell("N_GRP", i)[0] as usize;
        let mut p = 0;
        for g in 0..groups {
            for c in 0..nc[g] as usize {
                let ch = fc[g] as usize + c - first;
                if let Some(k) = chan_bin.get(ch).copied().flatten() {
                    for (j, w) in &row {
                        resp[k * n + j] += amp * mat[p] * w;
                    }
                }
                p += 1;
            }
        }
    }
}

impl Table {
    /// First channel number of an RMF (TLMIN of F_CHAN, OGIP default 1).
    fn cols_first_channel(&self) -> usize {
        for f in 1..=self.key("TFIELDS") as usize {
            if self.header.get(&format!("TTYPE{f}")).is_some_and(|n| n == "F_CHAN") {
                return self.header.get(&format!("TLMIN{f}")).and_then(|v| v.parse().ok()).unwrap_or(1);
            }
        }
        panic!("RMF without F_CHAN")
    }
}

/// Profile-likelihood statistic for Poisson counts with a measured Poisson
/// background: -2 ln L relative to the saturated model, with the background
/// rate of each bin maximised analytically (Cash with background).
pub fn w_stat(src: f64, bkg: f64, alpha: f64, model: f64) -> f64 {
    debug_assert!(src >= 0.0 && bkg >= 0.0 && alpha > 0.0 && model >= 0.0, "w_stat: {src} {bkg} {alpha} {model}");
    // maximise over b: src ln(m + a b) + bkg ln b - (m + a b) - b
    // a (1 + a) b^2 - [a (src + bkg) - (1 + a) m] b - bkg m = 0
    let (qa, qb, qc) = (alpha * (1.0 + alpha), (1.0 + alpha) * model - alpha * (src + bkg), -bkg * model);
    let disc = (qb * qb - 4.0 * qa * qc).sqrt();
    let b = if qb <= 0.0 { (-qb + disc) / (2.0 * qa) } else if qc == 0.0 { 0.0 } else { -2.0 * qc / (qb + disc) };
    let mu = model + alpha * b;
    let term = |n: f64, m: f64| if n == 0.0 { m } else { m - n + n * (n / m).ln() };
    2.0 * (term(src, mu) + term(bkg, b))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn w_stat_limits() {
        // no background counts, model 2, no source counts: C(0|2) = 4 (analysis note 7.1)
        let c0 = w_stat(0.0, 0.0, 1e-9, 2.0);
        println!("C(0|2): expected 4 computed {c0} tol 1e-8");
        assert!((c0 - 4.0).abs() < 1e-8);
        // exact match is zero
        let z = w_stat(30.0, 100.0, 0.1, 20.0);
        println!("saturated: expected 0 computed {z:.2e}");
        assert!(z.abs() < 1e-12);
        // Gaussian limit: chi^2 with variance S + alpha^2 B
        let (s, b, a) = (1.0e6, 5.0e6, 0.1);
        let m = s - a * b + 1200.0;
        let want = 1200.0f64.powi(2) / (s + a * a * b);
        let got = w_stat(s, b, a, m);
        println!("Gaussian limit: expected {want:.4} computed {got:.4} tol 0.5 %");
        assert!((got / want - 1.0).abs() < 5e-3);
        // brute-force maximisation over the background
        let (s, b, a, m) = (7.0f64, 23.0f64, 0.3f64, 4.0f64);
        let ll = |x: f64| s * (m + a * x).ln() + b * x.ln() - (m + a * x) - x;
        let best = (1..400000).map(|i| ll(i as f64 * 2e-4)).fold(f64::MIN, f64::max);
        let sat = s * s.ln() - s + b * b.ln() - b;
        let got = w_stat(s, b, a, m);
        println!("brute force: expected {:.8} computed {got:.8}", 2.0 * (sat - best));
        assert!((got - 2.0 * (sat - best)).abs() < 1e-6);
    }

    #[test]
    fn node_interpolation_is_accurate_across_edges() {
        let n = Nodes::new(0.06, 2.4, 0.0125);
        let f = |e: f64| e * e / (e / 0.0635f64).exp_m1() * (-1e20 * crate::ism::sigma_mm83(e)).exp();
        let v: Vec<f64> = n.e_kev.iter().map(|e| f(*e)).collect();
        // Below 0.1 keV the optical depth exceeds 4 and no photon is detected, so
        // the relative error is required where the instrument sees the star and
        // the absolute error, against the peak, everywhere.
        let peak = v.iter().cloned().fold(0.0, f64::max);
        let (mut rel, mut abs): (f64, f64) = (0.0, 0.0);
        for i in 0..5000 {
            let e = 0.0601 * (2.39f64 / 0.0601).powf(i as f64 / 4999.0);
            let (j, w) = n.weights(e).unwrap();
            let got: f64 = (0..4).map(|q| w[q] * v[j + q]).sum();
            abs = abs.max((got - f(e)).abs() / peak);
            if (0.1..1.5).contains(&e) {
                rel = rel.max((got / f(e) - 1.0).abs());
            }
        }
        println!("{} nodes: worst relative error in 0.1-1.5 keV {rel:.1e} (tol 2e-3), worst absolute error / peak {abs:.1e} (tol 2e-5)", n.e_kev.len());
        assert!(rel < 2e-3 && abs < 2e-5);
    }
}

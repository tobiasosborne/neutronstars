//! The joint likelihood: X-ray counts, HST magnitudes, pulse amplitude.
//!
//! Counts carry a calibration error that is correlated in energy. With S the
//! expected counts of a reference model and x = ln E, the covariance is
//!
//!   C_ij = delta_ij (N_i + alpha^2 B_i) + S_i S_j K_ij,
//!   K_ij = [f_c^2 + f_e^2 delta(epoch)] exp(-(x_i - x_j)^2 / 2 ell^2).
//!
//! f_c = 5 % and f_e = 3 % are measured, not assumed: blackbody fits to LETG
//! and pn describe their own counts to a few per cent, and the photon spectra
//! they infer for the same constant star differ by 4 to 10 % over 0.25 to
//! 0.7 keV; two LETG epochs differ by up to 4 %. C does not depend on the
//! tested model, so chi^2 is a fixed quadratic form in the photon spectrum.

use crate::consts::*;
use crate::engine::*;
use crate::ism::sigma_mm83;
use crate::xray::*;
use ns_phot::{FastPhot, MAX_BANDS, R5Harness};
use std::path::Path;

/// chi^2 = c0 - 2 b.f + f.G.f in the photon spectrum f at the nodes.
pub struct Quadratic {
    pub name: String,
    pub bins: usize,
    c0: f64,
    b: Vec<f64>,
    g: Vec<f64>,
    /// expected-count response, kept for residuals
    pub resp: Vec<f64>,
    pub data: Vec<f64>,
    pub sigma: Vec<f64>,
    /// bin centre, keV, and epoch
    pub e_bin: Vec<(f64, usize)>,
}

/// Lower Cholesky factor of a symmetric positive matrix, row-major.
pub fn cholesky(a: &mut [f64], n: usize) {
    for j in 0..n {
        let (head, tail) = a.split_at_mut((j + 1) * n);
        let rj = &mut head[j * n..];
        let d = rj[j] - dot(&rj[..j], &rj[..j]);
        assert!(d > 0.0, "cholesky: pivot {d:e} at row {j}");
        let d = d.sqrt();
        rj[j] = d;
        for row in tail.chunks_exact_mut(n) {
            row[j] = (row[j] - dot(&row[..j], &rj[..j])) / d;
        }
    }
}

impl Quadratic {
    /// `sets`: spectra that share one calibration field, one per epoch or side
    /// with its epoch number; `range` in keV; `reference` gives S for each set.
    pub fn new(name: &str, sets: &[(&Spectrum, usize)], range: (f64, f64), wavelength: bool, reference: &dyn Fn(&Spectrum) -> Vec<f64>, cal: (f64, f64, f64)) -> Quadratic {
        let nn = sets[0].0.nodes.e_kev.len();
        let (mut data, mut var, mut s, mut e_bin, mut resp) = (vec![], vec![], vec![], vec![], vec![]);
        for (sp, epoch) in sets {
            assert!(sp.nodes == sets[0].0.nodes, "Quadratic: node grids differ");
            let r = reference(sp);
            for k in 0..sp.bins() {
                let mid = 0.5 * (sp.edges[k] + sp.edges[k + 1]);
                let e = if wavelength { HC_KEV_ANGSTROM / mid } else { mid };
                // detector gaps: fewer than ten counts expected, chosen by the
                // reference model so that the data do not select themselves
                if e < range.0 || e > range.1 || r[k] < 10.0 {
                    continue;
                }
                data.push(sp.src[k] - sp.alpha * sp.bkg[k]);
                var.push(r[k] + sp.alpha * (1.0 + sp.alpha) * sp.bkg[k]);
                s.push(r[k]);
                e_bin.push((e, *epoch));
                resp.extend_from_slice(&sp.resp[k * nn..(k + 1) * nn]);
            }
        }
        let n = data.len();
        let mut c = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                let dx = (e_bin[i].0 / e_bin[j].0).ln() / cal.2;
                let f2 = cal.0 * cal.0 + if e_bin[i].1 == e_bin[j].1 { cal.1 * cal.1 } else { 0.0 };
                c[i * n + j] = s[i] * s[j] * f2 * (-0.5 * dx * dx).exp() + if i == j { var[i] } else { 0.0 };
            }
        }
        let sigma = (0..n).map(|i| c[i * n + i].sqrt()).collect();
        cholesky(&mut c, n);
        // whiten: solve L y = rhs for the data and every response column
        let mut w = vec![0.0; n * (nn + 1)];
        for i in 0..n {
            w[i * (nn + 1)] = data[i];
            w[i * (nn + 1) + 1..(i + 1) * (nn + 1)].copy_from_slice(&resp[i * nn..(i + 1) * nn]);
            let (done, rest) = w.split_at_mut(i * (nn + 1));
            let row = &mut rest[..nn + 1];
            for j in 0..i {
                let l = c[i * n + j];
                for (a, b) in row.iter_mut().zip(&done[j * (nn + 1)..(j + 1) * (nn + 1)]) {
                    *a -= l * b;
                }
            }
            row.iter_mut().for_each(|a| *a /= c[i * n + i]);
        }
        let (mut c0, mut b, mut g) = (0.0, vec![0.0; nn], vec![0.0; nn * nn]);
        for row in w.chunks_exact(nn + 1) {
            c0 += row[0] * row[0];
            for i in 0..nn {
                b[i] += row[0] * row[i + 1];
                for j in 0..nn {
                    g[i * nn + j] += row[i + 1] * row[j + 1];
                }
            }
        }
        Quadratic { name: name.into(), bins: n, c0, b, g, resp, data, sigma, e_bin }
    }
    pub fn chi2(&self, f: &[f64]) -> f64 {
        let n = self.b.len();
        assert_eq!(f.len(), n);
        let mut q = 0.0;
        for (row, fi) in self.g.chunks_exact(n).zip(f) {
            q += fi * dot(row, f);
        }
        self.c0 - 2.0 * dot(&self.b, f) + q
    }
    /// data/model - 1 in bands of keV, all epochs together.
    pub fn residuals(&self, f: &[f64], edges: &[f64]) -> Vec<f64> {
        let n = self.b.len();
        edges
            .windows(2)
            .map(|w| {
                let (mut d, mut m) = (0.0, 0.0);
                for (i, (e, _)) in self.e_bin.iter().enumerate() {
                    if *e >= w[0] && *e < w[1] {
                        d += self.data[i];
                        m += dot(&self.resp[i * n..(i + 1) * n], f);
                    }
                }
                d / m - 1.0
            })
            .collect()
    }
}

/// hc in keV Angstrom.
pub const HC_KEV_ANGSTROM: f64 = H_PLANCK * C_LIGHT / EV * 1e5;

/// Observed pulse amplitude of the pn light curve and its error
/// (obs.rxj1856-pulse-amplitude): "0.96+-0.06 %".
pub const PULSE: (f64, f64) = (0.0096, 0.0006);

pub struct Joint {
    /// photon energies of the X-ray nodes, keV
    pub e_kev: Vec<f64>,
    pub sigma_h: Vec<f64>,
    pub letg: Quadratic,
    pub pn: Quadratic,
    pub hst: R5Harness,
    pub fast: FastPhot,
    /// observed frequencies: X-ray nodes, then the photometry nodes
    pub nu: Vec<f64>,
    pub n_x: usize,
    /// summed pn response 0.12 to 1.2 keV, for the pulse amplitude
    pulse_row: Vec<f64>,
}

/// chi^2 by data set.
#[derive(Clone, Copy, Debug, Default)]
pub struct Chi2 {
    pub letg: f64,
    pub pn: f64,
    pub hst: f64,
    pub pulse: f64,
    pub amplitude: f64,
}

/// Interstellar and viewing parameters of one evaluation.
#[derive(Clone, Copy, Debug)]
pub struct View {
    /// (R_inf / d)^2
    pub dilution: f64,
    pub n_h20: f64,
    pub a_v: f64,
    pub inclination: f64,
    pub obliquity: f64,
}

/// Flux in (R_inf/d)^2 units (per Hz) to photons cm^-2 s^-1 keV^-1.
pub fn photons(nu: f64) -> f64 {
    1e3 * EV / (H_PLANCK * H_PLANCK * nu)
}

fn reference(sp: &Spectrum, p: [f64; 3]) -> Vec<f64> {
    // absorbed blackbody: kT keV, km at 120 pc, 1e20 cm^-2
    let a = std::f64::consts::PI * (p[1] * 1e5 / (120.0 * PARSEC)).powi(2);
    let f: Vec<f64> = sp
        .nodes
        .e_kev
        .iter()
        .map(|e| {
            let nu = kev_to_hz(*e);
            a * planck_nu(nu, p[0] * 1e3 * EV / K_B) * photons(nu) * (-p[2] * 1e20 * sigma_mm83(*e)).exp()
        })
        .collect();
    let mut m = vec![0.0; sp.bins()];
    sp.fold(&f, &mut m);
    m
}

impl Joint {
    /// `data`: the crate's data directory; `refs`: the repository's refs.
    pub fn load(data: &Path, refs: &Path) -> Joint {
        let read = |n: &str| Spectrum::read(&data.join(format!("{n}.fold")));
        let l: Vec<Spectrum> = ["letg_2000_2001_m", "letg_2000_2001_p", "letg_2013_2019_m", "letg_2013_2019_p"].map(read).into();
        let p: Vec<Spectrum> = ["pn_e1", "pn_e2", "pn_e3"].map(read).into();
        let (rl, rp) = (|s: &Spectrum| reference(s, [0.0621, 5.13, 0.96]), |s: &Spectrum| reference(s, [0.0627, 4.6, 0.41]));
        let sets: Vec<(&Spectrum, usize)> = l.iter().zip([0, 0, 1, 1]).collect();
        let letg = Quadratic::new("LETG", &sets, (0.13, 0.62), true, &rl, (0.05, 0.03, 0.15));
        let sets: Vec<(&Spectrum, usize)> = p.iter().zip([0, 1, 2]).collect();
        let pn = Quadratic::new("pn", &sets, (0.30, 0.80), false, &rp, (0.05, 0.03, 0.15));
        let e_kev = l[0].nodes.e_kev.clone();
        let n = e_kev.len();
        let mut pulse_row = vec![0.0; n];
        for k in 0..p[0].bins() {
            if p[0].edges[k] >= 0.119 && p[0].edges[k + 1] <= 1.2001 {
                for (a, b) in pulse_row.iter_mut().zip(&p[0].resp[k * n..(k + 1) * n]) {
                    *a += b;
                }
            }
        }
        let hst = R5Harness::load(refs).expect("R5 harness");
        let fast = hst.fast_smooth().expect("fast photometry");
        let mut nu: Vec<f64> = e_kev.iter().map(|e| kev_to_hz(*e)).collect();
        nu.extend_from_slice(fast.nodes_hz());
        Joint { sigma_h: e_kev.iter().map(|e| sigma_mm83(*e)).collect(), n_x: n, e_kev, letg, pn, hst, fast, nu, pulse_row }
    }

    /// Phase-averaged unabsorbed spectrum and its first cosine harmonic from
    /// Legendre moments, times the dilution.
    pub fn view(&self, moments: &[f64], v: &View) -> (Vec<f64>, Vec<f64>) {
        let ne = self.nu.len();
        assert_eq!(moments.len(), L_EVEN * ne);
        let (mean, first) = phase_moments(v.inclination, v.obliquity);
        let (mut f0, mut f1) = (vec![0.0; ne], vec![0.0; ne]);
        for l in 0..L_EVEN {
            let m = &moments[l * ne..(l + 1) * ne];
            for i in 0..ne {
                f0[i] += v.dilution * mean[l] * m[i];
                f1[i] += v.dilution * first[l] * m[i];
            }
        }
        (f0, f1)
    }

    /// Absorbed photon spectrum at the X-ray nodes.
    pub fn absorbed(&self, f: &[f64], n_h20: f64) -> Vec<f64> {
        (0..self.n_x).map(|i| f[i] * photons(self.nu[i]) * (-n_h20 * 1e20 * self.sigma_h[i]).exp()).collect()
    }

    pub fn chi2(&self, moments: &[f64], v: &View) -> Chi2 {
        let (f0, f1) = self.view(moments, v);
        let (x0, x1) = (self.absorbed(&f0, v.n_h20), self.absorbed(&f1, v.n_h20));
        let amplitude = dot(&self.pulse_row, &x1).abs() / dot(&self.pulse_row, &x0);
        let hst = self.hst.chi2(&self.fast, &f0[self.n_x..], v.a_v).expect("photometry");
        Chi2 { letg: self.letg.chi2(&x0), pn: self.pn.chi2(&x0), hst, pulse: ((amplitude - PULSE.0) / PULSE.1).powi(2), amplitude }
    }

    /// Model and observed ST magnitudes are compared by the harness; this
    /// returns the model magnitudes in its band order.
    pub fn magnitudes(&self, moments: &[f64], v: &View) -> Vec<f64> {
        let (f0, _) = self.view(moments, v);
        let mut m = [0.0; MAX_BANDS];
        self.fast.mags_into(&f0[self.n_x..], v.a_v, &mut m).expect("photometry");
        m[..self.fast.bands()].to_vec()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_reproduces_the_matrix() {
        let n = 30;
        let a: Vec<f64> = (0..n * n).map(|k| { let (i, j) = (k / n, k % n); (-(i as f64 - j as f64).powi(2) / 50.0).exp() + if i == j { 0.5 } else { 0.0 } }).collect();
        let mut l = a.clone();
        cholesky(&mut l, n);
        let mut worst = 0.0f64;
        for i in 0..n {
            for j in 0..=i {
                let s: f64 = (0..=j).map(|k| l[i * n + k] * l[j * n + k]).sum();
                worst = worst.max((s - a[i * n + j]).abs());
            }
        }
        println!("L L^T against A: worst {worst:.1e} tol 1e-14");
        assert!(worst < 1e-14);
    }

    #[test]
    fn quadratic_form_equals_the_direct_statistic_without_calibration_error() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
        let sp = Spectrum::read(&root.join("letg_2000_2001_m.fold"));
        let r = |s: &Spectrum| reference(s, [0.0621, 5.13, 0.96]);
        let q = Quadratic::new("t", &[(&sp, 0)], (0.13, 0.62), true, &r, (0.0, 0.0, 0.1));
        let f: Vec<f64> = sp.nodes.e_kev.iter().map(|e| { let nu = kev_to_hz(*e); 1.1 * std::f64::consts::PI * (5e5 / (120.0 * PARSEC)).powi(2) * planck_nu(nu, 7.2e5) * photons(nu) * (-0.8e20 * sigma_mm83(*e)).exp() }).collect();
        let n = f.len();
        let direct: f64 = (0..q.bins).map(|i| ((q.data[i] - dot(&q.resp[i * n..(i + 1) * n], &f)) / q.sigma[i]).powi(2)).sum();
        let got = q.chi2(&f);
        println!("chi^2: direct sum {direct:.8}, quadratic form {got:.8}, {} bins, tol 1e-6", q.bins);
        assert!((got - direct).abs() < 1e-6 * direct);
    }
}

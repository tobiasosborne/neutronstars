//! Thin hydrogen layer over a condensed surface, isothermal limit.
//!
//! A layer and a base in LTE at one temperature obey Kirchhoff's law as one
//! body, so no transfer equation is needed. A ray of mode j' that enters with
//! B/2 is weakened by exp(-tau_j'/mu), reflected with R[j][j'], weakened again:
//!
//!   J = 1 - (1/2) sum_jj' exp(-tau_j/mu) R_jj' exp(-tau_j'/mu).
//!
//! tau_j is the absorption depth of normal mode j through the whole column,
//! from the opacities of lane `micro` (pipeline.mode-opacities): fully ionised
//! hydrogen, magnetic free-free absorption with the proton resonance, vacuum
//! polarisation in the mode vectors.
//!
//! What this leaves out, and which way it moves the optical excess:
//! * the temperature gradient. In radiative equilibrium the outer layer is
//!   cooler than the base, so the real optical flux is lower: this is an upper
//!   bound at given base temperature. It is no bound on the optical excess at a
//!   given X-ray spectrum, because a thick layer also hardens the X-rays. The
//!   solved layers in `atmos` decide that; this module is their analytic limit;
//! * scattering, tau_es = 0.4 y at most, which matters only for the O mode
//!   above 1 keV;
//! * bound species, which add opacity below 1 keV at these fields;
//! * mode conversion at the vacuum resonance.

use crate::condensed::*;
use crate::consts::*;
use crate::kernel::SpectralModel;
use crate::surfaces::Condensed;
use ns_micro::constants as mc;
use ns_micro::ffmag::coulomb_logs;
use ns_micro::gaunt::{gaunt_thermal, gaunt_thermal_born};
use ns_micro::modes::{Channel, channel, modes};
use ns_micro::vacuum::{Vacuum, vacuum};
use rayon::prelude::*;

/// Smooth functions behind the free-free rate, tabulated in logarithms:
/// Lambda_0, Lambda_1 in (omega/omega_cp, zeta_e), because their structure sits
/// at the proton-cyclotron harmonics, and the non-Born ratio in (u, T).
pub struct RateTable {
    logs: Vec<[f64; 2]>,
    born: Vec<f64>,
}

const X: (f64, f64, usize) = (1e-3, 800.0, 560);
const U: (f64, f64, usize) = (5e-3, 400.0, 64);
const ZE: (f64, f64, usize) = (60.0, 2e5, 16);
const TT: (f64, f64, usize) = (5e4, 3e6, 16);

fn axis(a: (f64, f64, usize), i: usize) -> f64 {
    a.0 * (a.1 / a.0).powf(i as f64 / (a.2 - 1) as f64)
}
/// Cubic Lagrange weights on a uniform logarithmic axis.
fn locate(a: (f64, f64, usize), ln_v: f64) -> (usize, [f64; 4]) {
    let p = (ln_v - a.0.ln()) / (a.1 / a.0).ln() * (a.2 - 1) as f64;
    assert!(p > -1e-9 && p < (a.2 - 1) as f64 + 1e-9, "RateTable: {:e} outside {a:?}", ln_v.exp());
    let i = (p.floor() as isize - 1).clamp(0, a.2 as isize - 4) as usize;
    let x = p - i as f64;
    let (a0, a1, a2, a3) = (x, x - 1.0, x - 2.0, x - 3.0);
    (i, [-a1 * a2 * a3 / 6.0, a0 * a2 * a3 / 2.0, -a0 * a1 * a3 / 2.0, a0 * a1 * a2 / 6.0])
}

impl RateTable {
    pub fn new() -> RateTable {
        let logs = (0..X.2 * ZE.2).into_par_iter().map(|k| { let z = axis(ZE, k % ZE.2); let (a, b) = coulomb_logs(axis(X, k / ZE.2) * z * mc::ME_MP, z); [a.ln(), b.ln()] }).collect();
        let born = (0..U.2 * TT.2).into_par_iter().map(|k| { let (u, t) = (axis(U, k / TT.2), axis(TT, k % TT.2)); (gaunt_thermal(u, mc::RY / (mc::KB * t)) / gaunt_thermal_born(u)).ln() }).collect();
        RateTable { logs, born }
    }
    /// nu_ei/n_e for (alpha = 0, |alpha| = 1), cm^3/s: the same expression as
    /// `Micro::collision_rate_exact` (opacity.ff-effective-frequency).
    pub fn rate(&self, nu: f64, t: f64, b: f64) -> [f64; 2] {
        let u = H_PLANCK * nu / (K_B * t);
        let (iu, wu) = locate(U, u.ln());
        let (ix, wx) = locate(X, (nu * 2.0 * std::f64::consts::PI / mc::omega_cp(b)).ln());
        let (iz, wz) = locate(ZE, (HBAR * omega_ce(b) / (K_B * t)).ln());
        let (it, wt) = locate(TT, t.ln());
        let (mut l, mut nb) = ([0.0; 2], 0.0);
        for a in 0..4 {
            for c in 0..4 {
                let v = self.logs[(ix + a) * ZE.2 + iz + c];
                l[0] += wx[a] * wz[c] * v[0];
                l[1] += wx[a] * wz[c] * v[1];
                nb += wu[a] * wt[c] * self.born[(iu + a) * TT.2 + it + c];
            }
        }
        let pre = 4.0 / 3.0 * (2.0 * std::f64::consts::PI / (mc::ME * K_B * t)).sqrt() * E2 * E2 / (H_PLANCK * nu) * -(-u).exp_m1();
        [pre * (l[0] + nb).exp(), pre * (l[1] + nb).exp()]
    }
}

impl Default for RateTable {
    fn default() -> Self {
        RateTable::new()
    }
}

/// Reference gravity of the layer, cm/s^2. Free-free depth scales as g y^2, so
/// another gravity is the same layer with y rescaled by sqrt(g/G_REF).
pub const G_REF: f64 = 2e14;

/// Isothermal hydrogen layers of several columns over one condensed base.
pub struct ThinLayer {
    pub base: Condensed,
    /// column masses, g/cm^2, increasing
    pub y: Vec<f64>,
    pub rates: RateTable,
    pub temps: Vec<f64>,
}

/// Points of the depth integral per decade of density.
const PER_DECADE: usize = 4;

impl ThinLayer {
    pub fn new(base: Condensed, y: &[f64]) -> ThinLayer {
        assert!(y.windows(2).all(|w| w[1] > w[0]) && y[0] > 0.0, "ThinLayer: columns {y:?}");
        let temps = (0..8).map(|i| 1.1e5 * (1.35e6f64 / 1.1e5).powf(i as f64 / 7.0)).collect();
        ThinLayer { base, y: y.to_vec(), rates: RateTable::new(), temps }
    }

    /// Absorption depth of the modes [X, O] through each column, for a vertical
    /// ray: d tau = kappa(rho) dy with rho = g m_H y/(2 k T) (isothermal,
    /// hydrostatic, fully ionised). `cos_kb` is k.B/|B|.
    pub fn depths(&self, nu: f64, t: f64, b: f64, vac: &Vacuum, cos_kb: f64, out: &mut Vec<[f64; 2]>) {
        let w = 2.0 * std::f64::consts::PI * nu;
        let (we, wp) = (mc::omega_ce(b), mc::omega_cp(b));
        let per_y = G_REF * mc::MH / (2.0 * K_B * t); // rho / y
        let r = self.rates.rate(nu, t, b);
        let g = |m: f64| 2.0 / 3.0 * E2 * w * w / (m * C_LIGHT.powi(3));
        let kappa = |y: f64| -> [f64; 2] {
            let rho = per_y * y;
            let ne = rho / mc::MH;
            let wpe2 = 4.0 * std::f64::consts::PI * E2 * ne / mc::ME;
            let ch: [Channel<f64>; 3] = std::array::from_fn(|a| {
                let s = a as f64 - 1.0;
                channel(w, w + s * we, w - s * wp, g(mc::ME), g(mc::MP), mc::ME_MP, ne * r[usize::from(a != 1)])
            });
            let m = modes(std::array::from_fn(|a| -wpe2 * ch[a].h), vac, cos_kb.clamp(-1.0, 1.0));
            std::array::from_fn(|j| (0..3).map(|a| m.e2[j][a] * ch[a].ff).sum::<f64>() * wpe2 / (rho * C_LIGHT))
        };
        // trapezium in ln y; below the first point kappa ~ y
        out.clear();
        let y0 = 1e-3 * self.y[0];
        let mut k0 = kappa(y0);
        let mut acc = [0.5 * k0[0] * y0, 0.5 * k0[1] * y0];
        let mut y_prev = y0;
        for &yt in &self.y {
            let n = ((yt / y_prev).log10() * PER_DECADE as f64).ceil().max(1.0) as usize;
            let h = (yt / y_prev).ln() / n as f64;
            for i in 1..=n {
                let y1 = y_prev * (h * i as f64).exp();
                let k1 = kappa(y1);
                for j in 0..2 {
                    // exact for a power law kappa y ~ y^p between the points
                    let (f0, f1) = (k0[j] * y1 * (-h).exp(), k1[j] * y1);
                    let p = (f1 / f0).ln();
                    acc[j] += if p.abs() < 1e-6 { f0 * h } else { (f1 - f0) / p * h };
                }
                k0 = k1;
            }
            y_prev = yt;
            out.push(acc);
        }
    }

    /// J for all columns at one direction; `out[iy][it][e]` flattened.
    pub fn emissivities(&self, nu: &[f64], temps: &[f64], b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]) {
        let (ny, nt, ne) = (self.y.len(), temps.len(), nu.len());
        assert_eq!(out.len(), ny * nt * ne);
        let s = self.base.surface(b);
        let vac = vacuum(b);
        let cos_kb = mu * theta_bn.cos() + (1.0 - mu * mu).sqrt() * theta_bn.sin() * phi_k.cos();
        // the incident ray is the specular partner: another angle to the field
        let cos_in = -mu * theta_bn.cos() + (1.0 - mu * mu).sqrt() * theta_bn.sin() * phi_k.cos();
        let (mut up, mut down) = (Vec::with_capacity(ny), Vec::with_capacity(ny));
        for (e, v) in nu.iter().enumerate() {
            let d = s.dielectric(*v);
            let r = |p: f64| mode_reflectivity(&reflect_tensor(&d, mu, field_in_wave_frame(theta_bn, p)), mu, theta_bn, p);
            let (ra, rb) = (r(phi_k), r(-phi_k));
            for (it, t) in temps.iter().enumerate() {
                self.depths(*v, *t, b, &vac, cos_kb, &mut up);
                self.depths(*v, *t, b, &vac, cos_in, &mut down);
                for iy in 0..ny {
                    let mut lost = 0.0;
                    for j in 0..2 {
                        for jj in 0..2 {
                            lost += 0.25 * (ra[j][jj] + rb[j][jj]) * (-(up[iy][j] + down[iy][jj]) / mu).exp();
                        }
                    }
                    out[(iy * nt + it) * ne + e] = 1.0 - lost;
                }
            }
        }
    }
}

impl SpectralModel for ThinLayer {
    fn ratio(&self, _: &[f64], _: f64, _: f64, _: f64, _: f64, _: f64, _: &mut [f64]) {
        unreachable!("ThinLayer is a family: use `ratios`")
    }
    fn variants(&self) -> usize {
        self.y.len()
    }
    fn ratios(&self, nu: &[f64], temps: &[f64], b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]) {
        self.emissivities(nu, temps, b, theta_bn, mu, phi_k, out);
    }
    fn temperatures(&self) -> Vec<f64> {
        self.temps.clone()
    }
    fn label(&self) -> String {
        format!("isothermal ionised H over {}", self.base.label())
    }
    fn variant_label(&self, i: usize) -> String {
        format!("{} y={:.1e} g/cm2", self.label(), self.y[i])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ns_micro::{Config, Matter, Micro};

    #[test]
    fn rates_and_depths_match_the_certified_opacities_of_micro() {
        let tab = RateTable::new();
        let mut worst = 0.0f64;
        let mut worst_tau = 0.0f64;
        let layer = ThinLayer::new(Condensed::iron(Ions::Free, 1.0), &[0.03, 1.0]);
        for b in [3.3e12, 2.7e13, 8e13] {
            let m = Micro::new(Config { b, matter: Matter::Ionised, non_born: Default::default() }).unwrap();
            for e in [0.0023, 0.031, 0.17, 0.45, 1.3] {
                let nu = kev_to_hz(e);
                let line = m.line(nu).unwrap();
                for t in [1.7e5, 5.5e5, 1.1e6] {
                    let (g, w) = (tab.rate(nu, t, b), m.collision_rate_exact(nu, t, t));
                    let d = (g[0] / w[0] - 1.0).abs().max((g[1] / w[1] - 1.0).abs());
                    if d > 1e-2 { println!("  rate: B {b:.1e} E {e} T {t:.1e} omega/omega_cp {:.3}: {:.4} of exact", e / (6.3047e-15 * b), g[1] / w[1]); }
                    // the cusp at omega_cp itself is rounded by the table; the
                    // X mode has tau ~ 1e3 there
                    let x = e / (6.3047e-15 * b);
                    worst = worst.max(if (x - 1.0).abs() < 0.01 { d / 6.0 } else { d });
                    // depth against a fine integral of micro's own opacity
                    let mut got = vec![];
                    layer.depths(nu, t, b, &vacuum(b), 0.45, &mut got);
                    let n = 1500;
                    let mut want = [0.0; 2];
                    let per_y = G_REF * mc::MH / (2.0 * K_B * t);
                    for i in 0..n {
                        let y = (i as f64 + 0.5) / n as f64;
                        let o = line.eval(&m.point(per_y * y, t).unwrap(), 0.45);
                        for j in 0..2 {
                            want[j] += o.kappa_abs[j] / n as f64;
                        }
                    }
                    for j in 0..2 {
                        let d = (got[1][j] / want[j] - 1.0).abs();
                        if d > 0.1 { println!("  B {b:.1e} E {e} T {t:.1e} mode {j}: tau {:.4e} micro {:.4e}", got[1][j], want[j]); }
                        worst_tau = worst_tau.max(d.min((got[1][j] - want[j]).abs()));
                    }
                }
            }
        }
        println!("free-free rate from the table against micro's exact kernel: worst {worst:.1e} tol 1e-2 (6e-2 within 1 % of omega_cp)");
        println!("depth of y = 1 against micro's opacity integrated on 1500 points: worst min(relative, absolute) {worst_tau:.1e} tol 0.1");
        assert!(worst < 1e-2 && worst_tau < 0.1);
    }

    #[test]
    fn limits_of_the_thin_layer() {
        // y -> 0 is the bare surface; y -> infinity is a blackbody
        let base = Condensed::iron(Ions::Fixed, 1.0);
        let l = ThinLayer::new(base, &[1e-9, 1e6]);
        let nu: Vec<f64> = [0.003, 0.1, 0.4].iter().map(|e| kev_to_hz(*e)).collect();
        let mut out = vec![0.0; 2 * 3];
        l.emissivities(&nu, &[6e5], 1e13, 0.7, 0.6, 1.1, &mut out);
        let mut bare = vec![0.0; 3];
        base.ratio(&nu, 6e5, 1e13, 0.7, 0.6, 1.1, &mut bare);
        println!("y = 1e-9: {:?} bare surface {:?} tol 1e-6; y = 1e6: {:?} expected 1", &out[..3], bare, &out[3..]);
        assert!((0..3).all(|i| (out[i] - bare[i]).abs() < 1e-6 && (out[3 + i] - 1.0).abs() < 1e-6));
    }
}

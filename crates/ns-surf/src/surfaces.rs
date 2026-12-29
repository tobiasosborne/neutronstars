//! Surface models behind the one interface `SpectralModel`.

use crate::condensed::*;
use crate::consts::*;
use crate::kernel::SpectralModel;

/// Bare condensed surface: matter fills the half-space z < 0 at the
/// zero-pressure density times `eta_rho` (rt.cond-surface-density-ion-sphere).
#[derive(Clone, Copy, Debug)]
pub struct Condensed {
    pub z: f64,
    pub a: f64,
    pub ions: Ions,
    pub eta_rho: f64,
    /// Temperature at which the phonon damping is evaluated, K. A factor 3 in
    /// the rates moves the mean emissivity by at most 10 % (test below).
    pub t_damp: f64,
}

impl Condensed {
    pub fn iron(ions: Ions, eta_rho: f64) -> Condensed {
        Condensed { z: 26.0, a: 55.845, ions, eta_rho, t_damp: 6e5 }
    }
    pub fn label_text(&self) -> String {
        format!("condensed Z={} {:?} ions eta={}", self.z, self.ions, self.eta_rho)
    }
    pub fn surface(&self, b: f64) -> CondensedSurface {
        let rho = surface_density(b, self.z, self.a, self.eta_rho);
        let (par, perp) = damping_rates(b, self.z, self.a, rho, self.t_damp);
        CondensedSurface::new(b, self.z, self.a, rho, par, perp, self.ions)
    }
}

impl Condensed {
    /// Emissivity at one signed azimuth.
    pub fn raw(&self, nu: &[f64], b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]) {
        let s = self.surface(b);
        for (o, nu) in out.iter_mut().zip(nu) {
            *o = emissivity_stokes(&s.reflect(*nu, mu, theta_bn, phi_k)).i;
        }
    }
}

impl SpectralModel for Condensed {
    fn ratio(&self, nu: &[f64], _t: f64, b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]) {
        // J(phi) != J(-phi) in a magnetised medium. `disc_nodes` covers half the
        // disc; the mirrored half sees -phi, so the even part is what counts.
        let s = self.surface(b);
        for (o, nu) in out.iter_mut().zip(nu) {
            let d = s.dielectric(*nu);
            let j = |p: f64| emissivity_stokes(&reflect_tensor(&d, mu, field_in_wave_frame(theta_bn, p))).i;
            *o = 0.5 * (j(phi_k) + j(-phi_k));
        }
    }
    fn temperatures(&self) -> Vec<f64> {
        vec![1e6]
    }
    fn label(&self) -> String {
        self.label_text()
    }
}

/// Collisional damping rates (nu_par, nu_perp), s^-1, of degenerate electrons in
/// the lowest Landau level of a Coulomb crystal. Derived here by the golden rule.
///
/// One electron at the Fermi surface, k_F = 2 pi^2 a_m^2 n_e, scatters with
/// q_z = 0 or q_z = 2 k_F. The rate per d^2q is
///   dW = n_i/(hbar^2 v_F) |V_q|^2 S(q) e^{-q_perp^2 a_m^2/2} d^2q/(2 pi)^2,
/// V_q = 4 pi Z e^2/(q^2 + k_s^2), k_s^2 = 2 e^2/(pi a_m^2 hbar v_F)
/// (Thomas-Fermi), S(q) = 1 - exp(-q^2 <u^2>), <u^2> = u_{-2} k_B T/(M omega_p^2)
/// (independent thermal phonons, u_{-2} = 13 for a bcc crystal:
/// refs/potekhin_1999_magnetic_conductivity.tex, "$u_{-2}=13$").
///  * along B, backscattering reverses the momentum: nu_par = 2 W(2 k_F);
///  * across B, a guiding centre hops by a_m^2 q_perp. Einstein's relation
///    sigma_perp = e^2 (dn/dmu) D with D = <hop^2 W>/4 in two dimensions, set
///    equal to the Drude form n e^2 nu/(m omega_c^2), gives
///    nu_perp = hbar/(4 m k_F v_F) int q_perp^2 dW over q_z = 0 and 2 k_F.
/// Compared with van Adelsberg 2005 Fig. 1 in the test: 2 to 14 % lower.
pub fn damping_rates(b: f64, z: f64, a: f64, rho: f64, t: f64) -> (f64, f64) {
    let pi = std::f64::consts::PI;
    let am2 = HBAR * C_LIGHT / (e_esu() * b);
    let ni = rho / (a * M_U);
    let kf = 2.0 * pi * pi * am2 * z * ni;
    let x = HBAR * kf / (M_E * C_LIGHT);
    let vf = C_LIGHT * x / (1.0 + x * x).sqrt();
    let ks2 = 2.0 * E2 / (pi * am2 * HBAR * vf);
    let u2 = 13.0 * K_B * t / (4.0 * pi * z * z * E2 * ni);
    // y = q_perp^2 a_m^2 / 2 in (0, 30), y = 30 s^2; d^2q/(2 pi)^2 = dy/(2 pi a_m^2)
    let integral = |qz: f64, power: i32| -> f64 {
        crate::quad::gauss_on(96, 0.0, 1.0)
            .into_iter()
            .map(|(s, w)| {
                let y = 30.0 * s * s;
                let qp2 = 2.0 * y / am2;
                let q2 = qp2 + qz * qz;
                let v = 4.0 * pi * z * E2 / (q2 + ks2);
                w * 60.0 * s * v * v * -(-q2 * u2).exp_m1() * (-y).exp() * qp2.powi(power) / (2.0 * pi * am2)
            })
            .sum()
    };
    let w = ni / (HBAR * HBAR * vf);
    let par = 2.0 * w * integral(2.0 * kf, 0);
    // D = <(a_m^2 q_perp)^2 W>/4 per transverse direction (two-dimensional walk),
    // dn/dmu = n/(hbar v_F k_F), m omega_c^2 a_m^4 = hbar^2/m
    let perp = HBAR / (4.0 * M_E * vf * kf) * w * (integral(0.0, 1) + integral(2.0 * kf, 1));
    (par, perp)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// Hemispheric mean of the emissivity at one inclination.
    fn mean_j(b: f64, ions: Ions, nu: (f64, f64), e: f64) -> f64 {
        let s = CondensedSurface::new(b, 26.0, 55.845, surface_density(b, 26.0, 55.845, 1.0), nu.0, nu.1, ions);
        let (mut sum, mut n) = (0.0, 0.0);
        for i in 0..12 {
            for k in 0..12 {
                let mu = (i as f64 + 0.5) / 12.0;
                sum += mu * emissivity_stokes(&s.reflect(kev_to_hz(e), mu, PI / 4.0, k as f64 * PI / 6.0)).i;
                n += mu;
            }
        }
        sum / n
    }

    #[test]
    fn damping_rates_against_published_figure_and_their_influence() {
        // van Adelsberg 2005 Fig. 1, read off by eye to about 15 %:
        // hbar nu_l = 240, 310, 280 eV and hbar nu_tr = 450, 1500, 4000 eV
        for (b, l, tr) in [(1e12, 240.0, 450.0), (1e13, 310.0, 1500.0), (1e14, 280.0, 4000.0)] {
            let (p, q) = damping_rates(b, 26.0, 55.845, surface_density(b, 26.0, 55.845, 1.0), 1e6);
            println!("B = {b:.0e}: hbar nu_par {:.0} eV (Fig. 1: {l}), hbar nu_perp {:.0} eV (Fig. 1: {tr})", HBAR * p / EV, HBAR * q / EV);
            assert!((HBAR * p / EV / l - 1.0).abs() < 0.2 && (HBAR * q / EV / tr - 1.0).abs() < 0.2);
        }
        for b in [4e12, 1e13, 3e13] {
            let (p, q) = damping_rates(b, 26.0, 55.845, surface_density(b, 26.0, 55.845, 1.0), 7e5);
            for ions in [Ions::Free, Ions::Fixed] {
                let mut line = format!("B = {b:.0e} {ions:?}: E/keV J  dJ/J at rates/3, x3:");
                for e in [0.002, 0.005, 0.03, 0.1, 0.2, 0.3, 0.5, 1.0] {
                    let (j, lo, hi) = (mean_j(b, ions, (p, q), e), mean_j(b, ions, (p / 3.0, q / 3.0), e), mean_j(b, ions, (3.0 * p, 3.0 * q), e));
                    line += &format!(" | {e} {j:.3} {:+.3} {:+.3}", lo / j - 1.0, hi / j - 1.0);
                    assert!((lo / j - 1.0).abs() < 0.05 && (hi / j - 1.0).abs() < 0.11, "damping matters: {line}");
                }
                println!("{line}");
            }
        }
    }
}

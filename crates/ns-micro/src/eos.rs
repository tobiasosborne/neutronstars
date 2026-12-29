//! Equation of state of fully ionised ideal hydrogen; `saha` has the partially
//! ionised, non-ideal one.
//!
//! Truth: `eos.ideal-landau-gas`.

use crate::constants::*;
use crate::dual::D2;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Eos {
    /// Gas pressure, dyn/cm^2 (no radiation pressure).
    pub p: D2,
    /// Free electrons, 1/cm^3.
    pub n_e: D2,
    /// Ionised fraction of all protons.
    pub x_ion: D2,
    /// Internal energy, erg/g, zero for free electrons and protons at rest in
    /// their lowest Landau and spin states.
    pub u: D2,
    /// Entropy, erg/(g K).
    pub s: D2,
}

/// Half the proton g-factor `2 mu_p/mu_N / 2`: spin splitting over Landau spacing, halved.
pub(crate) const SPIN_P: f64 = 0.5 * 5.585_694_689_3 / 2.0;

/// Thermal function of one species in Landau levels: `(ln Z_t, eps, deps/dlnT)`
/// with `eps = E_t/kT` of transverse and spin motion above the ground state.
pub(crate) fn transverse(zeta: f64, g_half: f64) -> (f64, f64, f64) {
    // Z = 1/(1-e^{-z}) * (1 + e^{-2 g_half z}); electron: g_half = 1/2 gives coth(z/2)... with
    // spin splitting equal to the Landau spacing (g = 2).
    let (a, b) = ((-zeta).exp(), 2.0 * g_half * zeta);
    let eb = (-b).exp();
    let l = -(-a).ln_1p() + eb.ln_1p();
    let e1 = zeta * a / (1.0 - a);
    let e2 = b * eb / (1.0 + eb);
    // d/dlnT at fixed B: zeta -> -zeta
    let d1 = -(e1 - zeta * zeta * a / ((1.0 - a) * (1.0 - a)));
    let d2 = -(e2 - b * b * eb / ((1.0 + eb) * (1.0 + eb)));
    (l, e1 + e2, d1 + d2)
}

impl Eos {
    /// Fully ionised, ideal, non-degenerate, with Landau quantisation of both
    /// species (`eos.ideal-landau-gas`).
    pub fn ionised(rho: f64, t: f64, b: f64) -> Eos {
        let n = rho / MH;
        let kt = KB * t;
        let (ze, zp) = (HBAR * omega_ce(b) / kt, HBAR * omega_cp(b) / kt);
        let (le, ee, de) = transverse(ze, 0.5);
        let (lp, ep, dp) = transverse(zp, SPIN_P);
        // 1-D motion along B plus transverse: u per pair in kT.
        let uk = 1.0 + ee + ep;
        let duk = de + dp;
        let lam = |m: f64| H / (2.0 * std::f64::consts::PI * m * kt).sqrt();
        // states per volume: Z_t / (2 pi a_m^2 lambda), 1/(2 pi a_m^2) = eB/(hc)
        let nb = E * b / (H * C);
        let sk = 2.0 + uk + le + lp - (n * lam(ME) / nb).ln() - (n * lam(MP) / nb).ln();
        let kn = KB / MH;
        Eos {
            p: D2 { v: 2.0 * n * kt, r: 2.0 * n * kt, t: 2.0 * n * kt },
            n_e: D2 { v: n, r: n, t: 0.0 },
            x_ion: D2 { v: 1.0, r: 0.0, t: 0.0 },
            u: D2 { v: kt / MH * uk, r: 0.0, t: kt / MH * (uk + duk) },
            s: D2 { v: kn * sk, r: -2.0 * kn, t: kn * (uk + duk) },
        }
    }
}

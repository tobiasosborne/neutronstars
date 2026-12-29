//! One-loop QED vacuum polarisation in a static magnetic field of any strength.
//!
//! Truth: `opacity.vacuum-coeffs-heyl-hernquist`, `opacity.vacuum-coeffs-weak-field`,
//! `opacity.vacuum-proper-time` (derived here).
//!
//! The Euler-Heisenberg Lagrangian for a magnetic background (Heyl & Hernquist
//! 1997) is `L1(B) = -(alpha B_Q^2 / 2 pi) Int_0^inf e^{-t} t^{-3}
//! [x coth x - 1 - x^2/3] dt`, `x = b t`, `b = B/B_Q`. Linearising the response
//! of a weak wave turns its derivatives into the three coefficients. We
//! integrate those directly; the closed Gamma-function form is a test oracle.
//! Low-energy limit: `h nu << m_e c^2`.

use crate::constants::{ALPHA_F, b_qed};
use crate::special::gauss_legendre;

/// Dielectric tensor `1 + a_hat + q zz`, inverse permeability `1 + a_hat + m zz`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vacuum {
    pub a_hat: f64,
    pub q: f64,
    pub m: f64,
}

/// `(c, x c', x^2 c'')` for `c(x) = x coth x - 1 - x^2/3`, series near zero.
fn kernels(x: f64) -> (f64, f64, f64) {
    // c(x) = x coth x - 1 - x^2/3
    if x < 0.6 {
        // x coth x = sum_k 2^{2k} B_{2k} x^{2k}/(2k)!
        const T: [f64; 11] = [
            -0.022222222222222223,
            0.0021164021164021165,
            -0.00021164021164021165,
            2.1377799155576935e-05,
            -2.1644042808063972e-06,
            2.1925947851873778e-07,
            -2.2214608789979678e-08,
            2.2507846516808994e-09,
            -2.2805151204592183e-10,
            2.3106432599002624e-11,
            -2.3411706819824882e-12,
        ]; // coefficients of x^4, x^6, ...
        let y = x * x;
        let (mut c, mut d1, mut d2) = (0.0, 0.0, 0.0);
        for (k, t) in T.iter().enumerate().rev() {
            let n = (2 * k + 4) as f64;
            c = c * y + t;
            d1 = d1 * y + n * t; // x c'
            d2 = d2 * y + n * (n - 1.0) * t; // x^2 c''
        }
        let x4 = y * y;
        return (c * x4, d1 * x4, d2 * x4);
    }
    // e^{-2x} forms are safe for large x.
    let e = (-2.0 * x).exp();
    let coth = (1.0 + e) / (1.0 - e);
    let csch2 = 4.0 * e / ((1.0 - e) * (1.0 - e));
    let c = x * coth - 1.0 - x * x / 3.0;
    let c1 = coth - x * csch2 - 2.0 * x / 3.0;
    let c2 = -2.0 * csch2 + 2.0 * x * coth * csch2 - 2.0 / 3.0;
    (c, x * c1, x * x * c2)
}

/// Coefficients at field strength `b_gauss`.
///
/// For E parallel to B the bracket is `(b t coth b t)(e t cot e t) - 1 - (b^2 - e^2) t^2/3`,
/// `e = E/B_Q`. With `g(b) = Int e^{-t} t^{-3} c(b t) dt` the second derivatives at e = 0 are
/// `eps_perp - 1 = a_hat = (alpha/2 pi) g'/b`, `mu^-1_zz - 1 = a_hat + m = (alpha/2 pi) g''`,
/// `eps_zz - 1 = a_hat + q = (alpha/2 pi) (2/3) Int e^{-t} t^{-1} (b t coth b t - 1) dt`.
pub fn vacuum(b_gauss: f64) -> Vacuum {
    assert!(b_gauss >= 0.0 && b_gauss.is_finite(), "vacuum: B = {b_gauss}");
    let b = b_gauss / b_qed();
    if b == 0.0 {
        return Vacuum { a_hat: 0.0, q: 0.0, m: 0.0 };
    }
    let (gx, gw) = gauss_legendre(24);
    // Panels uniform in ln t resolve both t ~ 1 and x = b t ~ 1.
    let (lo, hi) = ((1e-7f64 * (1.0 / b).min(1.0)).ln(), 45f64.ln());
    let n = ((hi - lo) / 0.7).ceil() as usize;
    let h = (hi - lo) / n as f64;
    let (mut a, mut q, mut m) = (0.0, 0.0, 0.0);
    for i in 0..n {
        for (x, w) in gx.iter().zip(&gw) {
            let t = (lo + (i as f64 + 0.5 * (1.0 + x)) * h).exp();
            let (c, xc1, x2c2) = kernels(b * t);
            let wt = 0.5 * h * w * (-t).exp() / (t * t); // dt/t^3 = d ln t / t^2
            a += wt * xc1;
            m += wt * (x2c2 - xc1);
            let x2 = (b * t) * (b * t);
            q += wt * 2.0 / 3.0 * x2 * (c + x2 / 3.0);
        }
    }
    let f = ALPHA_F / (2.0 * std::f64::consts::PI * b * b);
    let a_hat = f * a;
    Vacuum { a_hat, q: f * q - a_hat, m: f * m }
}

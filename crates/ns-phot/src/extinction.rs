//! Interstellar extinction of Cardelli, Clayton & Mathis (1989).
//!
//! Truth: `obs.ccm89-extinction-law`. A fitted mean relation: measured input, not
//! physics recomputed here. Its scatter between sightlines is not in any error bound.

use crate::error::{domain, Result};

/// The mean extinction law at one `R_V`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Extinction {
    r_v: f64,
}

/// Ends of the analytic segments, in inverse micrometres.
pub const SEGMENTS: [f64; 6] = [0.3, 1.1, 3.3, 5.9, 8.0, 10.0];

fn poly(c: &[f64], y: f64) -> f64 {
    c.iter().rev().fold(0.0, |s, c| s * y + c)
}

/// CCM89 `a(x)` and `b(x)`, `x` in inverse micrometres, `0.3 <= x <= 10`.
pub fn ccm89_ab(x: f64) -> Result<(f64, f64)> {
    if !(SEGMENTS[0]..=SEGMENTS[5]).contains(&x) {
        return domain(format!("CCM89 is defined for 0.3 <= x <= 10 um^-1, got x = {x}"));
    }
    Ok(if x < 1.1 {
        // Eqs. 2a, 2b.
        let p = x.powf(1.61);
        (0.574 * p, -0.527 * p)
    } else if x <= 3.3 {
        // Eqs. 3a, 3b.
        let y = x - 1.82;
        (
            poly(&[1.0, 0.17699, -0.50447, -0.02427, 0.72085, 0.01979, -0.77530, 0.32999], y),
            poly(&[0.0, 1.41338, 2.28305, 1.07233, -5.38434, -0.62251, 5.30260, -2.09002], y),
        )
    } else if x <= 8.0 {
        // Eqs. 4a, 4b.
        let u = (x - 5.9).max(0.0);
        let (fa, fb) = (u * u * (-0.04473 - 0.009779 * u), u * u * (0.2130 + 0.1207 * u));
        (
            1.752 - 0.316 * x - 0.104 / ((x - 4.67).powi(2) + 0.341) + fa,
            -3.090 + 1.825 * x + 1.206 / ((x - 4.62).powi(2) + 0.263) + fb,
        )
    } else {
        // Eqs. 5a, 5b.
        let y = x - 8.0;
        (poly(&[-1.073, -0.628, 0.137, -0.070], y), poly(&[13.670, 4.257, -0.420, 0.374], y))
    })
}

impl Extinction {
    /// CCM89 with the given ratio of total to selective extinction. The sample behind
    /// the law covers `2.6 <= R_V <= 5.6`; values outside `[2, 6]` are refused.
    pub fn ccm89(r_v: f64) -> Result<Extinction> {
        if !(2.0..=6.0).contains(&r_v) {
            return domain(format!("CCM89 is not calibrated at R_V = {r_v}"));
        }
        Ok(Extinction { r_v })
    }

    pub fn r_v(&self) -> f64 {
        self.r_v
    }

    /// `A(lambda)/A(V)` for a vacuum wavelength in angstrom.
    pub fn a_lambda_over_a_v(&self, lambda_a: f64) -> Result<f64> {
        let (a, b) = ccm89_ab(1e4 / lambda_a)?;
        Ok(a + b / self.r_v)
    }

    /// Wavelengths (angstrom, ascending) where the law changes its formula.
    pub fn knots_angstrom() -> [f64; 6] {
        let mut k = SEGMENTS.map(|x| 1e4 / x);
        k.reverse();
        k
    }
}

/// `10^(-0.4 A)`.
pub fn transmission(a_mag: f64) -> f64 {
    (-0.4 * std::f64::consts::LN_10 * a_mag).exp()
}

//! The kernel the glare must reproduce: colour of the light that a pixel receives
//! from a blackbody pixel at a distance.

use rayon::prelude::*;

use crate::camera::Camera;
use crate::observer::{LAMBDA_NM, Observer, planck_over_t};
use crate::psf::{PixelPsf, SMOOTH_FROM};

/// Received XYZ per `I_nu/T` of blackbodies with `u = 1/T`, for one camera.
pub struct Kernel {
    /// Wavelength-by-wavelength patterns, 1 nm apart, and 5 nm apart for far pixels.
    fine: Vec<(PixelPsf, Vec<f64>)>,
    wide: Vec<(PixelPsf, Vec<f64>)>,
    n_u: usize,
}

impl Kernel {
    pub fn new(cam: &Camera, obs: &Observer, u: &[f64]) -> Self {
        let full: Vec<[f64; 3]> = u.iter().map(|&u| obs.xyz(|nu| planck_over_t(nu, u))).collect();
        // Quadrature points of the observer binned into cells of `step` nm: the pattern is
        // taken at the centre of the cell, the spectrum and the CMFs are not approximated.
        let bin = |step: usize| {
            let cells = (LAMBDA_NM.1 - LAMBDA_NM.0) / step;
            let mut w = vec![vec![0.0; 3 * u.len()]; cells];
            let mut mean = vec![(0.0, 0.0); cells];
            for (nu, k) in obs.points() {
                let nm = ns_core::cgs::C / nu * 1e7;
                let i = (((nm - LAMBDA_NM.0 as f64) / step as f64) as usize).min(cells - 1);
                let s: f64 = k.iter().sum();
                mean[i].0 += s * nm;
                mean[i].1 += s;
                for (j, u) in u.iter().enumerate() {
                    let b = planck_over_t(*nu, *u);
                    for c in 0..3 {
                        w[i][3 * j + c] += k[c] * b / full[j][c];
                    }
                }
            }
            w.into_iter().zip(mean).map(|(w, m)| (PixelPsf::new(cam, m.0 / m.1 * 1e-7), w)).collect::<Vec<_>>()
        };
        Kernel { fine: bin(1), wide: bin(5), n_u: u.len() }
    }

    /// Fraction of `X`, `Y`, `Z` of each blackbody that lands `(dx, dy)` pixels away: `out[3 j + c]`.
    pub fn at(&self, dx: i64, dy: i64) -> Vec<f64> {
        let near = (dx as f64).hypot(dy as f64) < SMOOTH_FROM;
        let mut out = vec![0.0; 3 * self.n_u];
        for (psf, w) in if near { &self.fine } else { &self.wide } {
            let k = psf.pixel(dx, dy);
            out.iter_mut().zip(w).for_each(|(o, w)| *o += w * k);
        }
        out
    }

    pub fn many(&self, d: &[(i64, i64)]) -> Vec<Vec<f64>> {
        d.par_iter().map(|&(x, y)| self.at(x, y)).collect()
    }
}

//! From a few spectral samples to CIE XYZ, with a certified error.

use std::path::Path;

use ns_core::cgs;

use rayon::prelude::*;

use crate::error::{Result, domain};
use crate::frame::{SpectralFrame, XyzFrame, check_plane};
use crate::minimax::{Rows, cholesky_solve, fit};
use crate::observer::{Observer, planck_over_t};

/// Wavelengths of the spectral planes, nm. A design choice: found by minimising the
/// certified error over node positions for blackbodies of 2000 K and hotter.
pub const NODES_NM: [f64; 4] = [435.3, 491.1, 551.0, 625.1];

/// Coolest blackbody of the certified class, K, as received (after redshift).
pub const T_MIN: f64 = 2000.0;

/// `XYZ_c = sum_p m[c][p] I_nu(nu_p)`.
///
/// The error is certified relative to each component for every sum of
/// blackbodies with positive weights and temperatures from [`T_MIN`] to infinity: a
/// pointwise relative bound survives positive sums.
#[derive(Clone, Debug)]
pub struct Projector {
    observer: Observer,
    nu: Vec<f64>,
    m: [Vec<f64>; 3],
    error: f64,
}

impl Projector {
    /// The standard four planes.
    pub fn standard(refs: &Path) -> Result<Self> {
        let nu: Vec<f64> = NODES_NM.iter().map(|l| cgs::C / (l * 1e-7)).collect();
        Self::on_nodes(Observer::load(refs)?, &nu)
    }

    /// Any other set of frequencies, Hz.
    pub fn on_nodes(observer: Observer, nu: &[f64]) -> Result<Self> {
        let p = nu.len();
        if !(2..=16).contains(&p) || !nu.iter().all(|n| n.is_finite() && *n > 0.0) {
            return domain(format!("want 2 to 16 positive frequencies, got {nu:?}"));
        }
        let grid = |n: usize| (0..n).map(move |i| i as f64 / (n - 1) as f64 / T_MIN);
        let table = |n: usize| -> Vec<(Vec<f64>, [f64; 3])> {
            grid(n)
                .map(|u| (nu.iter().map(|&f| planck_over_t(f, u)).collect(), observer.xyz(|f| planck_over_t(f, u))))
                .collect()
        };
        let coarse = table(48);
        let m: [Vec<f64>; 3] = std::array::from_fn(|c| {
            let a = coarse.iter().flat_map(|(i, t)| i.iter().map(move |i| i / t[c])).collect();
            fit(&Rows { n: p, a }, 200, 1e-15).x
        });
        // Certificate: a grid 20 times finer, plus the largest second difference as
        // the bound on what a smooth function does between grid points.
        let fine = table(961);
        let mut error = 0.0f64;
        for c in 0..3 {
            let e: Vec<f64> =
                fine.iter().map(|(i, t)| i.iter().zip(&m[c]).map(|(i, m)| i * m).sum::<f64>() / t[c] - 1.0).collect();
            let bend = e.windows(3).map(|w| (w[0] - 2.0 * w[1] + w[2]).abs()).fold(0.0, f64::max);
            error = error.max(e.iter().fold(0.0f64, |a, e| a.max(e.abs())) + bend);
        }
        Ok(Projector { observer, nu: nu.to_vec(), m, error })
    }

    pub fn nodes_hz(&self) -> &[f64] {
        &self.nu
    }

    pub fn observer(&self) -> &Observer {
        &self.observer
    }

    /// Row `c` of the matrix, cd m^-2 per CGS intensity.
    pub fn row(&self, c: usize) -> &[f64] {
        &self.m[c]
    }

    /// Largest relative error of any component over the certified class.
    pub fn certified_error(&self) -> f64 {
        self.error
    }

    /// Absolute XYZ, `Y` in cd m^-2, of one spectrum sampled at the nodes.
    pub fn xyz(&self, i_nu: &[f64]) -> [f64; 3] {
        assert_eq!(i_nu.len(), self.nu.len(), "one intensity per node");
        std::array::from_fn(|c| self.m[c].iter().zip(i_nu).map(|(m, i)| m * i).sum())
    }

    /// The picture an ideal instrument would record: every pixel by itself, no diffraction, no scattered
    /// light. For comparison with [`crate::Glare::apply`], and for shots that say so.
    pub fn image(&self, frame: &SpectralFrame) -> Result<XyzFrame> {
        if frame.nu() != self.nodes_hz() {
            return domain(format!("frame planes at {:?} Hz, projector nodes at {:?} Hz", frame.nu(), self.nu));
        }
        let w = frame.width();
        for (p, plane) in frame.planes().iter().enumerate() {
            check_plane(plane, w, &format!("I_nu, plane {p}"))?;
        }
        let mut out = XyzFrame::new(w, frame.height());
        for (plane, m) in out.planes.iter_mut().zip(&self.m) {
            plane.par_iter_mut().enumerate().with_min_len(4096).for_each(|(i, v)| {
                *v = frame.planes().iter().zip(m).map(|(p, m)| p[i] as f64 * m).sum::<f64>() as f32;
            });
        }
        out.check()?;
        Ok(out)
    }

    /// Node values that reproduce the XYZ of an arbitrary spectrum exactly.
    ///
    /// For spectra outside the certified class (line spectra of stars, say), sampling at the
    /// nodes is wrong. This starts from the samples and adds the smallest
    /// relative correction that makes `xyz` equal the full integral. Raises when that
    /// needs a negative intensity: the colour cannot be carried by these planes.
    pub fn represent(&self, i_nu: impl Fn(f64) -> f64) -> Result<Vec<f64>> {
        let want = self.observer.xyz(&i_nu);
        let i0: Vec<f64> = self.nu.iter().map(|&n| i_nu(n)).collect();
        // Weights: relative to the local mean level, so a node inside a line is not frozen.
        let level = want[1] / self.m[1].iter().sum::<f64>();
        if level == 0.0 {
            return Ok(vec![0.0; self.nu.len()]);
        }
        let have = self.xyz(&i0);
        // delta = L^2 M^T (M L^2 M^T)^-1 (want - have), rows scaled by `want`.
        let mut g = vec![0.0; 9];
        let mut b = [0.0; 3];
        for i in 0..3 {
            for j in 0..3 {
                g[i * 3 + j] =
                    self.m[i].iter().zip(&self.m[j]).map(|(a, b)| a * b).sum::<f64>() * level * level / (want[i] * want[j]);
            }
            b[i] = (want[i] - have[i]) / want[i];
        }
        cholesky_solve(&mut g, 3, &mut b);
        let out: Vec<f64> = (0..self.nu.len())
            .map(|p| i0[p] + level * level * (0..3).map(|i| self.m[i][p] * b[i] / want[i]).sum::<f64>())
            .collect();
        if out.iter().any(|v| *v < 0.0) {
            return domain(format!("spectrum needs negative node intensities {out:?}; XYZ = {want:?}"));
        }
        Ok(out)
    }
}

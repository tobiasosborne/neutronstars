//! Finds the weights of the pyramid for a camera and certifies them.

use rayon::prelude::*;

use crate::camera::Camera;
use crate::kernel::Kernel;
use crate::minimax::{Rows, fit};
use crate::observer::planck_over_t;
use crate::projector::{Projector, T_MIN};
use crate::pyramid::{Shape, factors, trace};

/// Weights: `[channel][gaussian * planes + plane]` and `[channel][orbit * planes + plane]`.
#[derive(Clone, Debug)]
pub struct Weights {
    pub planes: usize,
    pub gauss: [Vec<f64>; 3],
    pub near: [Vec<f64>; 3],
    /// Largest residual on the fitted sample, per channel.
    pub fit_residual: [f64; 3],
}

/// SplitMix64: the sample must be the same on every run.
pub struct Rng(pub u64);
impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Inverse temperatures used for the fit. Four planes cannot tell more apart.
pub fn fit_u() -> Vec<f64> {
    (0..5).map(|i| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / 4.0).cos()) / T_MIN).collect()
}

/// Fits the operator to the exact kernel up to `reach` pixels.
pub fn design(cam: &Camera, proj: &Projector, shape: &Shape, reach: f64, samples: usize, iterations: usize) -> Weights {
    let u = fit_u();
    let kernel = Kernel::new(cam, proj.observer(), &u);
    let planes = proj.nodes_hz().len();
    // Node intensities of each blackbody per unit X, Y, Z.
    let spectra: Vec<(Vec<f64>, [f64; 3])> = u
        .iter()
        .map(|&u| (proj.nodes_hz().iter().map(|&n| planck_over_t(n, u)).collect(), proj.observer().xyz(|n| planck_over_t(n, u))))
        .collect();
    let gauss = shape.gaussians();
    let orbits = shape.orbits();
    let span = 1i64 << (shape.levels - 1);
    let mut rng = Rng(1);
    let mut points: Vec<[i64; 4]> = Vec::new();
    // Every near pixel at a few phases, then distances uniform in the logarithm.
    for dx in 0..12i64 {
        for dy in 0..=dx {
            for _ in 0..6 {
                points.push([rng.next_u64() as i64 & (span - 1), rng.next_u64() as i64 & (span - 1), dx, dy]);
            }
        }
    }
    while points.len() < samples {
        let r = 8.0 * (reach / 8.0).powf(rng.unit());
        let phi = rng.unit() * std::f64::consts::FRAC_PI_4;
        points.push([
            rng.next_u64() as i64 & (span - 1),
            rng.next_u64() as i64 & (span - 1),
            (r * phi.cos()).round() as i64,
            (r * phi.sin()).round() as i64,
        ]);
    }
    let n = (gauss.len() + orbits.len()) * planes;
    let rows: Vec<(Vec<f64>, Vec<f64>)> = points
        .par_iter()
        .map(|&[x, y, dx, dy]| {
            let mut fx = vec![0.0; gauss.len()];
            let mut fy = fx.clone();
            factors(&gauss, &trace(x + dx, shape.levels), &trace(x, shape.levels), &mut fx);
            factors(&gauss, &trace(y + dy, shape.levels), &trace(y, shape.levels), &mut fy);
            let mut col: Vec<f64> = fx.iter().zip(&fy).map(|(a, b)| a * b).collect();
            col.extend(orbits.iter().map(|&(i, j)| f64::from((dx, dy) == (i as i64, j as i64))));
            (col, kernel.at(dx, dy))
        })
        .collect();
    let mut out = Weights { planes, gauss: Default::default(), near: Default::default(), fit_residual: [0.0; 3] };
    for c in 0..3 {
        let mut a = Vec::with_capacity(rows.len() * u.len() * n);
        for (col, truth) in &rows {
            for (j, (i, xyz)) in spectra.iter().enumerate() {
                let t = truth[3 * j + c] * xyz[c];
                for g in col {
                    a.extend(i.iter().map(|i| g * i / t));
                }
            }
        }
        let f = fit(&Rows { n, a }, iterations, 1e-13);
        out.gauss[c] = f.x[..gauss.len() * planes].to_vec();
        out.near[c] = f.x[gauss.len() * planes..].to_vec();
        out.fit_residual[c] = f.max_residual;
    }
    out
}

//! Sharp temperature maps, evaluated per pixel.
//!
//! Heat conducted along a dipole field leaves a cold line at the magnetic
//! equator that no grid over the disc resolves. The disc grid therefore holds
//! the emissivity only, I_nu/P with P = 1/(exp(h nu/k T) - 1)
//! (`rt.planck-function-bnu`), and P comes back here: T from a table in the
//! cosine c = n.axis, c from the geometry of each pixel, and the mean of P over
//! the pixel where the map bends within it.

use crate::math::*;
use crate::surface::HeatMap;
use ns_core::cgs;

/// Nodes of T per hemisphere, uniform in sqrt|c|.
const N_T: usize = 2048;
/// Nodes of the ray's turn from centre to limb, uniform in the grid coordinate.
const N_TURN: usize = 2048;

pub struct Heat<const NB: usize> {
    /// h nu_cam/k times nu_em/nu_static: x = this * (nu_static/nu_cam)/T.
    x: [f32; NB],
    /// T at c = +(i/N)^2 and c = -(i/N)^2.
    t: [Vec<f32>; 2],
    /// Axis along the line to the camera and the two azimuth directions.
    m: [f32; 3],
    /// (cos psi, sin psi/sin theta) of the surface point seen at theta.
    turn: Vec<[f32; 2]>,
}

/// 1/(e^x - 1). The series is the Bernoulli expansion, good to 1e-7 below 1.
#[inline(always)]
pub fn occupation<const NB: usize>(x: [f32; NB]) -> [f32; NB] {
    if x.iter().fold(0f32, |a, b| a.max(*b)) < 1.0 {
        x.map(|x| {
            let y = x * x;
            let p = y.mul_add(y.mul_add(y.mul_add(-1.0 / 1_209_600.0, 1.0 / 30_240.0), -1.0 / 720.0), 1.0 / 12.0);
            x.mul_add(p, 1.0 / x - 0.5)
        })
    } else {
        x.map(|x| 1.0 / x.exp_m1())
    }
}

impl<const NB: usize> Heat<NB> {
    /// `basis`: (line to the camera, azimuth 0, azimuth 90 degrees) on the axes
    /// of `axis`. `turn(t)`: (cos psi, sin psi/sin theta) at grid coordinate t.
    pub fn new(map: &HeatMap, axis: V3, basis: [V3; 3], nu: &[f64; NB], nu_em_over_static: f64, turn: impl Fn(f64) -> [f64; 2]) -> Self {
        assert!((norm(axis) - 1.0).abs() < 1e-9, "heat map axis {axis:?}");
        let side = |s: f64| -> Vec<f32> {
            let v: Vec<f32> = (0..=N_T).map(|i| (map.t)(s * (i as f64 / N_T as f64).powi(2)) as f32).collect();
            assert!(v.iter().all(|t| t.is_finite() && *t > 0.0), "surface temperature must be positive and finite");
            v
        };
        Heat {
            x: std::array::from_fn(|b| (cgs::H * nu[b] / cgs::K_B * nu_em_over_static) as f32),
            t: [side(1.0), side(-1.0)],
            m: basis.map(|b| dot(axis, b) as f32),
            turn: (0..=N_TURN).map(|i| turn(i as f64 / N_TURN as f64).map(|v| v as f32)).collect(),
        }
    }
    /// Cosine to the axis of the surface point seen at static-frame components
    /// (x, y) across the line to the centre, grid coordinate `t`.
    #[inline(always)]
    pub fn cosine(&self, t: f32, x: f32, y: f32) -> f32 {
        let u = t * N_TURN as f32;
        let i = (u as usize).min(N_TURN - 1);
        let f = u - i as f32;
        let (a, b) = (self.turn[i], self.turn[i + 1]);
        let (c, s) = (f.mul_add(b[0] - a[0], a[0]), f.mul_add(b[1] - a[1], a[1]));
        c.mul_add(self.m[0], s * x.mul_add(self.m[1], y * self.m[2]))
    }
    /// P at cosine `c`; `e` = nu_static/nu_cam.
    #[inline(always)]
    pub fn at(&self, c: f32, e: f32) -> [f32; NB] {
        let u = c.abs().min(1.0).sqrt() * N_T as f32;
        let i = (u as usize).min(N_T - 1);
        let (f, side) = (u - i as f32, (c < 0.0) as usize);
        let v = &self.t[side];
        let k = e / f.mul_add(v[i + 1] - v[i], v[i]);
        occupation(self.x.map(|x| x * k))
    }
    /// Mean of P for c between `lo` and `hi`: Gauss nodes in sqrt|c|, in which T
    /// is smooth, on each side of the kink.
    #[inline(always)]
    fn between(&self, lo: f32, hi: f32, e: f32) -> [f32; NB] {
        // Gauss-Legendre, 5 points on [0, 1].
        const X: [f32; 5] = [0.046_910_077, 0.230_765_34, 0.5, 0.769_234_66, 0.953_089_9];
        const W: [f32; 5] = [0.118_463_44, 0.239_314_34, 0.284_444_45, 0.239_314_34, 0.118_463_44];
        let mut o = [0f32; NB];
        let mut part = |s: f32, u0: f32, u1: f32| {
            for (x, w) in X.iter().zip(W) {
                let u = x.mul_add(u1 - u0, u0);
                // dc = 2 u du
                let w = 2.0 * u * (u1 - u0) * w / (hi - lo);
                let p = self.at(s * u * u, e);
                (0..NB).for_each(|b| o[b] = p[b].mul_add(w, o[b]));
            }
        };
        if lo >= 0.0 {
            part(1.0, lo.sqrt(), hi.sqrt());
        } else if hi <= 0.0 {
            part(-1.0, (-hi).sqrt(), (-lo).sqrt());
        } else {
            part(-1.0, 0.0, (-lo).sqrt());
            part(1.0, 0.0, hi.sqrt());
        }
        o
    }
    /// Whether T bends noticeably within `width` of cosine around `c`: like
    /// |c|^(1/4) at worst.
    #[inline(always)]
    pub fn bends(c: f32, width: f32) -> bool {
        c.abs() < 4.0 * width
    }
    /// Mean of P over a cell across which c changes by `a` along one side and
    /// by `b` along the other.
    #[inline(never)]
    pub fn mean(&self, c: f32, a: f32, b: f32, e: f32) -> [f32; NB] {
        let (a, b) = (a.abs().max(b.abs()), a.abs().min(b.abs()));
        // A cell across which c hardly moves needs no mean.
        if a < 1e-5 {
            return self.at(c, e);
        }
        if !Self::bends(c, a + b) {
            // Two nodes with the variance of c over the cell.
            let r = ((a * a + b * b) / 12.0).sqrt();
            let (p, q) = (self.at(c - r, e), self.at(c + r, e));
            return std::array::from_fn(|k| 0.5 * (p[k] + q[k]));
        }
        let mut o = [0f32; NB];
        for (y, w) in [(-0.387_298_33, 5.0 / 18.0), (0.0, 8.0 / 18.0), (0.387_298_33, 5.0 / 18.0)] {
            let c = b.mul_add(y, c);
            let p = self.between(c - 0.5 * a, c + 0.5 * a, e);
            (0..NB).for_each(|k| o[k] = p[k].mul_add(w, o[k]));
        }
        o
    }
}

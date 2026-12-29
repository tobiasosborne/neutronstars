//! Core PSF: the cubic B-spline on the pixel grid, 4 x 4 pixels.
//!
//! The value of a pixel is the image weighted by M4(x) M4(y) about the pixel's
//! centre, M4 = box * box * box * box with a box one pixel wide. That is a
//! pixel's own square response after a blur of variance 1/4 px^2; the total
//! variance is 1/3 px^2 per axis. Three properties make it the band limit of
//! choice: the weights of any point source add up to one, their centroid is
//! the source's position exactly (no drift between pixels), and nothing is
//! negative or cut off. The optics (diffraction, glare) are applied by
//! `ns-display` to the HDR frame.

use crate::simd::F8;

/// Number of pixels per axis.
pub const TAPS: usize = 4;
/// Standard deviation per axis in pixels, 1/sqrt(3).
pub const SIGMA_PX: f64 = 0.577_350_269_189_625_8;
/// M4 at -1, 0, 1: the same PSF for a smooth image sampled at pixel centres
/// (exact for cubic polynomials).
pub const SAMPLED: [f32; 3] = [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0];
/// The same PSF for an image given by its means over half-pixel cells: weights
/// of the six cells about a pixel's centre. By the two-scale relation M4(x) is
/// [1, 4, 6, 4, 1]/8 of itself at half size, and that is a half-pixel box
/// convolved with M3, whose values at +-1/2 are 1/2. Unit sum over cells and
/// over pixels, and the exact variance: 5/16 + 1/48 = 1/3.
pub const HALF_CELLS: [f64; 6] = [1.0 / 32.0, 5.0 / 32.0, 10.0 / 32.0, 10.0 / 32.0, 5.0 / 32.0, 1.0 / 32.0];

/// First of the four pixels, and their weights, for a source at coordinate `x`
/// (pixel centres at integers + 0.5).
#[inline(always)]
pub fn weights(x: f32) -> (i32, [f32; 4]) {
    let u = x - 1.5;
    let fl = u.floor();
    let t = u - fl;
    let s = 1.0 - t;
    let (a, d) = (s * s * s * (1.0 / 6.0), t * t * t * (1.0 / 6.0));
    let b = 0.5f32.mul_add(t * t * t, 2.0 / 3.0 - t * t);
    // The rounded weights still add up to one.
    (fl as i32, [a, b, 1.0 - (a + b + d), d])
}
/// The same in f64.
pub fn weights_f64(x: f64) -> (i32, [f64; 4]) {
    let u = x - 1.5;
    let fl = u.floor();
    let t = u - fl;
    let s = 1.0 - t;
    let (a, d) = (s.powi(3) / 6.0, t.powi(3) / 6.0);
    let b = 0.5 * t.powi(3) + 2.0 / 3.0 - t * t;
    (fl as i32, [a, b, 1.0 - (a + b + d), d])
}

/// Footprints of up to 64 sources: first pixel and four weights per axis.
pub struct Footprints<const N: usize> {
    pub ix: [i32; N],
    pub iy: [i32; N],
    pub wx: [[f32; N]; TAPS],
    pub wy: [[f32; N]; TAPS],
}

impl<const N: usize> Default for Footprints<N> {
    fn default() -> Self {
        Footprints { ix: [0; N], iy: [0; N], wx: [[0.0; N]; TAPS], wy: [[0.0; N]; TAPS] }
    }
}

impl<const N: usize> Footprints<N> {
    /// `weights` of the first `n` entries of x - x0 and y - y0, eight at a time.
    #[inline(always)]
    pub fn fill(&mut self, x: &[f32; N], y: &[f32; N], (x0, y0): (f32, f32), n: usize) {
        assert!(n <= N && N % 8 == 0);
        let c = F8::splat;
        for (v, v0, ix, w) in [(x, x0, &mut self.ix, &mut self.wx), (y, y0, &mut self.iy, &mut self.wy)] {
            for k in 0..n.div_ceil(8) {
                let r = 8 * k..8 * k + 8;
                let u = F8::load(v[r.clone()].try_into().unwrap()).sub(c(v0)).sub(c(1.5));
                let fl = u.floor();
                fl.store_int((&mut ix[r.clone()]).try_into().unwrap());
                let t = u.sub(fl);
                let s = c(1.0).sub(t);
                // t^3/6 and 2/3 - t^2 (1 - t/2): sums of rounded terms that
                // stay positive.
                let cube = |t: F8| t.mul(t).mul(t).mul(c(1.0 / 6.0));
                let mid = |t: F8| t.mul(t).mul_add(t.mul_add(c(0.5), c(-1.0)), c(2.0 / 3.0));
                for (w, p) in w.iter_mut().zip([cube(s), mid(t), mid(s), cube(t)]) {
                    p.store((&mut w[r.clone()]).try_into().unwrap());
                }
            }
        }
    }
}

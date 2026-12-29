//! The point-spread function of the camera, integrated over square pixels.
//!
//! Light passes a circular aperture whose surfaces add a random path error of rms `delta`
//! with correlation `exp(-s/l)` across the aperture. For a Gaussian error the mean
//! optical transfer function is that of the aperture times
//! `exp(-sigma^2 (1 - exp(-s/l)))`, `sigma = 2 pi delta/lambda` (`rt.psf-random-screen`).
//! Expanding the exponential gives the diffraction pattern times `exp(-sigma^2)`
//! plus halos `n = 1, 2, ..`, each a Lorentzian to the 3/2 of width
//! `n lambda/(2 pi l)`: a core, and wings that never end.
//!
//! Lengths are in pixels here. Pixels integrate the pattern; the source sits at
//! the centre of its pixel.

use std::f64::consts::PI;

use ns_phot::quad::gauss_legendre;

use crate::bessel::j01;
use crate::camera::Camera;

/// Beyond this distance, in pixels, the fringes of the diffraction pattern are replaced
/// by their mean. The tests measure what that costs.
pub const SMOOTH_FROM: f64 = 14.0;

/// Pixel integrals of the pattern at one wavelength.
#[derive(Clone, Debug)]
pub struct PixelPsf {
    /// Argument of the Bessel functions per pixel, `pi D p/(f lambda)`.
    kappa: f64,
    /// Share of the light that is not scattered.
    direct: f64,
    /// (share, width in pixels) of each halo.
    halo: Vec<(f64, f64)>,
    /// `lambda f/(2 pi D p)`-scaled coefficient of the first aperture correction to a halo.
    edge: f64,
    gl_edge: (Vec<f64>, Vec<f64>),
    gl_cell: (Vec<f64>, Vec<f64>),
}

impl PixelPsf {
    pub fn new(cam: &Camera, lambda_cm: f64) -> Self {
        cam.check().unwrap_or_else(|e| panic!("{e}"));
        assert!(lambda_cm > 0.0 && lambda_cm.is_finite(), "wavelength {lambda_cm} cm");
        let px = cam.pixel_rad();
        let kappa = PI * cam.aperture_cm * px / lambda_cm;
        let s2 = (2.0 * PI * cam.roughness_cm / lambda_cm).powi(2);
        let direct = (-s2).exp();
        let theta1 = lambda_cm / (2.0 * PI * cam.correlation_cm) / px;
        let mut halo = Vec::new();
        let mut c = direct;
        for n in 1..200 {
            c *= s2 / n as f64;
            if c < 1e-17 {
                break;
            }
            halo.push((c, n as f64 * theta1));
        }
        // OTF of the aperture: 1 - (4/pi) s/D + O((s/D)^3). In units of the halo
        // width a (pixels), s = lambda/(2 pi p) d/da acting on exp(-a s'), so the
        // correction to a halo is +(4/pi) (lambda/(2 pi p D)) d(halo)/da.
        let edge = 4.0 / PI * lambda_cm / (2.0 * PI * px * cam.aperture_cm);
        // Points per pixel edge: the fringes have phase 2 kappa per pixel.
        let n = 24 + (1.2 * kappa).ceil() as usize;
        PixelPsf { kappa, direct, halo, edge, gl_edge: gauss_legendre(n), gl_cell: gauss_legendre(5) }
    }

    /// Fraction of the light of a source in the centre of pixel (0, 0) that lands in pixel (dx, dy).
    pub fn pixel(&self, dx: i64, dy: i64) -> f64 {
        let r = (dx as f64).hypot(dy as f64);
        let airy = if r < SMOOTH_FROM { self.airy_exact(dx, dy) } else { self.airy_smooth(dx, dy) };
        airy + self.halos(dx, dy)
    }

    /// Direct light by Green's theorem: the light inside radius r is `1 - J_0^2 - J_1^2`, so the
    /// integral over a pixel is the contour integral of that times `d(phi)/(2 pi)`.
    pub fn airy_exact(&self, dx: i64, dy: i64) -> f64 {
        let (x0, y0) = (dx as f64 - 0.5, dy as f64 - 0.5);
        let mut s = 0.0;
        for (t, w) in self.gl_edge.0.iter().zip(&self.gl_edge.1) {
            let (t, w) = (0.5 * (1.0 + t), 0.5 * w);
            // d(phi) = (x dy - y dx)/r^2, counter-clockwise.
            for (x, y, moment) in [
                (x0 + t, y0, -y0),
                (x0 + t, y0 + 1.0, y0 + 1.0),
                (x0 + 1.0, y0 + t, x0 + 1.0),
                (x0, y0 + t, -x0),
            ] {
                let r2 = x * x + y * y;
                let (j0, j1) = j01(self.kappa * r2.sqrt());
                s -= w * (j0 * j0 + j1 * j1) * moment / r2;
            }
        }
        let inside = if dx == 0 && dy == 0 { 1.0 } else { 0.0 };
        self.direct * (inside + s / (2.0 * PI))
    }

    /// Direct light with `J_1^2` replaced by `(J_1^2 + Y_1^2)/2 = (1 + 3/(8x^2) + ..)/(pi x)`.
    pub fn airy_smooth(&self, dx: i64, dy: i64) -> f64 {
        self.direct * self.cell(dx, dy, |r2| {
            let x2 = self.kappa * self.kappa * r2;
            (1.0 + 0.375 / x2) / (PI * PI * self.kappa * r2 * r2.sqrt())
        })
    }

    fn halos(&self, dx: i64, dy: i64) -> f64 {
        let near = dx.abs().max(dy.abs()) < 8;
        self.halo
            .iter()
            .map(|&(c, a)| {
                c * if near {
                    let mut s = 0.0;
                    for (sx, x) in [(1.0, dx as f64 + 0.5), (-1.0, dx as f64 - 0.5)] {
                        for (sy, y) in [(1.0, dy as f64 + 0.5), (-1.0, dy as f64 - 0.5)] {
                            let (x2, y2, a2) = (x * x, y * y, a * a);
                            let r = (x2 + y2 + a2).sqrt();
                            let v = (x * y / (a * r)).atan();
                            let dv = -x * y * (r * r + a2) / (r * (a2 + x2) * (a2 + y2));
                            s += sx * sy * (v + self.edge * dv);
                        }
                    }
                    s / (2.0 * PI)
                } else {
                    self.cell(dx, dy, |r2| {
                        let q = a * a + r2;
                        let h = a / (2.0 * PI * q * q.sqrt());
                        // d/da [a (a^2 + r^2)^(-3/2)] = (r^2 - 2 a^2) (a^2 + r^2)^(-5/2)
                        h + self.edge * (r2 - 2.0 * a * a) / (2.0 * PI * q * q * q.sqrt())
                    })
                }
            })
            .sum()
    }

    fn cell(&self, dx: i64, dy: i64, f: impl Fn(f64) -> f64) -> f64 {
        let (x, w) = &self.gl_cell;
        let mut s = 0.0;
        for (u, wu) in x.iter().zip(w) {
            for (v, wv) in x.iter().zip(w) {
                let (a, b) = (dx as f64 + 0.5 * u, dy as f64 + 0.5 * v);
                s += 0.25 * wu * wv * f(a * a + b * b);
            }
        }
        s
    }

    /// Share of the light within `r` pixels of the source, without the halo correction
    /// beyond first order: for energy checks.
    pub fn encircled(&self, r: f64) -> f64 {
        let (j0, j1) = j01(self.kappa * r);
        let halo: f64 = self
            .halo
            .iter()
            .map(|&(c, a)| {
                let q = (a * a + r * r).sqrt();
                c * (1.0 - a / q - self.edge * r * r / (q * q * q))
            })
            .sum();
        self.direct * (1.0 - j0 * j0 - j1 * j1) + halo
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The scattered light within `r` is the integral of the halo's surface brightness, edge term included.
    #[test]
    fn encircled_halo_is_the_integral_of_the_halo() {
        let mut p = PixelPsf::new(&Camera::standard(720), 550e-7);
        p.direct = 0.0;
        for r in [0.5, 3.0, 20.0, 400.0] {
            let n = 200_000;
            let sum: f64 = (0..n)
                .map(|k| {
                    // s = r t^2: fine steps where the halo is bright.
                    let t = (k as f64 + 0.5) / n as f64;
                    let s = r * t * t;
                    let light: f64 = p
                        .halo
                        .iter()
                        .map(|&(c, a)| {
                            let q = a.hypot(s);
                            c * (a / q.powi(3) + p.edge * (s * s - 2.0 * a * a) / q.powi(5))
                        })
                        .sum();
                    light * s * 2.0 * r * t / n as f64
                })
                .sum();
            let (got, edge) = (p.encircled(r), p.edge);
            println!("r = {r} px: integral {sum:.12e}, closed form {got:.12e}, error {:+.1e} (limit 1e-8, edge {edge:.1e} px)", got / sum - 1.0);
            assert!((got / sum - 1.0).abs() < 1e-8);
        }
    }
}

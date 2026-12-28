//! Camera model: `gr.camera-projection-convention`, pinhole and equidistant.

use crate::math::*;
use crate::optics::CameraEvent;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Projection {
    Pinhole,
    Equidistant,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case", tag = "mode")]
pub enum Pointing {
    /// Optical axis on the aberrated direction of the star's centre, image up
    /// along the orbit normal.
    Track,
    /// Axis and up fixed on a parallel-transported triad, given by their
    /// components on the camera's legs at periastron.
    Inertial { axis: V3, up: V3 },
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Camera {
    pub width: usize,
    pub height: usize,
    /// Focal length in pixels.
    pub f_px: f64,
    pub projection: Projection,
    pub pointing: Pointing,
    /// Core PSF: standard deviation of the Gaussian, pixels.
    pub psf_sigma_px: f64,
}

impl Camera {
    /// A camera with the given full horizontal field of view.
    #[track_caller]
    pub fn with_hfov(width: usize, height: usize, hfov_rad: f64, projection: Projection, pointing: Pointing) -> Self {
        let half = 0.5 * hfov_rad;
        let f_px = match projection {
            Projection::Pinhole => {
                assert!(half > 0.0 && half < std::f64::consts::FRAC_PI_2, "pinhole hfov must be in (0, pi), got {hfov_rad}");
                0.5 * width as f64 / half.tan()
            }
            Projection::Equidistant => {
                assert!(half > 0.0 && half <= std::f64::consts::PI, "equidistant hfov must be in (0, 2 pi], got {hfov_rad}");
                0.5 * width as f64 / half
            }
        };
        Camera { width, height, f_px, projection, pointing, psf_sigma_px: 0.5 }
    }

    /// Unit direction in camera axes (right, up, forward) at image position
    /// (x, y), pixel centres at integers + 0.5, y downwards from the top edge.
    #[inline(always)]
    pub fn ray(&self, x: f64, y: f64) -> V3 {
        let dx = x - 0.5 * self.width as f64;
        let dy = 0.5 * self.height as f64 - y;
        match self.projection {
            Projection::Pinhole => {
                let n = 1.0 / (dx * dx + dy * dy + self.f_px * self.f_px).sqrt();
                [dx * n, dy * n, self.f_px * n]
            }
            Projection::Equidistant => {
                let r = (dx * dx + dy * dy).sqrt();
                let th = r / self.f_px;
                let (s, c) = th.sin_cos();
                let k = if r > 0.0 { s / r } else { 1.0 / self.f_px };
                [dx * k, dy * k, c]
            }
        }
    }

    /// Image position of a direction, or None if the projection has none.
    pub fn project(&self, n: V3) -> Option<(f64, f64)> {
        let (cx, cy) = (0.5 * self.width as f64, 0.5 * self.height as f64);
        match self.projection {
            Projection::Pinhole => (n[2] > 0.0).then(|| (cx + self.f_px * n[0] / n[2], cy - self.f_px * n[1] / n[2])),
            Projection::Equidistant => {
                let s = n[0].hypot(n[1]);
                let th = s.atan2(n[2]);
                let k = if s > 0.0 { self.f_px * th / s } else { self.f_px };
                Some((cx + n[0] * k, cy - n[1] * k))
            }
        }
    }

    /// Solid angle of the pixel centred at (x, y), sr: cos^3(theta)/f^2 or
    /// sin(theta)/(theta f^2).
    #[inline(always)]
    pub fn omega_pix(&self, x: f64, y: f64) -> f64 {
        let dx = x - 0.5 * self.width as f64;
        let dy = 0.5 * self.height as f64 - y;
        let u2 = (dx * dx + dy * dy) / (self.f_px * self.f_px);
        let j = match self.projection {
            Projection::Pinhole => {
                let c2 = 1.0 / (1.0 + u2);
                c2 * c2.sqrt()
            }
            Projection::Equidistant => {
                let th = u2.sqrt();
                if th < 1e-4 { 1.0 - u2 / 6.0 } else { th.sin() / th }
            }
        };
        j / (self.f_px * self.f_px)
    }

    /// 1/Omega_pix along a row, starting at pixel column `x0`.
    #[inline(always)]
    pub fn inv_omega_row(&self, x0: usize, y: usize, out: &mut [f32]) {
        let (cx, f2) = (0.5 * self.width as f64 - x0 as f64 - 0.5, self.f_px * self.f_px);
        let dy = 0.5 * self.height as f64 - y as f64 - 0.5;
        match self.projection {
            // f^2 (1 + u^2)^{3/2}
            Projection::Pinhole => {
                let (a, i) = (f2 + dy * dy, 1.0 / self.f_px);
                for (x, o) in out.iter_mut().enumerate() {
                    let dx = x as f64 - cx;
                    let r2 = a + dx * dx;
                    *o = (r2 * r2.sqrt() * i) as f32;
                }
            }
            Projection::Equidistant => {
                for (x, o) in out.iter_mut().enumerate() {
                    *o = (1.0 / self.omega_pix((x0 + x) as f64 + 0.5, y as f64 + 0.5)) as f32;
                }
            }
        }
    }

    /// Largest field angle of any point of the image, rad.
    pub fn half_diagonal(&self) -> f64 {
        let r = 0.5 * (self.width as f64).hypot(self.height as f64) / self.f_px;
        match self.projection {
            Projection::Pinhole => r.atan(),
            Projection::Equidistant => r,
        }
    }

    #[track_caller]
    pub fn validate(&self) {
        assert!(self.width > 0 && self.height > 0, "empty image {}x{}", self.width, self.height);
        assert!(self.f_px > 0.0 && self.f_px.is_finite(), "f_px must be > 0, got {}", self.f_px);
        assert!((0.3..=0.8).contains(&self.psf_sigma_px), "psf_sigma_px must be in [0.3, 0.8] (support is 6 pixels), got {}", self.psf_sigma_px);
        if self.projection == Projection::Equidistant {
            let h = self.half_diagonal();
            assert!(h <= std::f64::consts::PI, "equidistant image corner at field angle {h} rad exceeds pi");
        }
    }
}

/// Everything about one camera event that the kernels need, in camera axes
/// (right, up, forward).
#[derive(Clone, Copy, Debug)]
pub struct View {
    pub boost: Boost,
    /// Image right, image up, optical axis on the boosted static legs.
    pub triad: [V3; 3],
    /// Direction to the star's centre, static frame.
    pub s_hat: V3,
    pub lapse: f64,
}

impl View {
    pub fn new(cam: &Camera, ev: &CameraEvent) -> View {
        cam.validate();
        assert_unit("r_hat", ev.r_hat);
        assert_unit("orbit_normal", ev.orbit_normal);
        assert!(ev.lapse > 0.0 && ev.lapse <= 1.0, "lapse must be in (0, 1], got {}", ev.lapse);
        let boost = Boost::new(ev.beta);
        let s_hat = scale(ev.r_hat, -1.0);
        let (axis, up) = match cam.pointing {
            // pipeline.camera-tetrad-projection: a_cam is the aberrated image
            // of -e_r, u_y the orbit normal, which the boost leaves unchanged.
            Pointing::Track => {
                let (e, v) = boost.forward(1.0, s_hat);
                (scale(v, 1.0 / e), ev.orbit_normal)
            }
            Pointing::Inertial { axis, up } => {
                assert_unit("inertial axis", axis);
                let g = |a: V3| add(comb(ev.gyro[0], a[0], ev.gyro[1], a[1]), scale(ev.gyro[2], a[2]));
                (unit(g(axis)), g(up))
            }
        };
        let up = unit(comb(up, 1.0, axis, -dot(up, axis)));
        // u_x x u_y = -a  =>  u_x = a x u_y
        View { boost, triad: [cross(axis, up), up, axis], s_hat, lapse: ev.lapse }
    }

    /// Static-frame direction to camera axes; also nu_cam/nu_static.
    #[inline(always)]
    pub fn to_camera(&self, n: V3) -> (f64, V3) {
        let (d, v) = self.boost.forward(1.0, n);
        let i = 1.0 / d;
        (d, [dot(v, self.triad[0]) * i, dot(v, self.triad[1]) * i, dot(v, self.triad[2]) * i])
    }

    /// Camera axes to static-frame direction; also nu_cam/nu_static.
    #[inline(always)]
    pub fn to_static(&self, n: V3) -> (f64, V3) {
        let v = add(comb(self.triad[0], n[0], self.triad[1], n[1]), scale(self.triad[2], n[2]));
        let (e, w) = self.boost.inverse(1.0, v);
        let i = 1.0 / e;
        (i, scale(w, i))
    }
}

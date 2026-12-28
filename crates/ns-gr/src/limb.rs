//! The limb and the sub-pixel geometry of the star's edge.
//!
//! In the static frame the limb is the circle `xi = xi_max` about the inward
//! radial (gr.observer-sky-angle with b = b_max). A boost maps circles on the
//! sky to circles, so it is an exact circle on the camera sky too.
use crate::camera::Projection;
use crate::frame::Frame;
use crate::vec3::*;

#[derive(Clone, Copy, Debug)]
pub struct Limb {
    /// Centre in camera axes (right, up, forward).
    pub center: V3,
    /// Angular radius on the camera sky, rad.
    pub radius: f64,
}

impl Frame {
    pub fn limb(&self) -> Limb {
        // two opposite limb directions in the plane that contains the boost
        let ev = &self.cam.ev;
        let r = ev.position;
        let along = dot(ev.velocity, r);
        let t = add(ev.velocity, scale(r, -along));
        let t = if norm(t) > 1e-300 { scale(t, 1.0 / norm(t)) } else { cross(ev.normal, r) };
        let kappa = self.par.x_c / self.par.x_r;
        let (s, c) = (kappa, self.par.delta2.sqrt());
        let k = [s, -s].map(|s| self.cam.sight_of_static(combine(-c, r, s, t, 0.0, r)).0);
        // the image circle is symmetric about this plane, so these are the two
        // ends of a diameter; half the chord is sin(radius)
        let half = 0.5 * norm(add(k[0], scale(k[1], -1.0)));
        let mid = scale(add(k[0], k[1]), 0.5);
        // circle through k0 and k1 whose diameter they span: centre along mid,
        // unless the star covers more than half of the sky
        let n0 = self.cam.sight_of_static(scale(r, -1.0)).0;
        let up = dot(mid, n0);
        let center = if norm(mid) > 1e-8 { scale(mid, up.signum() / norm(mid)) } else { n0 };
        let radius = half.atan2(up.signum() * norm(mid));
        Limb { center, radius }
    }

    /// Fraction of the unit pixel `(i, j)` inside the star, for the limb taken
    /// as its osculating circle on the image plane.
    pub fn coverage(&self, i: u32, j: u32) -> f64 {
        let (x, y) = (i as f64 + 0.5, j as f64 + 0.5);
        let l = self.limb();
        // signed angular distance to the limb, positive inside, and its image gradient
        let f = |x: f64, y: f64| {
            let n = self.cam.sight(x, y);
            let d = norm(cross(n, l.center)).atan2(dot(n, l.center));
            l.radius - d
        };
        let (d, h) = (f(x, y), 0.25);
        let gx = (f(x + h, y) - f(x - h, y)) / (2.0 * h);
        let gy = (f(x, y + h) - f(x, y - h)) / (2.0 * h);
        let g = gx.hypot(gy);
        // far from the limb: more than a pixel diagonal away
        if g == 0.0 || (d / g).abs() > 1.0 {
            return if d > 0.0 { 1.0 } else { 0.0 };
        }
        // integrate the exact indicator over one axis, Gauss-Legendre on the other
        let (steep_x, sgn) = (gx.abs() >= gy.abs(), if gx.abs() >= gy.abs() { gx } else { gy });
        let root = |t: f64| {
            // position of the limb along the steep axis at offset t, Newton
            let mut s = -d / sgn;
            for _ in 0..20 {
                let e = |s: f64| if steep_x { f(x + s, y + t) } else { f(x + t, y + s) };
                let v = e(s);
                let ds = v / ((e(s + 1e-3) - e(s - 1e-3)) / 2e-3);
                s -= ds;
                if ds.abs() < 1e-12 {
                    break;
                }
            }
            s
        };
        // piecewise integrand: split where the limb crosses the pixel's edges
        const N: usize = 64;
        let mut a = 0.0;
        for k in 0..N {
            let t = (k as f64 + 0.5) / N as f64 - 0.5;
            let s = root(t).clamp(-0.5, 0.5);
            a += if sgn > 0.0 { 0.5 - s } else { s + 0.5 };
        }
        a / N as f64
    }

    /// `true` for a pinhole camera, whose limb is a conic on the image.
    pub fn is_pinhole(&self) -> bool {
        matches!(self.cam.projection(), Projection::Pinhole { .. })
    }
}

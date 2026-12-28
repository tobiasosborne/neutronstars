//! The limb and the sub-pixel geometry of the star's edge.
//!
//! In the static frame the limb is the circle `xi = xi_max` about the inward
//! radial (gr.observer-sky-angle with b = b_max). A boost maps circles on the
//! sky to circles, so it is an exact circle on the camera sky too.
use crate::frame::Frame;
use crate::vec3::*;

#[derive(Clone, Copy, Debug)]
pub struct Limb {
    /// Centre in camera axes (right, up, forward).
    pub center: V3,
    /// Angular radius on the camera sky, rad; above pi/2 when the star covers
    /// more than half of the sky.
    pub radius: f64,
}

impl Limb {
    /// Angular distance inside the limb, rad; negative on the sky side.
    pub fn depth(&self, n: V3) -> f64 {
        self.radius - norm(cross(n, self.center)).atan2(dot(n, self.center))
    }
}

impl Frame {
    pub fn limb(&self) -> Limb {
        let ev = &self.cam.ev;
        let r = ev.position;
        // the image circle is symmetric about the plane of radial and velocity,
        // so the two limb points in that plane are the ends of a diameter
        let t = add(ev.velocity, scale(r, -dot(ev.velocity, r)));
        let t = if norm(t) > 1e-300 { scale(t, 1.0 / norm(t)) } else { cross(ev.normal, r) };
        let kappa = self.par.x_c / self.par.x_r;
        let c = self.par.delta2.sqrt();
        let k = [kappa, -kappa].map(|s| self.cam.sight_of_static(combine(-c, r, s, t, 0.0, r)).0);
        let inside = self.cam.sight_of_static(scale(r, -1.0)).0;
        let half = 0.5 * norm(add(k[0], scale(k[1], -1.0)));
        let mid = scale(add(k[0], k[1]), 0.5);
        // the axis is along the middle of the chord; when the circle is nearly
        // a great circle, along the normal of the chord in the symmetry plane
        let mut center = if norm(mid) > 0.1 {
            unit(mid, "limb axis")
        } else {
            let chord = add(k[0], scale(k[1], -1.0));
            unit(cross(chord, cross(chord, inside)), "limb axis")
        };
        let plane = dot(mid, center);
        // the star is the side that holds the image of its own centre
        let sign = if dot(inside, center) > plane { 1.0 } else { -1.0 };
        center = scale(center, sign);
        Limb { center, radius: half.atan2(sign * plane) }
    }

    /// Fraction of the unit pixel `(i, j)` inside the star. The limb inside the
    /// pixel is replaced by the parabola through three of its points, which
    /// leaves an error of order `(pixel/limb radius)^2`.
    pub fn coverage(&self, i: u32, j: u32) -> f64 {
        self.coverage_with(&self.limb(), i, j)
    }

    /// [`Frame::coverage`] with the limb computed once by the caller.
    pub fn coverage_with(&self, limb: &Limb, i: u32, j: u32) -> f64 {
        let (x, y) = (i as f64 + 0.5, j as f64 + 0.5);
        let n = self.cam.sight(x, y);
        let px = self.cam.pixel_solid_angle(x, y).sqrt();
        assert!(
            limb.radius > 8.0 * px,
            "the star's angular radius {} rad is below 8 pixels of {px} rad: use Frame::disc", limb.radius
        );
        let d0 = limb.depth(n);
        // image scales differ by up to 1/cos(field angle) between directions
        if d0.abs() * n[2].abs().max(0.05) > 2.0 * px {
            return if d0 > 0.0 { 1.0 } else { 0.0 };
        }
        let f = |x: f64, y: f64| limb.depth(self.cam.sight(x, y));
        let h = 0.25;
        let gx = (f(x + h, y) - f(x - h, y)) / (2.0 * h);
        let gy = (f(x, y + h) - f(x, y - h)) / (2.0 * h);
        // solve along the axis the depth changes most, at three offsets
        let steep_x = gx.abs() >= gy.abs();
        let g = if steep_x { gx } else { gy };
        if d0.abs() > 1.6 * g.abs() {
            return if d0 > 0.0 { 1.0 } else { 0.0 };
        }
        let root = |t: f64| {
            let e = |s: f64| if steep_x { f(x + s, y + t) } else { f(x + t, y + s) };
            let mut s = 0.0;
            for _ in 0..4 {
                s -= e(s) / g; // the slope varies by pixel/radius: each step gains 2+ digits
            }
            s
        };
        let (a, b, c) = (root(-0.5), root(0.0), root(0.5));
        // s(t) = b + p t + q t^2; the star is on the side where depth grows
        let (p, q) = (c - a, 2.0 * (a + c) - 4.0 * b);
        let below = clamped_area(b, p, q);
        if g > 0.0 { 1.0 - below } else { below }
    }
}

/// `int_{-1/2}^{1/2} clamp(s(t) + 1/2, 0, 1) dt`, `s = b + p t + q t^2`.
fn clamped_area(b: f64, p: f64, q: f64) -> f64 {
    let mut cuts = vec![-0.5, 0.5];
    for level in [-0.5, 0.5] {
        // q t^2 + p t + (b - level) = 0, stable form
        let c = b - level;
        let disc = p * p - 4.0 * q * c;
        if disc >= 0.0 {
            let z = -0.5 * (p + disc.sqrt().copysign(p));
            for t in [z / q, c / z] {
                if t.is_finite() && t > -0.5 && t < 0.5 {
                    cuts.push(t);
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let s = |t: f64| b + t * (p + t * q);
    cuts.windows(2)
        .map(|w| {
            let (t0, t1) = (w[0], w[1]);
            let m = s(0.5 * (t0 + t1));
            if m <= -0.5 {
                0.0
            } else if m >= 0.5 {
                t1 - t0
            } else {
                // Simpson is exact for a parabola
                (t1 - t0) * (0.5 + (s(t0) + 4.0 * m + s(t1)) / 6.0)
            }
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clamped_area_against_a_fine_sum() {
        for (b, p, q) in [(0.1, 0.3, 0.05), (0.4, 0.9, -0.1), (-0.45, 1.0, 0.2), (0.7, 0.0, 0.0), (0.2, 0.0, 0.0), (0.45, 0.1, -0.8)] {
            let n = 200_000;
            let sum: f64 = (0..n)
                .map(|k| {
                    let t = (k as f64 + 0.5) / n as f64 - 0.5;
                    (b + t * (p + t * q) + 0.5).clamp(0.0, 1.0)
                })
                .sum::<f64>() / n as f64;
            let a = clamped_area(b, p, q);
            println!("area({b}, {p}, {q}) = {a:.12}, sum {sum:.12}, tol 1e-9");
            assert!((a - sum).abs() < 1e-9);
        }
    }
}

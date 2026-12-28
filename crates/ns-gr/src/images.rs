//! Point sources at infinity: every image, its place on the camera sky, its
//! signed magnification and whether the star is in the way.
//!
//! In the plane of camera, star and source the sight line at angle `xi` from the
//! inward radial sees the direction at azimuth `Phi(xi)` (gr.bending-integral-
//! finite-radius through the turning point, theorem 2). `Phi` falls from
//! infinity at the critical ray to 0 at `xi = pi`, so image `n` of a source at
//! separation `Theta` from the outward radial is the unique root of
//! `Phi = Theta + n pi` (n even) or `Phi = (n + 1) pi - Theta` (n odd).
use crate::exact;
use crate::frame::Frame;
use crate::real::{Dd, Dual, Real};
use crate::vec3::*;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Default)]
pub struct Image {
    /// 0 primary, 1 secondary, 2.. relativistic; the light sweeps
    /// between `order * pi` and `(order + 1) * pi`.
    pub order: u32,
    /// +1: on the source's side of the star, -1: on the opposite side.
    pub sense: i8,
    pub n_cam: V3,
    pub pixel: Option<(f64, f64)>,
    /// Signed `dOmega_cam/dOmega_source`, aberration included. Infinite when
    /// the source is exactly behind (or, for higher orders, in front of) the star.
    pub magnification: f64,
    /// `nu_cam / nu_inf`
    pub g: f64,
    /// The ray meets the star. `images` still gives the place the image would
    /// have; `images_batch` leaves `n_cam` and `magnification` zero.
    pub occulted: bool,
}

/// Highest order [`Frame::images`] resolves: image `n` lies `~ e^{-n pi}` from
/// the critical ray, and the double-double kernels keep 16 digits of that
/// distance down to `1e-16`.
pub const MAX_ORDER: u32 = 10;

/// Azimuth that image `order` of a source at separation `theta` must sweep.
fn target(order: u32, theta: f64) -> Dd {
    if order % 2 == 0 {
        Dd::PI.scale(order as f64) + Dd::new(theta)
    } else {
        Dd::PI.scale(order as f64 + 1.0) - Dd::new(theta)
    }
}

/// Root of `Phi(xi) = phi`: `(sin xi, cos xi, |dPhi/dxi|, sin Phi)`.
fn invert_sweep(vc: Dd, phi: Dd) -> (Dd, Dd, Dd, Dd) {
    let one = Dd::new(1.0);
    // critical ray: sin xi_c = x_c 3 sqrt(3)/2, on the inward side
    let sc = exact::Ends::rtq(vc) * Dd::new(27.0).sqrt().scale(0.5);
    let cc = (one - sc * sc).sqrt();
    let crit = sc.atan2(cc);
    let top = Dd::PI - crit;
    let vd = Dual::cst(vc);
    // xi = crit + d; expand sin, cos about the critical angle to keep d
    let eval = |d: Dd| {
        let (s, c) = Dual::var(d).sin_cos();
        let (sx, cx) = (Dual::cst(sc) * c + Dual::cst(cc) * s, Dual::cst(cc) * c - Dual::cst(sc) * s);
        let p = exact::sweep(vd, sx, cx);
        (p.v, -p.d, sx.v, cx.v)
    };
    if phi.hi <= 0.0 {
        let e = top.scale(1e-9);
        let (_, d, ..) = eval(top - e); // the slope is even in pi - xi
        return (Dd::new(0.0), -one, d, Dd::new(0.0));
    }
    // safeguarded Newton in ln d
    let (mut lo, mut hi) = (-45.0f64, top.hi.ln());
    let guess = top.hi - phi.hi;
    let mut x = if guess > 0.2 { guess.ln() } else { (hi - 0.8 * (phi.hi - 0.7 * top.hi)).clamp(lo, hi) };
    let mut d = Dd::new(x.exp());
    for it in 0..80 {
        let (p, slope, sx, cx) = eval(d);
        let r = p - phi;
        if r.hi.abs() <= 1e-28 * (1.0 + phi.hi) || it == 79 {
            assert!(r.hi.abs() <= 1e-18 * (1.0 + phi.hi), "image search stopped at residual {:e} for sweep {}", r.hi, phi.hi);
            return (sx, cx, slope, phi.sin_cos().0);
        }
        if r.hi > 0.0 { lo = x } else { hi = x }
        let step = r / slope;
        let next = d + step;
        let ln = next.hi.max(1e-300).ln();
        if next.hi > 0.0 && ln > lo && ln < hi {
            x = ln;
            d = next;
        } else if r.hi.abs() < 1e-13 * (1.0 + phi.hi) && next.hi > 0.0 && next.hi <= top.hi {
            d = next; // the bracket is exhausted in f64, polish without it
        } else {
            x = 0.5 * (lo + hi);
            d = Dd::new(x.exp());
        }
    }
    unreachable!()
}

impl Frame {
    /// `(r_hat, side, theta)`: separation of the source from the outward radial
    /// and the unit vector toward it, orthogonal to the radial.
    fn separation(&self, s: V3) -> (V3, V3, f64) {
        let ev = &self.cam.ev;
        let r = ev.position;
        let side = cross(cross(r, s), r);
        let sn = norm(side);
        let theta = sn.atan2(dot(r, s));
        // a source on the axis has a ring of images: show the point in the orbit plane
        let side = if sn > 1e-300 { scale(side, 1.0 / sn) } else { cross(ev.normal, r) };
        (r, side, theta)
    }

    /// All images with order `<= max_order` of a source at infinity in the W
    /// direction `s`, primary first.
    pub fn images(&self, s: V3, max_order: u32) -> Vec<Image> {
        assert!(max_order <= MAX_ORDER, "image order {max_order} above {MAX_ORDER}");
        let s = unit(s, "source direction");
        let (r, side, theta) = self.separation(s);
        let ends = exact::Ends::new(self.star.rg, self.star.radius, self.cam.ev.r);
        let kappa2 = Dd::new(1.0) - ends.one_minus_kappa2();
        (0..=max_order)
            .map(|order| {
                let (sx, cx, slope, sp) = invert_sweep(ends.vc, target(order, theta));
                let sense = if order % 2 == 0 { 1 } else { -1 };
                let k = combine(-cx.hi, r, sense as f64 * sx.hi, side, 0.0, r);
                // sin(xi)/sin(Phi), both odd about the axis behind the camera
                let ratio = if sx.hi == 0.0 { 1.0 / slope.hi } else { (sx / sp).hi };
                let ratio = if sp.hi.abs() < 1e-30 && sx.hi > 0.0 { f64::INFINITY } else { ratio };
                self.image(order, sense, k, ratio / slope.hi, cx.hi > 0.0 && (sx * sx - kappa2).hi <= 0.0)
            })
            .collect()
    }

    fn image(&self, order: u32, sense: i8, k: V3, static_magnification: f64, occulted: bool) -> Image {
        // solid angles scale as 1/nu^2 under a boost
        let (n_cam, d) = self.cam.sight_of_static(k);
        Image {
            order,
            sense,
            n_cam,
            pixel: self.cam.project(n_cam),
            magnification: static_magnification / (d * d),
            g: d * self.c.irt_fc,
            occulted,
        }
    }

    /// Primary and secondary image of many sources, from the certified sky map.
    /// Occulted images carry no position.
    pub fn images_batch(&self, s: &[V3], out: &mut Vec<[Image; 2]>) {
        out.clear();
        out.reserve(s.len());
        for s in s {
            let s = unit(*s, "source direction");
            let (r, side, theta) = self.separation(s);
            out.push([0u32, 1].map(|order| {
                let sense = 1 - 2 * order as i8;
                let phi = if order == 0 { theta } else { 2.0 * PI - theta };
                match self.invert_map(phi) {
                    None => Image { order, sense, occulted: true, ..Image::default() },
                    Some((sx, cx, m)) => {
                        let k = combine(-cx, r, sense as f64 * sx, side, 0.0, r);
                        self.image(order, sense, k, m, false)
                    }
                }
            }));
        }
    }

    /// `(sin xi, cos xi, static magnification)` of the visible sight line that
    /// sweeps `phi`, `None` when it is behind the star.
    fn invert_map(&self, phi: f64) -> Option<(f64, f64, f64)> {
        if phi >= self.phi_limb {
            return None;
        }
        // a = pi - xi, the angle from the outward radial; Y = 2 cos^2(a/2)
        let y0 = self.c.y_sky0;
        let y_limb = self.kappa * self.kappa / self.y_span;
        let map = &self.maps().sky;
        let (sp, cp) = phi.sin_cos();
        let (mut lo, mut hi) = (0.0f64, self.a_limb);
        let mut a = phi.min(0.99 * hi);
        for it in 0..60 {
            let (sx, ca) = a.sin_cos();
            let y = (2.0 * (0.5 * a).cos().powi(2)).max(y_limb);
            let [(c, dc), (q, dq)] = map.value_and_slope((y - y0).clamp(map.lo, map.hi));
            let (q, dq) = (q / self.kappa, dq / self.kappa);
            let sn = q * sx;
            // residual angle, and dPhi/da from both components (dY/da = -sin a)
            let r = (sn * cp - c * sp).atan2(c * cp + sn * sp);
            let slope = c * (q * ca - dq * sx * sx) + sn * dc * sx;
            let step = r / slope;
            if step.abs() <= 2e-16 * (1.0 + a) || (it > 8 && step.abs() < 1e-15) {
                return Some((sx, -ca, 1.0 / (q * slope)));
            }
            if r > 0.0 { hi = a } else { lo = a }
            let n = a - step;
            a = if n >= lo && n <= hi { n } else { 0.5 * (lo + hi) };
        }
        panic!("image inversion did not converge for sweep {phi}, limb at {}", self.phi_limb);
    }
}

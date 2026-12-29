//! One pixel, written out plainly in double-double: explicit vectors, explicit
//! boosts, exact arcs. The fast kernel is tested against this, and this is
//! tested against the ODE oracle. No shared algebra with `frame.rs`.
use crate::camera::{Camera, Projection};
use crate::exact::{self, C_CGS, Ends};
use crate::real::{Dd, Real};
use crate::star::Star;
use crate::vec3::*;

/// Everything the fast path returns for one pixel.
#[derive(Clone, Copy, Debug, Default)]
pub struct Pixel {
    pub star: bool,
    pub dir: V3,
    pub g: f64,
    pub colat: f64,
    pub lon: f64,
    pub cos_em: f64,
    pub k_body: V3,
    pub delay: f64,
    pub pol: [f64; 2],
}

/// Four-vector `(e_0, spatial)` on a static tetrad with spatial axes W.
#[derive(Clone, Copy)]
struct P4<T>(T, [T; 3]);
impl<T: Real> P4<T> {
    fn dot(self, o: Self) -> T {
        dot(self.1, o.1) - self.0 * o.0
    }
    fn axpy(self, k: T, o: Self) -> Self {
        P4(self.0 + k * o.0, add(self.1, scale(o.1, k)))
    }
}
/// Leg `n` carried by the pure boost to four-velocity `u`.
fn boosted<T: Real>(u: P4<T>, n: [T; 3]) -> P4<T> {
    let un = dot(u.1, n);
    P4(un, add(n, scale(u.1, un / (T::of(1.0) + u.0))))
}

/// Photon at the surface as the co-rotating emitter sees it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Emission<T> {
    pub n_body: [T; 3],
    pub k_body: [T; 3],
    pub cos_em: T,
    /// photon energy in the co-rotating frame, in units of the energy at infinity
    pub energy: T,
    /// `e_perp` in static gauge on (orbit-plane normal, normal x direction)
    pub frame: [T; 2],
}

/// Rotation angle of the body axes at `t - delay`, reduced to one turn.
pub(crate) fn phase(star: &Star, t: f64, delay: Dd) -> Dd {
    let p = Dd::new(star.omega) * (Dd::new(t) - delay);
    let turn = Dd::PI.scale(2.0);
    p - turn * Dd::new((p.hi / turn.hi).round())
}
/// Unit spin axis and body meridian.
fn body_axes<T: Real>(star: &Star) -> [[T; 3]; 2] {
    let axis = unit(star.axis.map(T::of), "spin axis");
    [axis, unit_orthogonal(star.meridian.map(T::of), axis, "meridian")]
}

/// `n`: position on the sphere; `tau`: tangent of the ray there, toward the
/// observer; `lhat = n x tau`; `(sa, ca)` of the static emission angle.
pub(crate) fn emission<T: Real>(
    star: &Star, n: [T; 3], tau: [T; 3], lhat: [T; 3], sa: T, ca: T, phase: T,
) -> Emission<T> {
    let (zero, one) = (T::of(0.0), T::of(1.0));
    // static tetrad at the surface: energy and direction of the photon
    let e_r = one / (one - T::of(star.rg) / T::of(star.radius)).sqrt();
    let q = P4(e_r, combine(e_r * ca, n, e_r * sa, tau, zero, n));
    // surface element: rigid rotation, u = gamma (e_t + beta phi_hat)
    let [axis, meridian] = body_axes::<T>(star);
    let beta = T::of(star.omega) * T::of(star.radius) / T::of(C_CGS) * e_r;
    let bv = scale(cross(axis, n), beta);
    let gs = one / (one - dot(bv, bv)).sqrt();
    let us = P4(gs, scale(bv, gs));
    let e_em = -q.dot(us);
    // co-rotating triad: the static one carried by the pure boost
    let k_em = [[one, zero, zero], [zero, one, zero], [zero, zero, one]].map(|ax| q.dot(boosted(us, ax)) / e_em);

    // body axes at the emission time
    let (sp, cp) = phase.sin_cos();
    let m2 = cross(axis, meridian);
    let bx = combine(cp, meridian, sp, m2, zero, axis);
    let by = combine(-sp, meridian, cp, m2, zero, axis);
    let to_body = |v: [T; 3]| [dot(v, bx), dot(v, by), dot(v, axis)];

    // polarisation: e_perp in the co-rotating frame, along n x k'
    let ep = cross(n, k_em);
    let l = norm(ep);
    // radial emission has no plane of incidence: use the orbit plane
    let ep = if l.val() > 0.0 { scale(ep, one / l) } else { cross(n, tau) };
    let f = boosted(us, ep);
    let f0 = f.axpy(-(f.0 / q.0), q); // static gauge: no time component
    let dir_s = scale(q.1, one / q.0);
    Emission {
        n_body: to_body(n),
        k_body: to_body(k_em),
        cos_em: dot(k_em, n),
        energy: e_em,
        frame: [dot(f0.1, lhat), dot(f0.1, cross(lhat, dir_s))],
    }
}
impl<T: Real> Emission<T> {
    pub fn colat(&self) -> f64 {
        (self.n_body[0].sq() + self.n_body[1].sq()).sqrt().atan2(self.n_body[2]).val()
    }
    pub fn lon(&self) -> f64 {
        self.n_body[1].atan2(self.n_body[0]).val()
    }
}

/// Unit sight direction of a pixel position, [`Camera::sight`] with more digits.
fn sight(cam: &Camera, x: f64, y: f64) -> [Dd; 3] {
    let (dx, dy) = (Dd::diff(x, cam.cx), Dd::diff(cam.cy, y));
    match cam.projection() {
        Projection::Pinhole { f_px } => unit([dx, dy, Dd::new(f_px)], "sight line"),
        Projection::Equidistant { f_px } => {
            let r = (dx * dx + dy * dy).sqrt();
            let (s, c) = (r / Dd::new(f_px)).sin_cos();
            let k = if r.hi > 0.0 { s / r } else { Dd::new(1.0 / f_px) };
            [dx * k, dy * k, c]
        }
    }
}

pub fn trace(star: &Star, cam: &Camera, x: f64, y: f64) -> Pixel {
    trace_dd(star, cam, sight(cam, x, y))
}
/// The same for a unit sight direction in camera axes.
pub fn trace_sight(star: &Star, cam: &Camera, n_cam: V3) -> Pixel {
    trace_dd(star, cam, unit(n_cam.map(Dd::new), "sight line"))
}

fn trace_dd(star: &Star, cam: &Camera, n_cam: [Dd; 3]) -> Pixel {
    let ev = cam.event();
    let (zero, one) = (Dd::new(0.0), Dd::new(1.0));
    let up = |v: V3| v.map(Dd::new);
    let hi = |v: [Dd; 3]| v.map(|x| x.hi);
    let uv = scale(up(ev.velocity), Dd::new(ev.gamma));
    let u = P4((one + dot(uv, uv)).sqrt(), uv);
    // the camera axes, freed of their rounding
    let fwd = unit(up(cam.legs[2]), "image axis");
    let right = unit_orthogonal(up(cam.legs[0]), fwd, "image right");
    let legs = [right, cross(right, fwd), fwd].map(|l| boosted(u, l));
    // photon of unit camera energy moving along -n_cam
    let mut p = u;
    for i in 0..3 {
        p = p.axpy(-n_cam[i], legs[i]);
    }
    let e = p.0;
    let r_hat = unit(up(ev.position), "camera position");
    let k = scale(p.1, -(one / e));
    // angle of the sight line from the inward radial
    let k_in = -dot(k, r_hat);
    let k_t = add(k, scale(r_hat, k_in));
    let sx = norm(k_t);
    let ends = Ends::new(star.rg, star.radius, ev.r);
    let kappa = Ends::rtq(ends.vc) / Ends::rtq(ends.vr);
    let e_inf = e * (one - ends.vc).sqrt();
    // any transverse direction will do for the exactly radial ray
    let t_hat = if sx.hi > 0.0 { scale(k_t, one / sx) } else { cross(up(ev.normal), r_hat) };

    if k_in.hi <= 0.0 || (sx - kappa).hi > 0.0 {
        let (s, c) = exact::sweep(ends.vc, sx, k_in).sin_cos();
        return Pixel {
            dir: hi(combine(c, r_hat, s, t_hat, zero, r_hat)),
            g: (one / e_inf).hi,
            ..Pixel::default()
        };
    }
    // star: sin(alpha) = sin(xi)/kappa
    let sa = sx / kappa;
    let ca2 = (one - sa) * (one + sa);
    let ca = if ca2.hi > 0.0 { ca2.sqrt() } else { zero };
    let (s, c) = exact::psi(&ends, sa, ca).sin_cos();
    let n = combine(c, r_hat, s, t_hat, zero, r_hat);
    let delay = exact::light_time_rg(&ends, sa, ca) * Dd::new(star.rg) / Dd::new(C_CGS);
    // tangent of the ray at n: from n toward the camera in the orbit plane
    let tau = combine(s, r_hat, -c, t_hat, zero, r_hat);
    let lhat = cross(r_hat, scale(t_hat, -one)); // r x p / |r x p|
    let em = emission(star, n, tau, lhat, sa, ca, phase(star, ev.t, delay));

    // parallel transport: the components of e_perp on the orbit-plane normal
    // and its companion in the plane are constant along the ray
    let dir_c = scale(p.1, one / p.0);
    let fc = P4(zero, combine(em.frame[0], lhat, em.frame[1], cross(lhat, dir_c), zero, r_hat));
    // camera frame: remove the time component along p, project on the image axes
    let fc = fc.axpy(-(fc.dot(u) / p.dot(u)), p);
    let v = legs.map(|l| fc.dot(l));
    let ex = unit(add([one, zero, zero], scale(n_cam, -n_cam[0])), "image right");
    // e_y completes: right x forward = up in components (right, up, forward)
    let ey = scale(cross(ex, n_cam), -one);
    let (px, py) = (dot(v, ex), dot(v, ey));
    let pn = px * px + py * py;

    Pixel {
        star: true,
        dir: hi(em.n_body),
        g: (one / (em.energy * e_inf)).hi,
        colat: em.colat(),
        lon: em.lon(),
        cos_em: em.cos_em.hi,
        k_body: hi(em.k_body),
        delay: delay.hi,
        pol: [((px * px - py * py) / pn).hi, ((px * py).scale(2.0) / pn).hi],
    }
}

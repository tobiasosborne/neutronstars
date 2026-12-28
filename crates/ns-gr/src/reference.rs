//! One pixel, written out plainly: explicit vectors, explicit boosts, exact
//! double-double arcs. The fast kernel is tested against this, and this is
//! tested against the ODE oracle. No shared algebra with `frame.rs`.
use crate::camera::Camera;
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
struct P4(f64, V3);
impl P4 {
    fn dot(self, o: P4) -> f64 {
        dot(self.1, o.1) - self.0 * o.0
    }
    fn axpy(self, k: f64, o: P4) -> P4 {
        P4(self.0 + k * o.0, add(self.1, scale(o.1, k)))
    }
}
/// Leg `n` carried by the pure boost to four-velocity `u`.
fn boosted(u: P4, n: V3) -> P4 {
    let un = dot(u.1, n);
    P4(un, add(n, scale(u.1, un / (1.0 + u.0))))
}

pub fn trace(star: &Star, cam: &Camera, x: f64, y: f64) -> Pixel {
    let ev = cam.event();
    let n_cam = cam.sight(x, y);
    let u = P4(ev.gamma, scale(ev.velocity, ev.gamma));
    let legs = cam.legs.map(|l| boosted(u, l));
    // photon of unit camera energy moving along -n_cam
    let mut p = u;
    for i in 0..3 {
        p = p.axpy(-n_cam[i], legs[i]);
    }
    let e = p.0;
    let r_hat = ev.position;
    let k = scale(p.1, -1.0 / e);
    // angle of the sight line from the inward radial
    let k_in = -dot(k, r_hat);
    let k_t = add(k, scale(r_hat, k_in));
    let sx = norm(k_t);
    let ends = Ends::new(star.rg, star.radius, ev.r);
    let kappa = (Ends::rtq(ends.vc) / Ends::rtq(ends.vr)).hi;
    let xi = sx.atan2(k_in);
    let (sxd, cxd) = Dd::new(xi).sin_cos();
    let e_inf = e * (Dd::new(1.0) - ends.vc).sqrt().hi;
    // any transverse direction will do for the exactly radial ray
    let t_hat = if sx > 0.0 { scale(k_t, 1.0 / sx) } else { cross(ev.normal, r_hat) };

    if k_in <= 0.0 || sx > kappa {
        let phi = exact::sweep(ends.vc, sxd, cxd);
        let (s, c) = phi.sin_cos();
        return Pixel {
            dir: combine(c.hi, r_hat, s.hi, t_hat, 0.0, r_hat),
            g: 1.0 / e_inf,
            ..Pixel::default()
        };
    }
    // star: sin(alpha) = sin(xi)/kappa, both cosines without cancellation
    let kd = Ends::rtq(ends.vc) / Ends::rtq(ends.vr);
    let sa = sxd / kd;
    let ca2 = Dd::new(1.0) - sa * sa;
    let ca = if ca2.hi > 0.0 { ca2.sqrt() } else { Dd::new(0.0) };
    let psi = exact::psi(&ends, sa, ca);
    let (s, c) = psi.sin_cos();
    let n = combine(c.hi, r_hat, s.hi, t_hat, 0.0, r_hat);
    let delay = (exact::light_time_rg(&ends, sa, ca) * Dd::new(star.rg) / Dd::new(C_CGS)).hi;

    // static tetrad at the surface: energy and direction of the photon
    let e_r = e_inf / (Dd::new(1.0) - ends.vr).sqrt().hi;
    // tangent of the ray at n: from n toward the camera in the orbit plane
    let tau = combine(s.hi, r_hat, -c.hi, t_hat, 0.0, r_hat);
    let q = P4(e_r, combine(e_r * ca.hi, n, e_r * sa.hi, tau, 0.0, n));

    // surface element: rigid rotation, u = gamma (e_t + beta phi_hat)
    let axis = star.axis;
    let sin_phi_hat = cross(axis, n); // sin(theta) phi_hat
    let beta = star.omega * star.radius / C_CGS / (1.0 - star.compactness()).sqrt();
    let bv = scale(sin_phi_hat, beta);
    let gs = 1.0 / (1.0 - dot(bv, bv)).sqrt();
    let us = P4(gs, scale(bv, gs));
    let e_em = -q.dot(us);
    // co-rotating triad: the static one carried by the pure boost
    let k_em = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|ax| q.dot(boosted(us, ax)) / e_em);

    // body axes at the emission time
    let phase = star.omega * (ev.t - delay);
    let m2 = cross(axis, star.meridian);
    let bx = combine(phase.cos(), star.meridian, phase.sin(), m2, 0.0, axis);
    let by = combine(-phase.sin(), star.meridian, phase.cos(), m2, 0.0, axis);
    let to_body = |v: V3| [dot(v, bx), dot(v, by), dot(v, axis)];
    let nb = to_body(n);

    // polarisation: e_perp in the co-rotating frame, along n x k'
    let mut ep = cross(n, k_em);
    let l = norm(ep);
    // radial emission has no plane of incidence: use the orbit plane
    ep = if l > 0.0 { scale(ep, 1.0 / l) } else { cross(n, tau) };
    let f = boosted(us, ep);
    // parallel transport: the orbit-plane normal and its companion in the plane
    let lhat = cross(r_hat, scale(t_hat, -1.0)); // r x p / |r x p|
    let in_plane = |dir: V3| cross(lhat, dir);
    // components of f on (lhat, in-plane) are gauge invariant
    let dir_s = scale(q.1, 1.0 / q.0);
    let f0 = f.axpy(-f.0 / q.0, q); // static gauge: no time component
    let (a, b) = (dot(f0.1, lhat), dot(f0.1, in_plane(dir_s)));
    let dir_c = scale(p.1, 1.0 / p.0);
    let fc = P4(0.0, combine(a, lhat, b, in_plane(dir_c), 0.0, r_hat));
    // camera frame: remove the time component along p, project on the image axes
    let fc = fc.axpy(fc.dot(u) / p.dot(u) * -1.0, p);
    let v = legs.map(|l| fc.dot(l));
    let ex = {
        let r = [1.0, 0.0, 0.0];
        unit(add(r, scale(n_cam, -n_cam[0])), "image right")
    };
    // e_y completes: right x forward = up in components (right, up, forward)
    let ey = [
        -(ex[1] * n_cam[2] - ex[2] * n_cam[1]),
        -(ex[2] * n_cam[0] - ex[0] * n_cam[2]),
        -(ex[0] * n_cam[1] - ex[1] * n_cam[0]),
    ];
    let (px, py) = (dot(v, ex), dot(v, ey));
    let pn = px * px + py * py;

    Pixel {
        star: true,
        dir: nb,
        g: 1.0 / e_em,
        colat: nb[0].hypot(nb[1]).atan2(nb[2]),
        lon: nb[1].atan2(nb[0]),
        cos_em: dot(k_em, n),
        k_body: to_body(k_em),
        delay,
        pol: [(px * px - py * py) / pn, 2.0 * px * py / pn],
    }
}

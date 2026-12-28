//! Extended emission: the whole star as one exact quadrature, and the Jacobian
//! between the camera sky and the stellar surface.
//!
//! With `w = cos alpha`, `sin xi = kappa sin alpha` (gr.observer-sky-angle), the
//! solid angle in the static frame is
//!   `sin xi dxi dphi = kappa^2 w dw dphi / cos xi`,
//!   `cos xi = sqrt(delta^2 + kappa^2 w^2)`.
//! `w = (delta/kappa) sinh t` turns it into `delta sinh t dt dphi`: analytic for
//! every camera distance, so Gauss-Legendre in `t` times the trapezoid rule in
//! `phi` converges geometrically. A camera frame sees `dOmega/D^2`.
use crate::exact::{self, C_CGS, Ends};
use crate::frame::{Frame, Run, RUN};
use crate::kernel::Cubic;
use crate::real::{Cx, Dd, Real};
use crate::reference;
use crate::star::Star;
use crate::vec3::*;
use std::f64::consts::TAU;

/// One quadrature node: evaluate the surface intensity there.
#[derive(Clone, Copy, Debug, Default)]
pub struct DiscNode {
    pub n_body: V3,
    pub colat: f64,
    pub lon: f64,
    pub cos_em: f64,
    pub k_body: V3,
    pub g: f64,
    pub pol: [f64; 2],
    pub delay: f64,
    /// sr on the camera sky; cm^2 for `disc_at_infinity`
    pub weight: f64,
}

/// Gauss-Legendre nodes and weights on `[0, 1]`.
pub fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    assert!(n > 0, "empty quadrature");
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut d = 0.0;
            for _ in 0..100 {
                let (mut a, mut b) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (a, b) = (b, ((2.0 * k - 1.0) * x * b - (k - 1.0) * a) / k);
                }
                if n == 1 {
                    (a, b) = (1.0, x);
                }
                d = n as f64 * (x * b - a) / (x * x - 1.0);
                let step = b / d;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * d * d))
        })
        .collect()
}

impl Frame {
    /// `F_nu(nu) = sum weight g^3 I_em(nu/g, node)`: flux density at the camera
    /// from the whole star. The error falls geometrically with both orders.
    pub fn disc(&self, n_radial: usize, n_azimuth: usize) -> Vec<DiscNode> {
        assert!(n_radial > 0 && n_azimuth > 0, "empty disc quadrature {n_radial} x {n_azimuth}");
        let ev = &self.cam.ev;
        let r = ev.position;
        let phi_hat = cross(ev.normal, r);
        let kappa = self.par.x_c / self.par.x_r;
        let delta = self.par.delta2.sqrt();
        let top = (kappa / delta).asinh();
        let gl = gauss_legendre(n_radial);
        let mut sights = Vec::with_capacity(n_radial * n_azimuth);
        let mut weights = Vec::with_capacity(n_radial * n_azimuth);
        for &(x, wx) in &gl {
            let t = top * x;
            let sh = t.sinh();
            let (cx, w) = (delta * t.cosh(), delta / kappa * sh);
            let sx = kappa * ((1.0 - w) * (1.0 + w)).sqrt();
            for j in 0..n_azimuth {
                let (s, c) = (TAU * (j as f64 + 0.5) / n_azimuth as f64).sin_cos();
                let (n, d) = self.cam.sight_of_static(combine(-cx, r, sx * c, phi_hat, sx * s, ev.normal));
                sights.push(n);
                weights.push(delta * sh * top * wx * TAU / n_azimuth as f64 / (d * d));
            }
        }
        let mut out = Vec::with_capacity(sights.len());
        let mut run = Run::new();
        for (n, w) in sights.chunks(RUN).zip(weights.chunks(RUN)) {
            self.trace_sights(n, &mut run);
            for i in 0..n.len() {
                assert!(run.hit[i] != 0, "disc node at {:?} misses the star", n[i]);
                out.push(DiscNode {
                    n_body: [0, 1, 2].map(|k| run.dir[k][i]),
                    colat: run.colat[i],
                    lon: run.lon[i],
                    cos_em: run.cos_em[i],
                    k_body: [0, 1, 2].map(|k| run.k_body[k][i]),
                    g: run.g[i],
                    pol: [run.pol[0][i], run.pol[1][i]],
                    delay: run.delay[i],
                    weight: w[i],
                });
            }
        }
        out
    }

    /// `dOmega_cam/dA` at a star pixel, sr cm^-2: solid angle on the camera sky
    /// per area `R^2 sin(colat) dcolat dlon` of the rotating surface, light-time
    /// retardation included. Negative on mirror images of the surface.
    pub fn surface_jacobian(&self, x: f64, y: f64) -> f64 {
        let ev = &self.cam.ev;
        let n = self.cam.sight(x, y);
        let k = self.cam.static_sight(x, y);
        let d = self.cam.sight_of_static(k).1;
        let k_in = -dot(k, ev.position);
        let k_t = add(k, scale(ev.position, k_in));
        let sx = norm(k_t);
        let kappa = self.par.x_c / self.par.x_r;
        let sa = sx / kappa;
        assert!(k_in > 0.0 && sa <= 1.0, "pixel ({x}, {y}), sight {n:?}, is not on the star");
        let ca = if kappa * kappa > 0.5 {
            ((k_in * k_in - self.par.delta2).max(0.0)).sqrt() / kappa
        } else {
            ((1.0 - sa) * (1.0 + sa)).sqrt()
        };
        let (psi, slope) = exact::psi_and_slope(&self.ends, sa.atan2(ca));
        let (s, c) = psi.sin_cos();
        // sin(xi)/sin(psi) -> kappa/psi' at the centre
        let ratio = if sx < 1e-12 { kappa / slope } else { sx / s };
        let t_hat = if sx > 0.0 { scale(k_t, 1.0 / sx) } else { cross(ev.normal, ev.position) };
        let star = &self.star;
        let pos = combine(c, ev.position, s, t_hat, 0.0, t_hat);
        let tau = combine(s, ev.position, -c, t_hat, 0.0, t_hat);
        // body longitude = phi + omega T, and the light time T falls toward the
        // camera with slope b/c (dT = b dpsi / c)
        let beta = star.omega * star.radius / C_CGS * star.one_plus_z();
        let sweep = 1.0 - beta * dot(cross(star.axis, pos), tau) * sa;
        ratio * kappa * ca / (k_in * slope) / (d * d * star.radius * star.radius * sweep)
    }
}

/// Light time from the surface to a distant observer minus that of the radial
/// ray, in `r_g/c`: the limit of theorem 3, `v_c -> 0`.
fn delay_to_infinity(vr: Dd, sa: Dd, ca: Dd) -> Dd {
    let one = Dd::new(1.0);
    if sa.hi < 1e-15 {
        return Dd::new(0.0);
    }
    let beta = sa / Ends::rtq(vr);
    let q = Cubic::null(one / beta.sq());
    let v = ((ca + one) / (beta * vr)).sq() + one - vr;
    let ib = one / beta;
    let (_, iv, [j]) = q.arc_integrals(vr, -(ca * ib), Dd::new(0.0), v, None, [(Cx::real(one), ib)]);
    let r = one - vr;
    let log = (r * r.sqrt()).scale(2.0) / (one + ca);
    (one - ca) / vr + log.ln() + (beta * iv).scale(0.5) - (ib * j.re).scale(1.5)
}

/// The star for a static observer at infinity in the W direction `obs`.
///
/// `t` is the arrival time minus the travel time of the radial ray, `delay` the
/// extra travel time of the node's ray, so the node shines at `t - delay`.
/// Weights are areas `b db dphi`, cm^2, and sum to `pi b_max^2`: divide by the
/// distance squared for sr. Polarisation axes: `up` is the spin axis projected
/// on the sky (the body meridian for a pole-on star), `right = up x obs`.
pub fn disc_at_infinity(star: &Star, obs: V3, t: f64, n_radial: usize, n_azimuth: usize) -> Vec<DiscNode> {
    assert!(n_radial > 0 && n_azimuth > 0, "empty disc quadrature {n_radial} x {n_azimuth}");
    let obs = unit(obs, "observer direction");
    let hint = if norm(cross(star.axis, obs)) > 1e-6 { star.axis } else { star.meridian };
    let up = unit_orthogonal(hint, obs, "sky north");
    let right = cross(up, obs);
    let vr = Dd::new(star.rg) / Dd::new(star.radius);
    let ends = Ends { vr, vc: Dd::new(0.0), dv: vr };
    let b2 = star.b_max().powi(2);
    let mut out = Vec::with_capacity(n_radial * n_azimuth);
    for (w, ww) in gauss_legendre(n_radial) {
        let ca = Dd::new(w);
        let sa = ((Dd::new(1.0) - ca) * (Dd::new(1.0) + ca)).sqrt();
        let (sp, cp) = exact::psi(&ends, sa, ca).sin_cos();
        let delay = (delay_to_infinity(vr, sa, ca) * Dd::new(star.rg) / Dd::new(C_CGS)).hi;
        for j in 0..n_azimuth {
            let (s, c) = (TAU * (j as f64 + 0.5) / n_azimuth as f64).sin_cos();
            let side = combine(c, right, s, up, 0.0, up);
            let n = combine(cp.hi, obs, sp.hi, side, 0.0, up);
            let tau = combine(sp.hi, obs, -cp.hi, side, 0.0, up);
            let lhat = cross(n, tau);
            let em = reference::emission(star, n, tau, lhat, sa.hi, ca.hi, t - delay);
            // the light arrives along obs: e_perp = a lhat + b lhat x obs
            let e = combine(em.frame[0], lhat, em.frame[1], cross(lhat, obs), 0.0, up);
            let (px, py) = (dot(e, right), dot(e, up));
            let pn = px * px + py * py;
            out.push(DiscNode {
                n_body: em.n_body,
                colat: em.colat(),
                lon: em.lon(),
                cos_em: em.cos_em,
                k_body: em.k_body,
                g: 1.0 / em.energy,
                pol: [(px * px - py * py) / pn, 2.0 * px * py / pn],
                delay,
                weight: b2 * w * ww * TAU / n_azimuth as f64,
            });
        }
    }
    out
}

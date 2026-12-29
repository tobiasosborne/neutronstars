//! Unbound timelike geodesic of the camera (pipeline.camera-worldline) in
//! closed form, and the parallel transport of a gyroscope along it.
//!
//! With `v = r_g/r`, `a = 1/l^2`, `l = L/(c r_g)`, `e2 = E^2 - 1`:
//! `(dv/dphi)^2 = v^3 - v^2 + a v + e2 a`
//! (gr.timelike-radial-equation-schwarzschild over `L^2/r^4`); DERIVATION.md, theorems 5 to 7.
use crate::exact::C_CGS;
use crate::kernel::Cubic;
use crate::real::{Cx, Dd, Real};
use crate::star::Star;
use crate::vec3::*;

#[derive(Clone, Copy, Debug)]
pub struct Orbit {
    rg: f64,
    r_peri: f64,
    vp: Dd,
    e2: Dd,
    energy: Dd,
    cubic: Cubic<Dd>,
    /// `-Q'(v_p)`
    kp: Dd,
    peri: V3,
    side: V3,
    normal: V3,
}

/// One event of the camera worldline.
#[derive(Clone, Copy, Debug)]
pub struct CameraEvent {
    pub tau: f64,
    pub t: f64,
    pub r: f64,
    pub phi: f64,
    /// Unit vector from the star to the camera, axes W.
    pub position: V3,
    /// Three-velocity over c measured by the static observer, axes W.
    pub velocity: V3,
    pub gamma: f64,
    /// `u^t` (1; gr.timelike-dt-dtau-schwarzschild), `u^r` (cm/s), `u^theta`, `u^phi` (1/s) in the orbit plane.
    pub u: [f64; 4],
    /// Rotation of a gyroscope against the frame (w1, w3) of theorem 7, rad.
    pub precession: f64,
    /// Normal of the orbit plane, axes W.
    pub normal: V3,
}

/// Largest radius over that of the periastron. The logarithm of this ratio in the
/// proper time runs out of double-double digits near `1e17`.
const FARTHEST: f64 = 1e15;

struct Raw {
    v: Dd,
    dv: Dd,
    phi: Dd,
    tau: Dd,
    t: Dd,
    gyro: Dd,
}

impl Orbit {
    /// `v_inf_over_c` in (0, 1) (gr.timelike-unbound-condition); `r_peri` in cm. `peri_dir`: direction of
    /// periastron; `normal`: direction of the angular momentum.
    pub fn new(star: &Star, v_inf_over_c: f64, r_peri: f64, peri_dir: V3, normal: V3) -> Orbit {
        assert!(
            r_peri > star.radius && r_peri.is_finite(),
            "periastron {r_peri} cm is not outside the star, R = {} cm", star.radius
        );
        Orbit::from_scales(star.rg, v_inf_over_c, r_peri, peri_dir, normal)
    }

    pub(crate) fn from_scales(rg: f64, vinf: f64, r_peri: f64, peri_dir: V3, normal: V3) -> Orbit {
        assert!(vinf > 0.0 && vinf < 1.0, "speed at infinity {vinf} c is not in (0, 1)");
        let one = Dd::new(1.0);
        let b2 = Dd::new(vinf) * Dd::new(vinf);
        // gr.timelike-speed-at-infinity: E^2 = 1/(1 - v^2)
        let e2 = b2 / (one - b2);
        let energy = (one + e2).sqrt();
        let vp = Dd::new(rg) / Dd::new(r_peri);
        // gr.timelike-angular-momentum-from-periastron, solved for 1/l^2
        let a = vp * vp * (one - vp) / (e2 + vp);
        let kp = vp.scale(2.0) - vp * vp.scale(3.0) - a;
        assert!(
            kp.hi > 0.0,
            "no periastron at {r_peri} cm for v_inf = {vinf} c: the orbit is captured (-Q'(v_p) = {})", kp.hi
        );
        let cubic = Cubic::new(a, e2 * a, vp);
        let normal = unit(normal, "orbit normal");
        let peri = unit_orthogonal(peri_dir, normal, "periastron direction");
        let side = cross(normal, peri);
        Orbit { rg, r_peri, vp, e2, energy, cubic, kp, peri, side, normal }
    }

    pub fn r_peri(&self) -> f64 {
        self.r_peri
    }
    /// Specific energy `E` (gr.timelike-constants-schwarzschild).
    pub fn energy(&self) -> f64 {
        self.energy.hi
    }
    /// Specific angular momentum `r^2 dphi/dtau`, cm^2/s (gr.timelike-dphi-dtau-schwarzschild).
    pub fn angular_momentum(&self) -> f64 {
        C_CGS * self.rg / self.cubic.a.sqrt().hi
    }

    /// `Q(v)/(v_p - v)`, positive on the orbit (gr.timelike-periastron-cubic).
    fn cofactor(&self, v: Dd) -> Dd {
        let one = Dd::new(1.0);
        -(v * (v + self.vp - one) + self.vp * (self.vp - one) + self.cubic.a)
    }

    /// Closed forms at `r = r_p + s^2` (gr.timelike-proper-time-quadrature; cm in, units of `r_g` out).
    fn outbound(&self, s: Dd) -> Raw {
        let rp = Dd::new(self.r_peri);
        let r = rp + s * s;
        let v = Dd::new(self.rg) / r;
        assert!(r.hi <= FARTHEST * self.r_peri, "the camera is {:e} cm away, more than {FARTHEST:e} periastron distances", r.hi);
        let dv = self.vp * s * s / r;
        let one = Dd::new(1.0);
        let (a, c) = (self.cubic.a, self.cubic.c);
        let zero = Dd::new(0.0);
        if s.hi == 0.0 {
            return Raw { v, dv, phi: zero, tau: zero, t: zero, gyro: zero };
        }
        let r2 = self.cofactor(v);
        let arc_v = r2 / dv + one - self.vp - v;
        let rx = (self.kp / dv).sqrt();
        let sig = a.sqrt();
        let (phi, iv, [j0, j1, jg]) = self.cubic.arc_integrals(
            self.vp,
            zero,
            v,
            arc_v,
            Some(rx),
            [
                (Cx::real(zero), c.sqrt()),
                (Cx::real(one), (a + c).sqrt()),
                (Cx::new(zero, sig), (a + c).sqrt()),
            ],
        );
        // c int dphi/v^2 = sqrt(Q)/v + int v/2 - (a/2) int 1/v
        let rq = (dv * r2).sqrt();
        let i2 = (rq / v + iv.scale(0.5) - (a * j0.re).scale(0.5)) / c;
        let tau = sig * i2;
        // dt = E dtau/(1 - v), 1/(v^2 (1-v)) = 1/v^2 + 1/v + 1/(1-v)
        let t = self.energy * (tau + sig * (j0.re - j1.re));
        // dPsi = E dphi/(1 + v^2/a)
        let gyro = self.energy * sig * jg.im;
        Raw { v, dv, phi, tau, t, gyro }
    }

    fn event(&self, raw: &Raw, sign: f64) -> CameraEvent {
        let one = Dd::new(1.0);
        let f = one - raw.v;
        let rf = f.sqrt();
        let gamma = self.energy / rf;
        let r2 = self.cofactor(raw.v);
        // dr/(c dtau) = sqrt(Q/a)
        let rdot = (raw.dv * r2 / self.cubic.a).sqrt();
        let ur = (rdot / rf).hi * sign;
        let up = (raw.v / self.cubic.a.sqrt()).hi;
        // u.u = -1 in units of c at every event (fail loud)
        let norm = -gamma.hi * gamma.hi + ur * ur + up * up;
        assert!((norm + 1.0).abs() < 1e-12 * gamma.hi * gamma.hi, "u.u = {norm} at r_g/r = {}", raw.v.hi);
        let (s, c) = raw.phi.sin_cos();
        let s = s.hi * sign;
        let position = combine(c.hi, self.peri, s, self.side, 0.0, self.normal);
        let phi_hat = combine(-s, self.peri, c.hi, self.side, 0.0, self.normal);
        let g = gamma.hi;
        let r = (Dd::new(self.rg) / raw.v).hi;
        let unit_t = self.rg / C_CGS;
        CameraEvent {
            tau: raw.tau.hi * unit_t * sign,
            t: raw.t.hi * unit_t * sign,
            r,
            phi: raw.phi.hi * sign,
            position,
            velocity: combine(ur / g, position, up / g, phi_hat, 0.0, self.normal),
            gamma: g,
            u: [(self.energy / f).hi, C_CGS * rdot.hi * sign, 0.0, C_CGS * up / r],
            precession: raw.gyro.hi * sign,
            normal: self.normal,
        }
    }

    /// Event at radius `r >= r_peri` on the outbound or inbound leg.
    pub fn at_radius(&self, r: f64, outbound: bool) -> CameraEvent {
        assert!(r >= self.r_peri && r.is_finite(), "radius {r} cm is inside the periastron {} cm", self.r_peri);
        let s = Dd::diff(r, self.r_peri).sqrt();
        self.event(&self.outbound(s), if outbound { 1.0 } else { -1.0 })
    }

    /// Proper time from periastron out to radius `r`, s.
    pub fn proper_time_at_radius(&self, r: f64) -> f64 {
        self.at_radius(r, true).tau
    }

    /// Event at proper time `tau` seconds after periastron (negative: before).
    pub fn at_proper_time(&self, tau: f64) -> CameraEvent {
        assert!(tau.is_finite(), "proper time {tau}");
        let target = Dd::new(tau.abs()) * Dd::new(C_CGS) / Dd::new(self.rg);
        // tau(s), r = r_p + s^2, is increasing and convex, and
        // |dr/dtau|^2 <= c^2 (e2 + v_p) gives a start to the right of the root:
        // Newton then descends monotonically. A root beyond `FARTHEST` is refused by `outbound`.
        let bound = target * Dd::new(self.rg) * (self.e2 + self.vp).sqrt();
        let far = 0.9 * FARTHEST * self.r_peri;
        let mut s = if bound.hi < far { bound } else { Dd::new(far) }.sqrt();
        if tau == 0.0 {
            return self.event(&self.outbound(s), 1.0);
        }
        let sig = self.cubic.a.sqrt();
        let mut last = f64::INFINITY;
        for _ in 0..200 {
            let raw = self.outbound(s);
            // dtau/ds = 2 s/(r_g) sqrt(a)/sqrt(Q), in units of r_g
            let rq = (raw.dv * self.cofactor(raw.v)).sqrt();
            let slope = s.scale(2.0) * sig / (rq * Dd::new(self.rg));
            let step = (raw.tau - target) / slope;
            s = s - step;
            let rel = (step.hi / s.hi).abs();
            if rel < 1e-24 || (rel < 1e-18 && rel >= last) {
                let raw = self.outbound(s);
                let mut ev = self.event(&raw, tau.signum());
                ev.tau = tau;
                return ev;
            }
            last = rel;
        }
        panic!("proper time {tau} s not reached: s = {s:?}, last relative step {last:e}");
    }

    /// Unit three-velocities (axes W) far before and far after periastron.
    pub fn asymptotic_directions(&self) -> (V3, V3) {
        // v = 0 end of the outbound arc
        let one = Dd::new(1.0);
        let zero = Dd::new(0.0);
        let arc_v = self.cofactor(zero) / self.vp + one - self.vp;
        let phi = self.cubic.arc(arc_v, Some((self.kp / self.vp).sqrt()));
        let (s, c) = phi.sin_cos();
        let out = combine(c.hi, self.peri, s.hi, self.side, 0.0, self.normal);
        let inn = combine(-c.hi, self.peri, s.hi, self.side, 0.0, self.normal);
        (inn, out)
    }
}

impl CameraEvent {
    /// A static camera at radius `r` cm in direction `position` (gr.static-observer-four-velocity).
    pub fn static_at(star: &Star, r: f64, position: V3) -> CameraEvent {
        assert!(r > star.radius && r.is_finite(), "camera radius {r} cm is not outside the star {} cm", star.radius);
        let position = unit(position, "camera position");
        let helper = if position[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
        CameraEvent {
            tau: 0.0,
            t: 0.0,
            r,
            phi: 0.0,
            position,
            velocity: [0.0; 3],
            gamma: 1.0,
            u: [1.0 / (1.0 - star.rg / r).sqrt(), 0.0, 0.0, 0.0],
            precession: 0.0,
            normal: unit_orthogonal(helper, position, "normal"),
        }
    }

    /// The gyroscope frame `(w1, w3)` of theorem 7 rotated back by the
    /// precession: two unit vectors fixed to gyroscopes, given by components
    /// on the boosted static triad `(b_r, b_phi)` of the camera.
    pub fn gyro_axes(&self) -> [[f64; 2]; 2] {
        let phi_hat = cross(self.normal, self.position);
        let g = self.gamma;
        let ur = g * dot(self.velocity, self.position);
        let up = g * dot(self.velocity, phi_hat);
        let n = (1.0 + up * up).sqrt();
        // b_r = cos d w1 + sin d w3, b_phi = -sin d w1 + cos d w3
        let cd = (g - ur * ur / (1.0 + g)) / n;
        let sd = ur * up / ((1.0 + g) * n);
        let (sp, cp) = self.precession.sin_cos();
        // gyro axis G1 = cos Psi w1 - sin Psi w3, G2 = sin Psi w1 + cos Psi w3
        let on_b = |x1: f64, x3: f64| [x1 * cd + x3 * sd, -x1 * sd + x3 * cd];
        [on_b(cp, -sp), on_b(sp, cp)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// oracle/transport_oracle.py orbit: Hamiltonian geodesic plus parallel
    /// transport in 3-D, 55 digits.
    #[test]
    fn worldline_and_gyroscope_match_the_transport_oracle() {
        let mut worst = [0f64; 6];
        for l in include_str!("../tests/fixtures/orbit.txt").lines().filter(|l| !l.starts_with('#')) {
            let (a, b) = l.split_once('=').unwrap();
            let p = |s: &str| s.split_whitespace().map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>();
            let (a, w) = (p(a), p(b));
            let (vp, vinf, tau) = (a[0], a[1], a[2]);
            let o = Orbit::from_scales(1.0, vinf, 1.0 / vp, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
            let ev = o.at_proper_time(tau / C_CGS);
            // gyro that points along the static radial leg at periastron
            let ax = ev.gyro_axes()[0];
            // b_n = u_n e0 + n + u_n u/(1+gamma), static components
            let g = ev.gamma;
            let phi_hat = cross(ev.normal, ev.position);
            let u = scale(ev.velocity, g);
            let (ur, up) = (dot(u, ev.position), dot(u, phi_hat));
            let n = add(scale(ev.position, ax[0]), scale(phi_hat, ax[1]));
            let un = ax[0] * ur + ax[1] * up;
            let f = 1.0 - 1.0 / ev.r;
            let s = add(n, scale(u, un / (1.0 + g)));
            let (sr, sp) = (dot(s, ev.position), dot(s, phi_hat));
            let fx = add(scale(ev.position, f.sqrt() * sr), scale(phi_hat, sp));
            let got = [ev.r, ev.phi, ev.t * C_CGS, un / f.sqrt(), fx[0], fx[1]];
            for i in 0..6 {
                let sc = if i < 3 { w[i].abs() } else { 1.0 };
                let e = (got[i] - w[i]).abs() / sc;
                worst[i] = worst[i].max(e);
                assert!(e < if i < 3 { 2e-15 } else { 4e-15 }, "{l}: item {i} expected {} got {} err {e:e}", w[i], got[i]);
            }
        }
        println!("orbit vs transport oracle, max err r, phi, t (rel) {:.1e} {:.1e} {:.1e}; gyro F^t F^x F^y (abs) {:.1e} {:.1e} {:.1e}; tol 2e-15, 4e-15",
            worst[0], worst[1], worst[2], worst[3], worst[4], worst[5]);
    }

    #[test]
    fn proper_time_and_radius_are_inverse() {
        let star = Star::new(1.3271244e26 * 1.4, 1.2e6);
        for (vi, rp) in [(0.05, 1e7), (1e-3, 1e7), (0.9, 1.3e6), (3e-4, 5e7)] {
            let o = Orbit::new(&star, vi, rp, [0.3, 1.0, 0.0], [0.0, 0.1, 1.0]);
            for k in [1e-9, 1e-3, 0.7, 30.0, 1e5] {
                let r = rp * (1.0 + k);
                let ev = o.at_radius(r, true);
                let back = o.at_proper_time(ev.tau);
                let e = (back.r / r - 1.0).abs();
                assert!(e < 1e-15, "v {vi} r {r}: back {} err {e:e}", back.r);
                let inn = o.at_radius(r, false);
                assert!(inn.tau == -ev.tau && inn.t == -ev.t && inn.u[1] == -ev.u[1]);
            }
        }
    }

    #[test]
    fn far_orbit_is_a_newtonian_hyperbola_and_the_deflection_matches() {
        // small v: deflection of the velocity 2 asin(1/e), e = 1 + r_p v^2/(GM)
        let star = Star::new(1e10, 1e3);
        let (rp, vi) = (1e9, 1e-4);
        let o = Orbit::new(&star, vi, rp, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let (i, f) = o.asymptotic_directions();
        let ecc = 1.0 + rp * (vi * C_CGS).powi(2) / 1e10;
        let want = 2.0 * (1.0 / ecc).asin();
        let got = norm(cross(i, f)).asin();
        println!("hyperbola deflection: expected (Newton) {want:e} computed {got:e} rel err {:.1e} tol 1e-7", got / want - 1.0);
        assert!((got / want - 1.0).abs() < 1e-7);
    }
}

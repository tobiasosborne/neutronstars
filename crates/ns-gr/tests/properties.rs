//! Properties that hold for every ray, orbit and pixel: reversibility,
//! composition, conserved quantities, covariance. Random inputs over the whole
//! domain with shrinking (proptest).
use ns_gr::{camera::*, exact, exact::C_CGS, frame::*, orbit::*, star::Star, vec3::*};
use proptest::prelude::*;
use std::f64::consts::{FRAC_PI_2, PI};

mod common;
use common::angle;

const EPS: f64 = f64::EPSILON;

fn direction() -> impl Strategy<Value = V3> {
    (-1.0..1.0f64, 0.0..std::f64::consts::TAU).prop_map(|(z, p)| {
        let s = (1.0 - z * z).sqrt();
        [s * p.cos(), s * p.sin(), z]
    })
}
/// Log-uniform.
fn log(a: f64, b: f64) -> impl Strategy<Value = f64> {
    (a.ln()..b.ln()).prop_map(f64::exp)
}
/// Emission angles, half of them within 1e-6 of grazing.
fn alpha() -> impl Strategy<Value = f64> {
    prop_oneof![0.0..FRAC_PI_2, log(1e-9, 1.0).prop_map(|d| FRAC_PI_2 - d)]
}
/// `sin(local angle)/b` at radius `r` in units of `r_g`.
fn rise(r: f64) -> f64 {
    (1.0 - 1.0 / r).sqrt() / r
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 2000, failure_persistence: None, ..ProptestConfig::default() })]

    /// A ray cut at a middle radius: azimuth and light time add up. The local
    /// angle there follows from the conserved impact parameter.
    #[test]
    fn arcs_and_light_times_compose(r1 in log(1.51, 1e4), s in log(1e-6, 1e5), t in log(1e-6, 1e5), a in 0.0..1.5f64) {
        let (r2, r3) = (r1 * (1.0 + s), r1 * (1.0 + s) * (1.0 + t));
        let a2 = (a.sin() * rise(r2) / rise(r1)).asin();
        let whole = exact::deflection(1.0, r1, a, r3);
        let parts = exact::deflection(1.0, r1, a, r2) + exact::deflection(1.0, r2, a2, r3);
        // a2 carries the rounding of asin: 2 eps tan(a2), times the slope of the outer arc
        let slack = 4.0 * EPS * (1.0 + a2.tan() * (1.0 + exact::deflection_jacobian(1.0, r2, a2, r3)));
        prop_assert!((whole - parts).abs() <= 4.0 * EPS * whole + slack, "psi {whole} {parts}");
        let whole = exact::light_time(1.0, r1, a, r3);
        let parts = exact::light_time(1.0, r1, a, r2) + exact::light_time(1.0, r2, a2, r3);
        // c dt = b dpsi at fixed radii
        let b = a.sin() / rise(r1) / C_CGS;
        prop_assert!((whole - parts).abs() <= 8.0 * EPS * whole + b * slack, "t {whole} {parts}");
    }

    /// The way back: the emission angle recovered from the swept azimuth.
    #[test]
    fn the_map_can_be_run_backwards(r1 in log(1.51, 1e4), s in log(1e-6, 1e6), a in alpha()) {
        let r2 = r1 * (1.0 + s);
        let psi = exact::deflection(1.0, r1, a, r2);
        prop_assume!(psi > 0.0);
        let back = exact::emission_angle(1.0, r1, psi, r2);
        let slope = exact::deflection_jacobian(1.0, r1, a, r2);
        // psi is rounded once; the inverse divides by the slope
        prop_assert!((back - a).abs() <= 2.0 * EPS * a + 4.0 * EPS * psi / slope, "{a} -> {psi} -> {back}, slope {slope}");
    }

    /// Time reversal at the turning point: the two halves of a ray from infinity
    /// to infinity mirror each other, wherever the camera sits on it.
    #[test]
    fn rays_are_symmetric_about_the_turning_point(rt in log(1.52, 1e4), s in log(1e-4, 1e5)) {
        let r = rt * (1.0 + s);
        let sx = rise(r) / rise(rt);
        prop_assume!(sx < 1.0 - 1e-9);
        let xi = sx.asin();
        let half = exact::sweep_to_infinity(1.0, rt, FRAC_PI_2);
        let (near, far) = (exact::sweep_to_infinity(1.0, r, PI - xi), exact::sweep_to_infinity(1.0, r, xi));
        // rounding of sx moves the impact parameter. The sweep of the critical
        // ray diverges like -ln(b/b_c - 1), and b/b_c - 1 = (2/3)(r_t - 1.5)^2
        let react = xi.tan() + 1.5 / (rt - 1.5).powi(2);
        prop_assert!((near + far - 2.0 * half).abs() <= 16.0 * EPS * (half + react), "{near} + {far} != 2 x {half}");
    }

    /// Energy, angular momentum, norm of the four-velocity; mirror symmetry in time.
    #[test]
    fn orbits_conserve_energy_and_angular_momentum(
        v in log(1e-4, 0.95), rp in log(4.5, 1e4), k in log(1e-9, 1e5), n in direction(), p in direction(),
    ) {
        prop_assume!(dot(n, p).abs() < 0.999);
        let star = Star::new(0.5 * C_CGS * C_CGS, 2.0);
        let o = Orbit::new(&star, v, rp * star.r_g(), p, n);
        let peri = o.at_radius(o.r_peri(), true);
        let ev = o.at_radius(o.r_peri() * (1.0 + k), true);
        let back = o.at_radius(o.r_peri() * (1.0 + k), false);
        let f = 1.0 - star.r_g() / ev.r;
        let (e, l) = (f * ev.u[0], ev.r * ev.r * ev.u[3]);
        prop_assert!((e / o.energy() - 1.0).abs() < 4.0 * EPS, "E {e} {}", o.energy());
        prop_assert!((l / o.angular_momentum() - 1.0).abs() < 8.0 * EPS, "L {l} {}", o.angular_momentum());
        let speed = -f * ev.u[0].powi(2) + (ev.u[1].powi(2) / f + (ev.r * ev.u[3]).powi(2)) / C_CGS.powi(2);
        prop_assert!((speed + 1.0).abs() < 16.0 * EPS * ev.gamma.powi(2), "u.u = {speed}");
        // L as a vector: normal of the plane, r x gamma v
        let lv = scale(cross(ev.position, ev.velocity), ev.r * ev.gamma * C_CGS);
        // far out r x v is a small difference of products
        let slack = 4.0 * EPS * (l + ev.r * ev.gamma * norm(ev.velocity) * C_CGS);
        prop_assert!(norm(add(lv, scale(peri.normal, -l))) < slack);
        prop_assert!(back.tau == -ev.tau && back.t == -ev.t && back.phi == -ev.phi && back.precession == -ev.precession);
        prop_assert!(ev.t >= ev.tau && ev.tau > 0.0, "clocks {} {}", ev.t, ev.tau);
    }
}

/// A star, a camera and one sight line to it.
#[derive(Clone, Copy, Debug)]
struct Shot {
    comp: f64,
    spin: f64,
    axis: V3,
    meridian: V3,
    height: f64,
    pos: V3,
    vel: V3,
    t: f64,
    legs: [V3; 2],
    aim: (f64, f64),
}
fn shot() -> impl Strategy<Value = Shot> {
    (
        (log(1.61, 40.0), 0.0..0.5f64, direction(), direction()),
        (log(1e-4, 1e4), direction(), direction(), 0.0..0.9f64, -1.0..1.0f64),
        (direction(), direction(), 0.0..0.999f64, 0.0..std::f64::consts::TAU),
    )
        .prop_filter("degenerate axes", |((_, _, a, m), _, (r, u, _, _))| dot(*a, *m).abs() < 0.99 && dot(*r, *u).abs() < 0.99)
        .prop_map(|((comp, spin, axis, meridian), (height, pos, v, beta, t), (r, u, a, p))| Shot {
            comp, spin, axis, meridian, height, pos, vel: scale(v, beta), t: t * 1e-2, legs: [r, u], aim: (a, p),
        })
}
impl Shot {
    fn star(&self, size: f64) -> Star {
        let radius = 1.2e6 * size;
        let s = Star::new(0.5 * C_CGS * C_CGS * radius / self.comp, radius);
        s.with_spin(self.axis, self.meridian, self.spin * C_CGS / radius / s.one_plus_z())
    }
    fn camera(&self, size: f64) -> Camera {
        let star = self.star(size);
        let mut ev = CameraEvent::static_at(&star, star.radius() * (1.0 + self.height), self.pos);
        ev.velocity = self.vel;
        ev.gamma = 1.0 / (1.0 - dot(self.vel, self.vel)).sqrt();
        ev.t = self.t * size;
        Camera::from_event(&star, ev, self.legs[0], self.legs[1], Projection::Equidistant { f_px: 100.0 }, 2, 2)
    }
    /// Sight line at `aim.0` of the way to the limb.
    fn sight(&self) -> V3 {
        let star = self.star(1.0);
        let r = star.radius() * (1.0 + self.height);
        let kappa = star.b_max() * (1.0 - star.r_g() / r).sqrt() / r;
        let pos = unit(self.pos, "p");
        let k = if pos[0].abs() < 0.7 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let t1 = unit(cross(pos, k), "t");
        let s = kappa * self.aim.0;
        let t = combine(self.aim.1.cos(), t1, self.aim.1.sin(), cross(pos, t1), 0.0, pos);
        self.camera(1.0).sight_of_static(combine(-(1.0 - s * s).sqrt(), pos, s, t, 0.0, pos)).0
    }
    fn turned(&self, q: &[V3; 3]) -> Shot {
        let r = |v: V3| [dot(q[0], v), dot(q[1], v), dot(q[2], v)];
        Shot { axis: r(self.axis), meridian: r(self.meridian), pos: r(self.pos), vel: r(self.vel), legs: self.legs.map(r), ..*self }
    }
}
struct Px {
    dir: V3,
    k: V3,
    g: f64,
    cos_em: f64,
    delay: f64,
    pol: [f64; 2],
}
fn trace(s: &Shot, size: f64, n: V3) -> (Px, Certificate) {
    let (star, cam) = (s.star(size), s.camera(size));
    let f = Frame::new(&star, &cam);
    let mut out = Run::default();
    f.trace_sights(&[n], &mut out);
    assert!(out.hit[0] != 0, "missed the star");
    let at = |v: &[[f64; RUN]; 3]| [v[0][0], v[1][0], v[2][0]];
    let p = Px { dir: at(&out.dir), k: at(&out.k_body), g: out.g[0], cos_em: out.cos_em[0], delay: out.delay[0], pol: [out.pol[0][0], out.pol[1][0]] };
    (p, f.certificate())
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 48, failure_persistence: None, ..ProptestConfig::default() })]

    /// What the kernel says about the photon at the surface and what the camera
    /// saw have one energy at infinity and one angular momentum vector.
    #[test]
    fn photons_conserve_energy_and_angular_momentum(s in shot()) {
        let star = s.star(1.0);
        let cam = s.camera(1.0);
        let n = s.sight();
        let (p, c) = trace(&s, 1.0, n);
        let ev = cam.event();
        // camera end, per unit camera energy: static energy and direction of the light
        let legs = [unit(s.legs[0], "r"), unit_orthogonal(s.legs[1], unit(s.legs[0], "r"), "u")];
        let w = combine(n[0], legs[0], n[1], legs[1], n[2], cross(legs[1], legs[0]));
        let u = scale(ev.velocity, ev.gamma);
        let e_c = ev.gamma - dot(u, w);
        let q_c = scale(add(w, scale(u, dot(u, w) / (1.0 + ev.gamma) - 1.0)), -1.0);
        let fc = (1.0 - star.r_g() / ev.r).sqrt();
        // surface end, per unit camera energy: the co-rotating photon has energy 1/g
        let phase = star.omega() * (ev.t - p.delay);
        let axis = unit(s.axis, "axis");
        let m = unit_orthogonal(s.meridian, axis, "meridian");
        let m2 = cross(axis, m);
        let (sp, cp) = phase.sin_cos();
        let (bx, by) = (combine(cp, m, sp, m2, 0.0, m), combine(-sp, m, cp, m2, 0.0, m));
        let to_w = |v: V3| combine(v[0], bx, v[1], by, v[2], axis);
        let (nw, kw) = (to_w(p.dir), to_w(p.k));
        let beta = scale(cross(axis, nw), star.omega() * star.radius() / C_CGS * star.one_plus_z());
        let gs = 1.0 / (1.0 - dot(beta, beta)).sqrt();
        let us = scale(beta, gs);
        let e_s = gs + dot(us, kw);
        let q_s = add(kw, scale(us, 1.0 + dot(us, kw) / (1.0 + gs)));
        let fs = 1.0 / star.one_plus_z();
        let (en_c, en_s) = (e_c * fc, e_s * fs / p.g);
        let own = 64.0 * EPS * ev.gamma.powi(2); // the arithmetic of this test
        prop_assert!((en_c / en_s - 1.0).abs() <= c.g_rel + c.direction + 40.0 * c.shift_star + own, "E {en_c} {en_s}");
        let l_c = scale(cross(unit(ev.position, "p"), q_c), ev.r);
        let l_s = scale(cross(nw, q_s), star.radius() / p.g);
        // phase = omega x time of up to 1e-2 s is rounded to 2^-53 of itself
        let d = norm(add(l_c, scale(l_s, -1.0))) / (star.b_max() * en_c);
        prop_assert!(d <= 4.0 * c.direction + 2.0 * c.g_rel + 4.0 * c.shift_star / kappa_of(&star, ev.r) + own + 4.0 * EPS * phase.abs(), "L differs by {d:e} b_max, certificate {c:?}");
    }

    /// Nothing depends on the choice of the axes W, nor on the unit of length.
    #[test]
    fn pixels_are_covariant(s in shot(), a in direction(), b in direction(), size in log(1e-3, 1e3)) {
        prop_assume!(dot(a, b).abs() < 0.99);
        let q1 = unit_orthogonal(b, a, "b");
        let q = [a, q1, cross(a, q1)];
        let n = s.sight();
        let (p, c) = trace(&s, 1.0, n);
        let (r, cr) = trace(&s.turned(&q), 1.0, n);
        let (z, cz) = trace(&s, size, n);
        // slope of the map: the shift of the sight line in units of the limb over cos(alpha)
        let ca = (1.0 - s.aim.0.powi(2)).sqrt();
        let star = s.star(1.0);
        let k = kappa_of(&star, star.radius() * (1.0 + s.height));
        for (what, x, cx, size) in [("turned", r, cr, 1.0), ("scaled", z, cz, size)] {
            let shift = (c.shift_star + cx.shift_star + 32.0 * EPS / (1.0 - norm(s.vel))) / k;
            let dir = c.direction + cx.direction + 60.0 * shift / ca + 1e-14;
            prop_assert!(angle(p.dir, x.dir) <= dir, "{what}: dir {:e} > {dir:e}", angle(p.dir, x.dir));
            prop_assert!(angle(p.k, x.k) <= dir, "{what}: k {:e} > {dir:e}", angle(p.k, x.k));
            prop_assert!((p.cos_em - x.cos_em).abs() <= dir, "{what}: cos_em");
            prop_assert!((p.g / x.g - 1.0).abs() <= dir, "{what}: g {} {}", p.g, x.g);
            prop_assert!((p.delay / x.delay * size - 1.0).abs() <= dir, "{what}: delay {} {}", p.delay, x.delay);
            let sa = (1.0 - p.cos_em.powi(2)).sqrt() * (1.0 - n[0] * n[0]).sqrt();
            let d = (p.pol[0] - x.pol[0]).hypot(p.pol[1] - x.pol[1]) * sa;
            prop_assert!(d <= 4.0 * dir, "{what}: pol {d:e}");
        }
    }
}
fn kappa_of(star: &Star, r: f64) -> f64 {
    star.b_max() * (1.0 - star.r_g() / r).sqrt() / r
}

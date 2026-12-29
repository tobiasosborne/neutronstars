//! Exact kernels at CGS boundaries. Internally double-double, so the `f64`
//! results are correct to a few units in the last place over the whole domain
//! `R > 1.5 r_g`, `r_out > r_in`, `0 <= alpha <= pi/2`.
use crate::kernel::Cubic;
use crate::real::{Cx, Dd, Dual, Real};

/// Speed of light, cm/s, exact by definition of the SI (const.speed-of-light).
pub const C_CGS: f64 = 2.997_924_58e10;

/// The two ends of a ray that leaves radius `1/vr` outward and reaches `1/vc`,
/// in units of `r_g`; `dv = vr - vc` is passed separately to keep it accurate
/// for neighbouring radii.
#[derive(Copy, Clone, Debug)]
pub struct Ends<T> {
    pub vr: T,
    pub vc: T,
    pub dv: T,
}

impl Ends<Dd> {
    /// Radii in any common unit with `r_g`.
    pub fn new(rg: f64, r_in: f64, r_out: f64) -> Self {
        assert!(
            rg > 0.0 && r_in > 1.5 * rg && r_out > r_in && r_in.is_finite(),
            "exact ray domain is r_g > 0, r_in > 1.5 r_g, r_out > r_in: r_g = {rg}, r_in = {r_in}, r_out = {r_out}"
        );
        let vr = Dd::new(rg) / Dd::new(r_in);
        if r_out.is_infinite() {
            return Ends { vr, vc: Dd::new(0.0), dv: vr };
        }
        let vc = Dd::new(rg) / Dd::new(r_out);
        let dv = vr * (Dd::diff(r_out, r_in) / Dd::new(r_out));
        Ends { vr, vc, dv }
    }
}

impl<T: Real> Ends<T> {
    pub fn map<U: Real>(&self, f: impl Fn(T) -> U) -> Ends<U> {
        Ends { vr: f(self.vr), vc: f(self.vc), dv: f(self.dv) }
    }
    /// `sqrt(q(v))`, `q = v^2 (1 - v)`: `sin(local angle) = beta sqrt(q)`
    /// (gr.emission-angle-impact-parameter, gr.observer-sky-angle).
    pub fn rtq(v: T) -> T {
        v * (T::of(1.0) - v).sqrt()
    }
    /// `1 - (b_cam-limb ratio)^2 = (q_r - q_c)/q_r`, positive terms only.
    pub fn one_minus_kappa2(&self) -> T {
        let (r, c) = (self.vr, self.vc);
        (self.dv / r) * ((r + c - (r.sq() + r * c + c.sq())) / r) / (T::of(1.0) - r)
    }
    /// Cosine of the ray's angle to the outward radial at the outer end.
    pub fn cos_out(&self, sa: T, ca: T) -> T {
        (ca.sq() + sa.sq() * self.one_minus_kappa2()).sqrt()
    }
}

/// Swept azimuth of a ray without turning point (gr.bending-integral-finite-radius).
/// Theorem 1 of DERIVATION.md: the arc coordinate is
/// `V = ((cos a + cos x)/(beta dv))^2 + 1 - vr - vc`.
pub fn psi<T: Real>(e: &Ends<T>, sa: T, ca: T) -> T {
    let beta = sa / Ends::rtq(e.vr);
    if beta.val() < 1e-17 {
        return beta * e.dv; // relative correction beta^2/6
    }
    let v = arc_coordinate(e, beta, ca, e.cos_out(sa, ca));
    Cubic::null(T::of(1.0) / beta.sq()).arc(v, None)
}

fn arc_coordinate<T: Real>(e: &Ends<T>, beta: T, ca: T, cx: T) -> T {
    ((ca + cx) / (beta * e.dv)).sq() + T::of(1.0) - e.vr - e.vc
}

/// Swept azimuth from radius `1/vc` to infinity for a sight line at angle `xi`
/// from the inward radial, through the turning point when `cx > 0`.
/// Theorem 2: `V = 2 (1 - vc)/(1 + cos xi)`.
pub fn sweep<T: Real>(vc: T, sx: T, cx: T) -> T {
    let one = T::of(1.0);
    let beta = sx / Ends::rtq(vc);
    if cx.val() < 0.0 {
        if beta.val() < 1e-17 {
            return beta * vc;
        }
        // 1/(1 + cos) = (1 - cos)/sin^2
        let v = (one - vc).scale(2.0) * (one - cx) / sx.sq();
        return Cubic::null(one / beta.sq()).arc(v, None);
    }
    let v = (one - vc).scale(2.0) / (one + cx);
    let q = Cubic::null_outer_root(one / beta.sq());
    // -dV/dh = sqrt(1-vc)/sin(xi) (2 (1-vc) tan^2(xi/2) - vc), signed
    let t2 = (one - cx) / (one + cx);
    let t2 = if cx.val() > 0.5 { sx.sq() / (one + cx).sq() } else { t2 };
    let m = (one - vc).sqrt() / sx * ((one - vc) * t2.scale(2.0) - vc);
    let yz = (v + q.r - one) * v + (q.r - one) * q.r;
    q.arc(v, Some(m / yz.sqrt()))
}

/// `c t / r_g` of the radial ray: `r_c - r + ln((r_c - 1)/(r - 1))`.
pub fn radial_time_rg<T: Real>(e: &Ends<T>) -> T {
    let one = T::of(1.0);
    assert!(e.vc.val() > 0.0, "light travel time to infinity is infinite");
    e.dv / (e.vr * e.vc) + (e.vr * (one - e.vc) / (e.vc * (one - e.vr))).ln()
}
/// `c t / r_g` of a ray after the radial one between the same radii
/// (gr.null-geodesic-components, dt/dphi). Theorem 3: one third-kind integral
/// with its pole at `v = 1`, outside the arc. No term grows with the distance
/// of the camera, which may be at infinity.
pub fn late_rg<T: Real>(e: &Ends<T>, sa: T, ca: T) -> T {
    let one = T::of(1.0);
    let beta = sa / Ends::rtq(e.vr);
    if beta.val() < 1e-17 {
        return T::of(0.0); // of order beta^2
    }
    let cx = e.cos_out(sa, ca);
    // (1 - cos a)/v_R - (1 - cos x)/v_c, the second with 1 - cos x = sin^2 x/(1 + cos x)
    // and sin x = beta sqrt(q(v_c)); 1 - cos a likewise unless a is large
    let short = if ca.val() > 0.5 { sa.sq() / (one + ca) } else { one - ca };
    let geometric = short / e.vr - beta.sq() * e.vc * (one - e.vc) / (one + cx);
    let r = (one - e.vr) / (one - e.vc);
    let log = ((one + cx) / (one + ca) * r * r.sqrt()).ln();
    let q = Cubic::null(one / beta.sq());
    let v = arc_coordinate(e, beta, ca, cx);
    let ib = one / beta;
    let (_, iv, [j]) = q.arc_integrals(e.vr, -(ca * ib), e.vc, v, None, [(Cx::real(one), ib)]);
    geometric + log + (beta * iv).scale(0.5) - (ib * j.re).scale(1.5)
}
/// `c t / r_g` of a ray without turning point.
pub fn light_time_rg<T: Real>(e: &Ends<T>, sa: T, ca: T) -> T {
    radial_time_rg(e) + late_rg(e, sa, ca)
}

fn check_alpha(alpha: f64) {
    assert!((0.0..=std::f64::consts::FRAC_PI_2).contains(&alpha), "emission angle {alpha} outside [0, pi/2]");
}

/// Swept azimuth from `r_in` (local angle `alpha` from the outward radial) to
/// `r_out >= r_in`; `r_out` may be infinite.
pub fn deflection(rg: f64, r_in: f64, alpha: f64, r_out: f64) -> f64 {
    check_alpha(alpha);
    let e = Ends::new(rg, r_in, r_out);
    let (s, c) = Dd::new(alpha).sin_cos();
    psi(&e, s, c).hi
}

/// `d psi / d alpha` at fixed radii.
pub fn deflection_jacobian(rg: f64, r_in: f64, alpha: f64, r_out: f64) -> f64 {
    check_alpha(alpha);
    let e = Ends::new(rg, r_in, r_out);
    psi_and_slope(&e, Dd::new(alpha)).1.hi
}

/// `(psi, dpsi/dalpha)`.
pub fn psi_and_slope<T: Real>(e: &Ends<T>, alpha: T) -> (T, T) {
    let (s, c) = Dual::var(alpha).sin_cos();
    let p = psi(&e.map(Dual::cst), s, c);
    (p.v, p.d)
}

/// Inverse of [`deflection`]: the emission angle that sweeps `psi_target`.
/// Panics when the point is hidden, i.e. `psi_target` exceeds the grazing value.
pub fn emission_angle(rg: f64, r_in: f64, psi_target: f64, r_out: f64) -> f64 {
    let e = Ends::new(rg, r_in, r_out);
    emission_angle_dd(&e, Dd::new(psi_target)).hi
}

pub fn emission_angle_dd(e: &Ends<Dd>, target: Dd) -> Dd {
    assert!(target.hi >= 0.0, "swept angle {} is negative", target.hi);
    if target.hi == 0.0 {
        return Dd::new(0.0);
    }
    let half_pi = Dd::PI.scale(0.5);
    let top = psi(e, Dd::new(1.0), Dd::new(0.0));
    let excess = (target - top).hi;
    assert!(
        excess <= 1e-15 * top.hi,
        "swept angle {} exceeds the grazing value {} for 1/v = {}, {}",
        target.hi, top.hi, 1.0 / e.vr.hi, 1.0 / e.vc.hi
    );
    // bracketed Newton in f64, then two steps in double-double
    let ef = e.map(|x| x.hi);
    let (mut lo, mut hi) = (0.0, half_pi.hi);
    let mut a = half_pi.hi * (target.hi / top.hi).min(1.0);
    for _ in 0..60 {
        let (p, d) = psi_and_slope(&ef, a);
        if p > target.hi { hi = a } else { lo = a }
        let mut n = a - (p - target.hi) / d;
        if !(n > lo && n < hi) {
            n = 0.5 * (lo + hi);
        }
        let step = (n - a).abs();
        a = n;
        if step < 1e-13 * a {
            break;
        }
    }
    let mut x = Dd::new(a);
    for _ in 0..3 {
        let (p, d) = psi_and_slope(e, x);
        x = x - (p - target) / d;
        if (x - half_pi).hi > 0.0 {
            x = half_pi;
        }
    }
    x
}

/// Azimuth from a camera at `r` to infinity; `xi` in (0, pi) is the angle of
/// the sight line from the inward radial. The ray must not be captured:
/// for `xi < pi/2` its impact parameter must exceed the critical one.
pub fn sweep_to_infinity(rg: f64, r: f64, xi: f64) -> f64 {
    assert!(rg > 0.0 && r > 1.5 * rg && r.is_finite(), "camera radius {r} must exceed 1.5 r_g = {}", 1.5 * rg);
    assert!((0.0..=std::f64::consts::PI).contains(&xi), "sight angle {xi} outside [0, pi]");
    let vc = Dd::new(rg) / Dd::new(r);
    let (s, c) = Dd::new(xi).sin_cos();
    sweep(vc, s, c).hi
}

/// Schwarzschild coordinate light time in seconds.
pub fn light_time(rg: f64, r_in: f64, alpha: f64, r_out: f64) -> f64 {
    check_alpha(alpha);
    let e = Ends::new(rg, r_in, r_out);
    let (s, c) = Dd::new(alpha).sin_cos();
    (light_time_rg(&e, s, c) * Dd::new(rg) / Dd::new(C_CGS)).hi
}

/// Entry points in the dimensionless variables of the oracle
/// (`v = r_g/R`, `rc = r_cam/r_g`); used by tests and the case generator.
#[doc(hidden)]
pub fn ends_v(vr: f64, rc: f64) -> Ends<Dd> {
    let vr = Dd::new(vr);
    if rc.is_infinite() {
        return Ends { vr, vc: Dd::new(0.0), dv: vr };
    }
    let vc = Dd::new(1.0) / Dd::new(rc);
    Ends { vr, vc, dv: vr - vc }
}
#[doc(hidden)]
pub fn psi_v(vr: f64, rc: f64, alpha: f64) -> f64 {
    let (s, c) = Dd::new(alpha).sin_cos();
    psi(&ends_v(vr, rc), s, c).hi
}
#[doc(hidden)]
pub fn time_v(vr: f64, rc: f64, alpha: f64) -> f64 {
    let (s, c) = Dd::new(alpha).sin_cos();
    light_time_rg(&ends_v(vr, rc), s, c).hi
}
#[doc(hidden)]
pub fn sweep_v(vc: f64, xi: f64) -> f64 {
    let (s, c) = Dd::new(xi).sin_cos();
    sweep(Dd::new(vc), s, c).hi
}

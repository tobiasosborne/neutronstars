//! Exact null and timelike arcs of Schwarzschild in closed form.
//!
//! Every orbit obeys `(dv/dphi)^2 = Q(v) = v^3 - v^2 + a v + c` with
//! `v = r_g / r` (gr.orbit-equation-u for a = 0; gr.timelike-radial-equation-
//! schwarzschild for a = 1/l^2). `v - 1/3 = 4 P(phi)` with P the Weierstrass
//! function, so an arc of azimuth `h` is fixed by one number, the *arc
//! coordinate* `V(h) = 1/3 + 4 P(h)`, which the addition theorem gives as an
//! algebraic function of the two ends (DERIVATION.md, theorems 1 and 2).
//! `h` follows from `V` by halving the argument until the series at the pole
//! converges. The same halving carries the second- and third-kind integrals.

use crate::real::{Cx, Real};

/// `Q(v) = v^3 - v^2 + a v + c` with one known real root `r`.
#[derive(Copy, Clone, Debug)]
pub struct Cubic<T> {
    pub a: T,
    pub c: T,
    pub r: T,
    /// `>= max(|1/3 - a|^(1/2), |2/27 - a/3 - c|^(1/3))`: the variable of the
    /// pole series at arc coordinate `v` is at most `size/(v - 1/3)`.
    size: f64,
}

/// Number of coefficients of the pole series.
const NC: usize = 11;

impl<T: Real> Cubic<T> {
    /// Null cubic with `c = 1/beta^2`, `beta = b / r_g`, and its real root
    /// `r = -y`, `y^2 (1 + y) = c`.
    pub fn null(c: T) -> Self {
        let y = negative_root(c);
        Cubic { a: T::of(0.0), c, r: -y, size: null_size(y.val()) }
    }

    /// For `beta > 3 sqrt(3)/2`: the same cubic referred to its largest root.
    /// `v1 v2 = y(1+y)`, `v1 + v2 = 1 + y`.
    pub fn null_outer_root(c: T) -> Self {
        let y = negative_root(c);
        let one = T::of(1.0);
        let disc = (one + y) * (one - y.scale(3.0));
        assert!(disc.val() >= 0.0, "no turning point: 1/beta^2 = {} exceeds 4/27", c.val());
        let v1 = (one + y + disc.sqrt()).scale(0.5);
        Cubic { a: T::of(0.0), c, r: v1, size: null_size(y.val()) }
    }

    /// Any cubic with one known root.
    pub fn new(a: T, c: T, r: T) -> Self {
        let a3 = 2.0 / 27.0 - a.val() / 3.0 - c.val();
        Cubic { a, c, r, size: (1.0 / 3.0 - a.val()).abs().sqrt().max(a3.abs().cbrt()) }
    }

    pub fn eval(&self, v: T) -> T {
        ((v - T::of(1.0)) * v + self.a) * v + self.c
    }

    /// Coefficients of `(1 - a2/w^2 - a3/w^3)^(-1/2)` in powers of `1/w`.
    fn pole_series(&self) -> [T; NC] {
        let a2 = T::of(1.0) / T::of(3.0) - self.a;
        let a3 = T::of(2.0) / T::of(27.0) - self.a / T::of(3.0) - self.c;
        let mut c = [T::of(0.0); NC];
        c[0] = T::of(1.0);
        for k in 2..NC {
            let mut s = a2 * c[k - 2].scale(k as f64 - 1.0);
            if k >= 3 {
                s = s + a3 * c[k - 3].scale(k as f64 - 1.5);
            }
            c[k] = s.over(k as f64);
        }
        c
    }

    /// One halving: arc coordinate of `h` to that of `h/2`.
    /// Returns `(V(h/2), S, sqrt(Q(V(h/2))))` with `S` the sum of the three
    /// roots. `rx` is `sqrt(V - r)` with its sign (negative past the half period).
    #[inline]
    fn halve(&self, v: T, rx: T) -> (T, T, T) {
        let one = T::of(1.0);
        let r = self.r;
        // (V - v2)(V - v3) and (V - v2) + (V - v3)
        let yz = (v + r - one) * v + (r - one) * r + self.a;
        let ryz = yz.sqrt();
        let sum = (v.scale(2.0) + r - one + ryz.scale(2.0)).sqrt();
        let v1 = v + rx * sum + ryz;
        // sqrt(Q(V1)) = (rx + ry)(ry + rz)(rz + rx)
        let q1 = sum * (rx.sq() + rx * sum + ryz);
        (v1, rx + sum, q1)
    }

    /// Azimuth `h` of the arc with arc coordinate `v`.
    /// `rx`: signed `sqrt(v - r)`, or `None` when `h` is below the half period.
    pub fn arc(&self, v: T, rx: Option<T>) -> T {
        let c = self.pole_series();
        let (mut v, mut scale) = (v, 1.0);
        let mut rx = rx.unwrap_or_else(|| (v - self.r).sqrt());
        let big = self.size / T::SERIES;
        while (v.val() - 1.0 / 3.0).abs() < big || rx.val() < 0.0 {
            v = self.halve(v, rx).0;
            rx = (v - self.r).sqrt();
            scale *= 2.0;
            assert!(scale < 1e30, "arc halving diverged at v = {v:?} for {self:?}");
        }
        self.pole_arc(v, &c).scale(scale)
    }

    fn pole_arc(&self, v: T, c: &[T; NC]) -> T {
        // h = sum c_k w^(-k-1/2) / (k + 1/2)
        let w = v - T::of(1.0) / T::of(3.0);
        let x = T::of(1.0) / w;
        let mut s = T::of(0.0);
        for k in (0..NC).rev() {
            s = s * x + c[k].over(k as f64 + 0.5);
        }
        s * x.sqrt()
    }

    /// Integrals along an arc that starts at `va` with derivative `dva = dv/dphi`,
    /// ends at `vb`, and has arc coordinate `v` (arc shorter than the half period, or signed `rx`).
    /// Returns `(h, I_v, [J_k])`: azimuth, `int v dphi`, and
    /// `int dphi / (v - pole)` for each pole `(v0, q0)`, `q0^2 = Q(v0) > 0`.
    pub fn arc_integrals<const N: usize>(
        &self,
        va: T,
        dva: T,
        vb: T,
        v: T,
        rx: Option<T>,
        poles: [(Cx<T>, T); N],
    ) -> (T, T, [Cx<T>; N]) {
        let c = self.pole_series();
        // cut the arc in 2^k equal angles, each with arc coordinate >= CUT, so
        // that no segment integral sees a pole of its own arc coordinate
        const CUT: f64 = 6.0;
        let mut rx = rx.unwrap_or_else(|| (v - self.r).sqrt());
        let (mut vs, mut k) = (v, 0u32);
        while vs.val() < CUT || rx.val() < 0.0 {
            vs = self.halve(vs, rx).0;
            rx = (vs - self.r).sqrt();
            k += 1;
            assert!(k < 24, "arc of {self:?} from {va:?} is too close to the photon sphere");
        }
        let dvs = -self.eval(vs).sqrt();
        // integrals from the pole for one segment, by halving
        let mut lv = Vec::with_capacity(24);
        let (mut u, mut m) = (vs, 0i32);
        let far = poles.iter().map(|p| p.0.norm2().val().sqrt()).fold(0.0, f64::max) / T::SERIES;
        let big = self.size / T::SERIES;
        while (u.val() - 1.0 / 3.0).abs() < big || u.val() < far {
            let (u1, s, q1) = self.halve(u, (u - self.r).sqrt());
            lv.push((u1, s, q1));
            u = u1;
            m += 1;
            assert!(m < 60, "segment halving diverged for {self:?}");
        }
        let third = T::of(1.0) / T::of(3.0);
        let w = u - third;
        let x = T::of(1.0) / w;
        let rtx = x.sqrt();
        let mut h = self.pole_arc(u, &c);
        // 4 zeta(h) = 2 w^(1/2) - sum_{k>=2} c_k w^(1/2-k)/(k-1/2)
        let mut z = T::of(0.0);
        for k in (2..NC).rev() {
            z = z * x + c[k].over(k as f64 - 0.5);
        }
        let ztail = z * x.sq() * w.sqrt();
        let mut z4 = w.sqrt().scale(2.0) - ztail;
        // J0 = int_w^inf dw w^(-5/2) (1 - d/w)^(-1) (1 - a2/w^2 - a3/w^3)^(-1/2)
        let mut j0 = poles.map(|(p, _)| {
            let d = p - Cx::real(third);
            let mut e = [Cx::real(T::of(0.0)); NC];
            e[0] = Cx::real(T::of(1.0));
            for k in 1..NC {
                e[k] = e[k - 1] * d + Cx::real(c[k]);
            }
            let mut s = Cx::real(T::of(0.0));
            for k in (0..NC).rev() {
                s = s.mul_real(x) + e[k].mul_real(T::of(1.0).over(k as f64 + 1.5));
            }
            s.mul_real(rtx * x)
        });
        for &(u1, s, q1) in lv.iter().rev() {
            h = h.scale(2.0);
            z4 = z4.scale(2.0) - s.scale(2.0);
            for (j, (p, q0)) in j0.iter_mut().zip(poles.iter()) {
                let den = (Cx::real(u1) - *p).mul_real(s) - Cx::real(q1);
                let t = (Cx::real(*q0) / den).atanh().mul_real(T::of(2.0) / *q0);
                *j = j.mul_real(T::of(2.0)) + t;
            }
        }
        // walk the segments
        let (mut vi, mut di) = (va, dva);
        let mut iv = T::of(0.0);
        let mut ij = [Cx::real(T::of(0.0)); N];
        for _ in 0..(1u64 << k) {
            let dv = vs - vi;
            let slope = (dvs - di) / dv;
            let vn = slope.sq() + T::of(1.0) - vi - vs;
            iv = iv + h * third
                + if lv.is_empty() {
                    // -2 slope = 2 sqrt(V + vi + vn - 1): the poles 2 sqrt(V)
                    // of the two terms cancel analytically on a short arc
                    let vn = if k == 0 { vb } else { vn };
                    let e = vi + vn;
                    let rt = (vs + e - T::of(1.0)).sqrt() + w.sqrt();
                    (e - third.scale(2.0)).scale(2.0) / rt + ztail
                } else {
                    -(z4 + slope.scale(2.0))
                };
            for ((acc, j), (p, q0)) in ij.iter_mut().zip(j0.iter()).zip(poles.iter()) {
                let vp = Cx::real(vi) - *p;
                // artanh(Y/X), Y = q0 dv/(vi - p), X = dvs - di - di dv/(vi - p)
                let den = vp.mul_real(dvs - di) - Cx::real(di * dv);
                let t = (Cx::real(*q0 * dv) / den).atanh().mul_real(T::of(2.0) / *q0);
                *acc = *acc + *j - t;
            }
            // addition theorem: next point
            let dn = -(di + slope * (vn - vi));
            vi = vn;
            di = dn;
        }
        (h.scale((1u64 << k) as f64), iv, ij)
    }
}

/// `|2/27 - c| <= max(2/27, c)` and `c = y^2 (1 + y) <= (y + 1/3)^3`; the
/// first is below `3^(-3/2)`.
fn null_size(y: f64) -> f64 {
    (y + 1.0 / 3.0).max(0.577_350_269_189_625_8)
}

/// `y > 0` with `y^2 (1 + y) = c`, by Newton (convex: monotone after the first step).
pub fn negative_root<T: Real>(c: T) -> T {
    let cv = c.val();
    assert!(cv >= 0.0 && cv.is_finite(), "1/beta^2 = {cv} out of range");
    if cv < 1e-64 {
        // flat space: y = sqrt(c) < 1e-32 is below the working precision of
        // every sum it enters, and the cubic degenerates to v^2 (v - 1)
        return T::of(0.0);
    }
    let s = cv.sqrt();
    let mut yv = if cv < 8.0 { s / (1.0 + s).sqrt() } else { cv.cbrt() };
    for _ in 0..40 {
        let f = yv * yv * (1.0 + yv) - cv;
        let s = f / (yv * (2.0 + 3.0 * yv));
        yv -= s;
        if s.abs() <= 1e-15 * yv {
            break;
        }
    }
    // two steps in the working type also carry derivatives through
    let mut y = T::of(yv);
    for _ in 0..T::POLISH {
        let one = T::of(1.0);
        y = y - (y.sq() * (one + y) - c) / (y * (y.scale(3.0) + T::of(2.0)));
    }
    y
}

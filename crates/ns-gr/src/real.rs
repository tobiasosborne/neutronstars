//! Scalar types for the exact kernels: `f64`, double-double [`Dd`], forward
//! derivative [`Dual`] and complex [`Cx`]. All arithmetic here is ours.
//!
//! `Dd` follows the error-free transformations of Dekker and Knuth: a value is
//! an unevaluated sum `hi + lo` with `|lo| <= ulp(hi)/2`, about 32 digits.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// The operations the closed forms need.
pub trait Real:
    Copy
    + std::fmt::Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// Below this size of the expansion variable the series of the kernels
    /// (nine orders) are exact to rounding.
    const SERIES: f64;
    /// Newton steps in this type after convergence in `f64`.
    const POLISH: u32;
    fn of(x: f64) -> Self;
    /// Leading value, for branching and Newton stopping rules only.
    fn val(self) -> f64;
    fn sqrt(self) -> Self;
    fn sin_cos(self) -> (Self, Self);
    fn atan2(self, x: Self) -> Self;
    fn ln(self) -> Self;
    fn pi() -> Self;
    fn sq(self) -> Self {
        self * self
    }
    fn scale(self, k: f64) -> Self {
        self * Self::of(k)
    }
    /// `self/n` for a small number `n`.
    fn over(self, n: f64) -> Self {
        self / Self::of(n)
    }
    /// `artanh(self) `, accurate for small arguments.
    fn atanh(self) -> Self {
        if self.val().abs() < 0.05 {
            // z + z^3/3 + z^5/5 + ... ; 0.05^26/27 < 1e-35
            let z2 = self.sq();
            let mut s = Self::of(0.0);
            let mut k = 25.0;
            while k > 0.0 {
                s = s * z2 + Self::of(1.0) / Self::of(k);
                k -= 2.0;
            }
            s * self
        } else {
            let one = Self::of(1.0);
            ((one + self) / (one - self)).ln().scale(0.5)
        }
    }
}

impl Real for f64 {
    const SERIES: f64 = 2e-2;
    const POLISH: u32 = 0;
    #[inline]
    fn of(x: f64) -> f64 {
        x
    }
    #[inline]
    fn val(self) -> f64 {
        self
    }
    #[inline]
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    #[inline]
    fn sin_cos(self) -> (f64, f64) {
        f64::sin_cos(self)
    }
    #[inline]
    fn atan2(self, x: f64) -> f64 {
        f64::atan2(self, x)
    }
    #[inline]
    fn ln(self) -> f64 {
        f64::ln(self)
    }
    fn pi() -> f64 {
        std::f64::consts::PI
    }
    #[inline]
    fn over(self, n: f64) -> f64 {
        self * (1.0 / n) // folded at compile time in unrolled loops
    }
}

/// Double-double number.
#[derive(Copy, Clone, Debug, PartialEq, Default)]
pub struct Dd {
    pub hi: f64,
    pub lo: f64,
}

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}
#[inline]
fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}
#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, two_prod_err(a, b, p))
}
#[cfg(target_feature = "fma")]
#[inline]
fn two_prod_err(a: f64, b: f64, p: f64) -> f64 {
    a.mul_add(b, -p)
}
#[cfg(not(target_feature = "fma"))]
#[inline]
fn two_prod_err(a: f64, b: f64, p: f64) -> f64 {
    let split = |x: f64| {
        let t = 134_217_729.0 * x; // 2^27 + 1
        let h = t - (t - x);
        (h, x - h)
    };
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    ((ah * bh - p) + ah * bl + al * bh) + al * bl
}

impl Dd {
    pub const PI: Dd = Dd { hi: std::f64::consts::PI, lo: 1.224_646_799_147_353_2e-16 };
    pub const LN2: Dd = Dd { hi: std::f64::consts::LN_2, lo: 2.319_046_813_846_299_6e-17 };
    #[inline]
    pub const fn new(x: f64) -> Dd {
        Dd { hi: x, lo: 0.0 }
    }
    /// Exact `a - b` of two doubles.
    #[inline]
    pub fn diff(a: f64, b: f64) -> Dd {
        let (hi, lo) = two_sum(a, -b);
        Dd { hi, lo }
    }
    /// `2^k * self`, exact.
    #[inline]
    fn ldexp(self, k: i32) -> Dd {
        let s = 2f64.powi(k);
        Dd { hi: self.hi * s, lo: self.lo * s }
    }
    /// Exponential, used by `ln` only.
    fn exp(self) -> Dd {
        let k = (self.hi / Dd::LN2.hi).round();
        let r = (self - Dd::LN2 * Dd::new(k)).ldexp(-6);
        // |r| < 0.0055: r^12/12! < 1e-35
        let mut s = Dd::new(1.0);
        for n in (1..=12).rev() {
            s = Dd::new(1.0) + s * r / Dd::new(n as f64);
        }
        for _ in 0..6 {
            s = s * s;
        }
        s.ldexp(k as i32)
    }
}

impl Add for Dd {
    type Output = Dd;
    #[inline]
    fn add(self, o: Dd) -> Dd {
        let (s1, s2) = two_sum(self.hi, o.hi);
        let (t1, t2) = two_sum(self.lo, o.lo);
        let (s1, s2) = quick_two_sum(s1, s2 + t1);
        let (hi, lo) = quick_two_sum(s1, s2 + t2);
        Dd { hi, lo }
    }
}
impl Neg for Dd {
    type Output = Dd;
    #[inline]
    fn neg(self) -> Dd {
        Dd { hi: -self.hi, lo: -self.lo }
    }
}
impl Sub for Dd {
    type Output = Dd;
    #[inline]
    fn sub(self, o: Dd) -> Dd {
        self + (-o)
    }
}
impl Mul for Dd {
    type Output = Dd;
    #[inline]
    fn mul(self, o: Dd) -> Dd {
        let (p, e) = two_prod(self.hi, o.hi);
        if !p.is_finite() || p == 0.0 {
            return Dd::new(p);
        }
        let (hi, lo) = quick_two_sum(p, e + self.hi * o.lo + self.lo * o.hi);
        Dd { hi, lo }
    }
}
impl Div for Dd {
    type Output = Dd;
    #[inline]
    fn div(self, o: Dd) -> Dd {
        let q1 = self.hi / o.hi;
        if !q1.is_finite() || q1 == 0.0 {
            return Dd::new(q1);
        }
        let r = self - o * Dd::new(q1);
        let q2 = r.hi / o.hi;
        let r = r - o * Dd::new(q2);
        let q3 = r.hi / o.hi;
        let (a, b) = quick_two_sum(q1, q2);
        Dd { hi: a, lo: b } + Dd::new(q3)
    }
}

impl Real for Dd {
    const SERIES: f64 = 4e-4;
    const POLISH: u32 = 2;
    #[inline]
    fn of(x: f64) -> Dd {
        Dd::new(x)
    }
    #[inline]
    fn val(self) -> f64 {
        self.hi
    }
    fn sqrt(self) -> Dd {
        if self.hi == 0.0 {
            return Dd::new(0.0);
        }
        assert!(self.hi > 0.0, "sqrt of negative double-double {self:?}");
        let x = 1.0 / self.hi.sqrt();
        let y = Dd::new(self.hi * x);
        let y = y + Dd::new((self - y * y).hi * (0.5 * x));
        // one more step costs little and makes the result correct to 1e-31
        y + Dd::new((self - y * y).hi * (0.5 * x))
    }
    fn sin_cos(self) -> (Dd, Dd) {
        let half_pi = Dd::PI.ldexp(-1);
        let k = (self.hi / half_pi.hi).round();
        assert!(k.abs() < 1e6, "sin_cos argument {} too large", self.hi);
        // three-word reduction, so that results near a zero of sin or cos keep
        // their relative precision: pi = hi + lo + PI3
        const PI3: f64 = -2.994_769_809_718_339_7e-33;
        let part = |w: f64| {
            let (p, e) = two_prod(k, w);
            Dd { hi: p, lo: e }
        };
        let r = self - part(half_pi.hi) - part(half_pi.lo) - Dd::new(k * 0.5 * PI3);
        let r2 = r * r;
        // |r| <= pi/4: r^29/29! < 1e-34
        let (mut s, mut c) = (Dd::new(1.0), Dd::new(1.0));
        let mut n = 28.0;
        while n >= 2.0 {
            c = Dd::new(1.0) - c * r2 / Dd::new(n * (n - 1.0));
            s = Dd::new(1.0) - s * r2 / Dd::new(n * (n + 1.0));
            n -= 2.0;
        }
        let s = s * r;
        match (k as i64).rem_euclid(4) {
            0 => (s, c),
            1 => (c, -s),
            2 => (-s, -c),
            _ => (-c, s),
        }
    }
    fn atan2(self, x: Dd) -> Dd {
        let t0 = self.hi.atan2(x.hi);
        if t0 == 0.0 && self.hi == 0.0 {
            return Dd::new(t0);
        }
        // angle = t0 + asin(d), d = sin(angle - t0) of size 1e-16
        let (s, c) = Dd::new(t0).sin_cos();
        let d = (self * c - x * s) / (self * self + x * x).sqrt();
        Dd::new(t0) + d
    }
    fn ln(self) -> Dd {
        assert!(self.hi > 0.0, "ln of non-positive double-double {self:?}");
        let one = Dd::new(1.0);
        if (self.hi - 1.0).abs() < 0.09 {
            // keeps relative precision where the logarithm is small
            return ((self - one) / (self + one)).atanh().ldexp(1);
        }
        let y = Dd::new(self.hi.ln());
        // Newton on exp: y + 2 (a - e)/(a + e), third order
        let e = y.exp();
        y + ((self - e) / (self + e)).ldexp(1)
    }
    fn pi() -> Dd {
        Dd::PI
    }
}

/// First-order forward derivative.
#[derive(Copy, Clone, Debug)]
pub struct Dual<T> {
    pub v: T,
    pub d: T,
}
impl<T: Real> Dual<T> {
    pub fn var(v: T) -> Self {
        Dual { v, d: T::of(1.0) }
    }
    pub fn cst(v: T) -> Self {
        Dual { v, d: T::of(0.0) }
    }
}
impl<T: Real> Add for Dual<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Dual { v: self.v + o.v, d: self.d + o.d }
    }
}
impl<T: Real> Sub for Dual<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Dual { v: self.v - o.v, d: self.d - o.d }
    }
}
impl<T: Real> Neg for Dual<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Dual { v: -self.v, d: -self.d }
    }
}
impl<T: Real> Mul for Dual<T> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Dual { v: self.v * o.v, d: self.v * o.d + self.d * o.v }
    }
}
impl<T: Real> Div for Dual<T> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let q = self.v / o.v;
        Dual { v: q, d: (self.d - q * o.d) / o.v }
    }
}
impl<T: Real> Real for Dual<T> {
    const SERIES: f64 = T::SERIES;
    const POLISH: u32 = T::POLISH + 1;
    fn of(x: f64) -> Self {
        Dual::cst(T::of(x))
    }
    fn val(self) -> f64 {
        self.v.val()
    }
    fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        Dual { v: s, d: self.d / s.scale(2.0) }
    }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.sin_cos();
        (Dual { v: s, d: c * self.d }, Dual { v: c, d: -(s * self.d) })
    }
    fn atan2(self, x: Self) -> Self {
        let r2 = self.v.sq() + x.v.sq();
        Dual { v: self.v.atan2(x.v), d: (x.v * self.d - self.v * x.d) / r2 }
    }
    fn ln(self) -> Self {
        Dual { v: self.v.ln(), d: self.d / self.v }
    }
    fn pi() -> Self {
        Dual::cst(T::pi())
    }
}

/// Complex number over a [`Real`], for the third-kind pole at `v = i/l`.
#[derive(Copy, Clone, Debug)]
pub struct Cx<T> {
    pub re: T,
    pub im: T,
}
impl<T: Real> Cx<T> {
    pub fn new(re: T, im: T) -> Self {
        Cx { re, im }
    }
    pub fn real(re: T) -> Self {
        Cx { re, im: T::of(0.0) }
    }
    pub fn norm2(self) -> T {
        self.re.sq() + self.im.sq()
    }
    pub fn mul_real(self, k: T) -> Self {
        Cx { re: self.re * k, im: self.im * k }
    }
    /// Principal `artanh`; arguments of the kernels stay off the cuts.
    pub fn atanh(self) -> Self {
        // Re = ln(((1+x)^2+y^2)/((1-x)^2+y^2))/4 = artanh(2x/(1+x^2+y^2))/2,
        // Im = atan2(2y, 1-x^2-y^2)/2
        let one = T::of(1.0);
        let n = self.norm2();
        let im = if self.im.val() == 0.0 && n.val() < 1.0 {
            self.im
        } else {
            self.im.scale(2.0).atan2(one - n).scale(0.5)
        };
        Cx { re: (self.re.scale(2.0) / (one + n)).atanh().scale(0.5), im }
    }
}
impl<T: Real> Add for Cx<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Cx { re: self.re + o.re, im: self.im + o.im }
    }
}
impl<T: Real> Sub for Cx<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Cx { re: self.re - o.re, im: self.im - o.im }
    }
}
impl<T: Real> Mul for Cx<T> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Cx { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}
impl<T: Real> Div for Cx<T> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let n = o.norm2();
        Cx { re: (self.re * o.re + self.im * o.im) / n, im: (self.im * o.re - self.re * o.im) / n }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dd(hi: f64, lo: f64) -> Dd {
        Dd { hi, lo }
    }
    /// |a - b| / |b| for b given as hi + lo from mpmath (oracle/dd_values.py).
    fn close(name: &str, a: Dd, b: Dd, tol: f64) {
        let e = ((a - b).hi / b.hi).abs();
        println!("{name}: expected {:e}+{:e} computed {:e}+{:e} rel err {e:.2e} tol {tol:.1e}", b.hi, b.lo, a.hi, a.lo);
        assert!(e <= tol, "{name}: {e:e} > {tol:e}");
    }

    #[test]
    fn dd_elementary_functions_match_mpmath() {
        for l in include_str!("../tests/fixtures/dd_values.txt").lines() {
            let t: Vec<&str> = l.split_whitespace().collect();
            let x: Vec<f64> = t[1..].iter().map(|s| s.parse().unwrap()).collect();
            let want = dd(x[2], x[3]);
            let got = match t[0] {
                "sin" => dd(x[0], x[1]).sin_cos().0,
                "cos" => dd(x[0], x[1]).sin_cos().1,
                "sqrt" => dd(x[0], x[1]).sqrt(),
                "ln" => dd(x[0], x[1]).ln(),
                "atanh" => dd(x[0], x[1]).atanh(),
                "atan" => dd(x[0], x[1]).atan2(Dd::new(1.0)),
                "inv" => Dd::new(1.0) / dd(x[0], x[1]),
                "mulpi" => dd(x[0], x[1]) * Dd::PI,
                k => panic!("{k}"),
            };
            close(l, got, want, if t[0] == "ln" || t[0] == "atanh" { 2e-29 } else { 2e-31 });
        }
    }

    #[test]
    fn dual_derivative_of_a_composite() {
        // d/dx [sqrt(x) sin(x) / ln(x) + atan2(x, 2)] at x = 1.7
        let f = |x: Dual<Dd>| x.sqrt() * x.sin_cos().0 / x.ln() + x.atan2(Dual::of(2.0));
        let x = Dd::new(1.7);
        let g = f(Dual::var(x)).d;
        let h = Dd::new(1e-9);
        let num = (f(Dual::cst(x + h)).v - f(Dual::cst(x - h)).v) / h.scale(2.0);
        close("dual", g, num, 1e-15);
    }

    #[test]
    fn complex_atanh_inverts_tanh() {
        // tanh(a+ib) = (sinh 2a + i sin 2b)/(cosh 2a + cos 2b)
        for (a, b) in [(0.3f64, 0.2f64), (0.01, -0.6), (0.9, 0.0), (-0.4, 0.7)] {
            let d = (2.0 * a).cosh() + (2.0 * b).cos();
            let z = Cx::new((2.0 * a).sinh() / d, (2.0 * b).sin() / d).atanh();
            println!("atanh: expected ({a}, {b}) computed ({}, {}) tol 1e-15", z.re, z.im);
            assert!((z.re - a).abs() < 1e-15 && (z.im - b).abs() < 1e-15);
        }
    }
}

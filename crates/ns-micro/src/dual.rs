//! Forward-mode derivatives with respect to `ln rho` and `ln T`.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Value `v`, `r = dv/dln rho` at fixed T, `t = dv/dln T` at fixed rho.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct D2 {
    pub v: f64,
    pub r: f64,
    pub t: f64,
}

/// Arithmetic shared by the plain and the differentiated hot path.
pub trait Real:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self>
{
    /// Whether derivatives are carried.
    const DUAL: bool;
    fn cst(x: f64) -> Self;
    fn val(self) -> f64;
    fn sqrt(self) -> Self;
    fn exp(self) -> Self;
    /// Multiply by a constant.
    fn scale(self, k: f64) -> Self;
    /// Add a constant.
    fn shift(self, k: f64) -> Self;
    /// From a value and its two derivatives (dropped for `f64`).
    fn lift(d: D2) -> Self;
}

impl Real for f64 {
    const DUAL: bool = false;
    #[inline(always)]
    fn cst(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn val(self) -> f64 {
        self
    }
    #[inline(always)]
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    #[inline(always)]
    fn exp(self) -> f64 {
        f64::exp(self)
    }
    #[inline(always)]
    fn scale(self, k: f64) -> f64 {
        self * k
    }
    #[inline(always)]
    fn shift(self, k: f64) -> f64 {
        self + k
    }
    #[inline(always)]
    fn lift(d: D2) -> f64 {
        d.v
    }
}

impl Real for D2 {
    const DUAL: bool = true;
    #[inline(always)]
    fn exp(self) -> D2 {
        let v = self.v.exp();
        D2 { v, r: v * self.r, t: v * self.t }
    }
    #[inline(always)]
    fn cst(v: f64) -> D2 {
        D2 { v, r: 0.0, t: 0.0 }
    }
    #[inline(always)]
    fn val(self) -> f64 {
        self.v
    }
    #[inline(always)]
    fn sqrt(self) -> D2 {
        let s = self.v.sqrt();
        let h = 0.5 / s;
        D2 { v: s, r: h * self.r, t: h * self.t }
    }
    #[inline(always)]
    fn scale(self, k: f64) -> D2 {
        D2 { v: k * self.v, r: k * self.r, t: k * self.t }
    }
    #[inline(always)]
    fn shift(self, k: f64) -> D2 {
        D2 { v: self.v + k, ..self }
    }
    #[inline(always)]
    fn lift(d: D2) -> D2 {
        d
    }
}

impl Add for D2 {
    type Output = D2;
    #[inline(always)]
    fn add(self, o: D2) -> D2 {
        D2 { v: self.v + o.v, r: self.r + o.r, t: self.t + o.t }
    }
}
impl Sub for D2 {
    type Output = D2;
    #[inline(always)]
    fn sub(self, o: D2) -> D2 {
        D2 { v: self.v - o.v, r: self.r - o.r, t: self.t - o.t }
    }
}
impl Mul for D2 {
    type Output = D2;
    #[inline(always)]
    fn mul(self, o: D2) -> D2 {
        D2 { v: self.v * o.v, r: self.v * o.r + self.r * o.v, t: self.v * o.t + self.t * o.v }
    }
}
impl Div for D2 {
    type Output = D2;
    #[inline(always)]
    fn div(self, o: D2) -> D2 {
        let i = 1.0 / o.v;
        let q = self.v * i;
        D2 { v: q, r: (self.r - q * o.r) * i, t: (self.t - q * o.t) * i }
    }
}
impl Neg for D2 {
    type Output = D2;
    #[inline(always)]
    fn neg(self) -> D2 {
        D2 { v: -self.v, r: -self.r, t: -self.t }
    }
}
impl D2 {
    pub fn ln(self) -> D2 {
        D2 { v: self.v.ln(), r: self.r / self.v, t: self.t / self.v }
    }
}

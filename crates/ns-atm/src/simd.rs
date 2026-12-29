//! Fixed-width lanes. Plain arrays; the hot loops live in functions compiled with AVX2+FMA.
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

pub const L: usize = 4;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[repr(C, align(32))]
pub struct V(pub [f64; L]);

/// Scalars and lanes share the mode and transfer kernels.
pub trait Num:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> + AddAssign + Send + Sync
{
    const LANES: usize;
    fn set(x: f64) -> Self;
    fn sqrt(self) -> Self;
    /// self if x >= 0 else -self
    fn flip(self, x: Self) -> Self;
    /// a if self >= 0 else b, lane by lane
    fn pick(self, a: Self, b: Self) -> Self;
    fn abs(self) -> Self;
    fn v(self) -> V;
    fn lane(self, i: usize) -> f64;
    fn from_lanes(x: &[f64]) -> Self;
}

impl Num for f64 {
    const LANES: usize = 1;
    #[inline(always)]
    fn set(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    #[inline(always)]
    fn flip(self, x: f64) -> f64 {
        if x >= 0.0 { self } else { -self }
    }
    #[inline(always)]
    fn pick(self, a: f64, b: f64) -> f64 {
        if self >= 0.0 { a } else { b }
    }
    #[inline(always)]
    fn abs(self) -> f64 {
        f64::abs(self)
    }
    #[inline(always)]
    fn v(self) -> V {
        V([self; L])
    }
    #[inline(always)]
    fn lane(self, _: usize) -> f64 {
        self
    }
    fn from_lanes(x: &[f64]) -> f64 {
        x[0]
    }
}

impl Num for V {
    const LANES: usize = L;
    #[inline(always)]
    fn set(x: f64) -> V {
        V([x; L])
    }
    #[inline(always)]
    fn sqrt(self) -> V {
        // no iterator adaptors here: they do not inline into AVX2 callers
        let mut r = self;
        for i in 0..L {
            r.0[i] = self.0[i].sqrt();
        }
        r
    }
    #[inline(always)]
    fn flip(self, x: V) -> V {
        let mut r = self;
        for i in 0..L {
            r.0[i] = if x.0[i] >= 0.0 { self.0[i] } else { -self.0[i] };
        }
        r
    }
    #[inline(always)]
    fn pick(self, a: V, b: V) -> V {
        let mut r = a;
        for i in 0..L {
            r.0[i] = if self.0[i] >= 0.0 { a.0[i] } else { b.0[i] };
        }
        r
    }
    #[inline(always)]
    fn abs(self) -> V {
        let mut r = self;
        for i in 0..L {
            r.0[i] = self.0[i].abs();
        }
        r
    }
    #[inline(always)]
    fn v(self) -> V {
        self
    }
    #[inline(always)]
    fn lane(self, i: usize) -> f64 {
        self.0[i]
    }
    fn from_lanes(x: &[f64]) -> V {
        let mut r = V::default();
        r.0.copy_from_slice(&x[..L]);
        r
    }
}

macro_rules! op {
    ($t:ident, $f:ident, $o:tt) => {
        impl $t for V {
            type Output = V;
            #[inline(always)]
            fn $f(self, b: V) -> V {
                let mut r = self;
                for i in 0..L {
                    r.0[i] = self.0[i] $o b.0[i];
                }
                r
            }
        }
    };
}
op!(Add, add, +);
op!(Sub, sub, -);
op!(Mul, mul, *);
op!(Div, div, /);
impl Neg for V {
    type Output = V;
    #[inline(always)]
    fn neg(self) -> V {
        let mut r = self;
        for i in 0..L {
            r.0[i] = -self.0[i];
        }
        r
    }
}
impl AddAssign for V {
    #[inline(always)]
    fn add_assign(&mut self, b: V) {
        for i in 0..L {
            self.0[i] += b.0[i];
        }
    }
}
impl SubAssign for V {
    #[inline(always)]
    fn sub_assign(&mut self, b: V) {
        for i in 0..L {
            self.0[i] -= b.0[i];
        }
    }
}
impl V {
    #[inline(always)]
    pub fn hsum(self) -> f64 {
        (self.0[0] + self.0[2]) + (self.0[1] + self.0[3])
    }
    /// self + a b, fused
    #[inline(always)]
    pub fn fma(self, a: V, b: V) -> V {
        let mut r = self;
        for i in 0..L {
            r.0[i] = a.0[i].mul_add(b.0[i], self.0[i]);
        }
        r
    }
    /// self - a b, fused
    #[inline(always)]
    pub fn fnma(self, a: V, b: V) -> V {
        let mut r = self;
        for i in 0..L {
            r.0[i] = (-a.0[i]).mul_add(b.0[i], self.0[i]);
        }
        r
    }
}

/// The kernels are compiled for AVX2+FMA; refuse to run without them instead of being slow or wrong.
pub fn assert_cpu() {
    assert!(
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma"),
        "ns-atm needs an x86-64 CPU with AVX2 and FMA"
    );
}

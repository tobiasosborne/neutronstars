//! Short vectors. One kernel source, four instantiations: `f64x4` and `f32x8`,
//! each with AVX2+FMA and as a portable array that uses the same operation
//! order (with `mul_add`), so both give identical bits.
use crate::maps::LogMap;
use std::fmt::Debug;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// Storage format of a kernel.
pub trait Scalar:
    Copy
    + Debug
    + PartialEq
    + PartialOrd
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + Send
    + Sync
    + 'static
{
    /// Mask word of `Run::hit`.
    type Mask: Copy + Debug + PartialEq + Send + Sync + 'static;
    const HIT: Self::Mask;
    const MISS: Self::Mask;
    /// Stored fraction bits.
    const FRACTION: u32;
    /// Unit roundoff.
    const U: f64;
    fn of(x: f64) -> Self;
    fn val(self) -> f64;
    fn key(self, shift: u32) -> i64;
    fn from_key(k: i64, shift: u32) -> Self;
    fn next_down(self) -> Self;

    fn madd(self, a: Self, b: Self) -> Self;
    /// The audit scalar knows that a square is not negative.
    #[inline(always)]
    fn square(self) -> Self {
        self * self
    }
    fn root(self) -> Self;
    fn round_even(self) -> Self;
    fn arith(self, o: Self, op: Op) -> Self;
    fn mask(b: bool) -> Self;
    fn negative(self) -> bool;
    /// Convert to another format. The audit scalar carries its bounds along.
    #[inline(always)]
    fn cast<T: Scalar>(self) -> T {
        T::with_bounds(self.bounds())
    }
    /// `[lowest exact value, highest exact value, error]`
    #[inline(always)]
    fn bounds(self) -> [f64; 3] {
        [self.val(), self.val(), 0.0]
    }
    #[inline(always)]
    fn with_bounds(b: [f64; 3]) -> Self {
        Self::of(b[0])
    }
}
#[derive(Clone, Copy)]
pub enum Op {
    Add,
    Sub,
    Mul,
    Div,
    And,
    AndNot,
    Xor,
    Min,
    Max,
}

macro_rules! scalar {
    ($t:ty, $m:ty, $frac:expr) => {
        impl Scalar for $t {
            type Mask = $m;
            const HIT: $m = !0;
            const MISS: $m = 0;
            const FRACTION: u32 = $frac;
            const U: f64 = 0.5 * <$t>::EPSILON as f64;
            #[inline(always)]
            fn of(x: f64) -> Self {
                x as $t
            }
            #[inline(always)]
            fn val(self) -> f64 {
                self as f64
            }
            #[inline(always)]
            fn key(self, shift: u32) -> i64 {
                (self.to_bits() >> shift) as i64
            }
            #[inline(always)]
            fn from_key(k: i64, shift: u32) -> Self {
                <$t>::from_bits((k as $m) << shift)
            }
            fn next_down(self) -> Self {
                assert!(self > 0.0, "next_down({self})");
                <$t>::from_bits(self.to_bits() - 1)
            }
            #[inline(always)]
            fn madd(self, a: Self, b: Self) -> Self {
                self.mul_add(a, b)
            }
            #[inline(always)]
            fn root(self) -> Self {
                self.sqrt()
            }
            #[inline(always)]
            fn round_even(self) -> Self {
                self.round_ties_even()
            }
            #[inline(always)]
            fn arith(self, o: Self, op: Op) -> Self {
                match op {
                    Op::Add => self + o,
                    Op::Sub => self - o,
                    Op::Mul => self * o,
                    Op::Div => self / o,
                    Op::And => <$t>::from_bits(self.to_bits() & o.to_bits()),
                    Op::AndNot => <$t>::from_bits(self.to_bits() & !o.to_bits()),
                    Op::Xor => <$t>::from_bits(self.to_bits() ^ o.to_bits()),
                    Op::Min => if self < o { self } else { o },
                    Op::Max => if self > o { self } else { o },
                }
            }
            #[inline(always)]
            fn mask(b: bool) -> Self {
                <$t>::from_bits(if b { !0 } else { 0 })
            }
            #[inline(always)]
            fn negative(self) -> bool {
                self.is_sign_negative()
            }
        }
    };
}
scalar!(f64, u64, 52);
scalar!(f32, u32, 23);

/// A constant repeated in memory: arithmetic can take it as a memory operand,
/// without a broadcast and without a register.
#[repr(align(32))]
#[derive(Clone, Copy, Debug)]
pub struct Wide<S>(pub [S; 8]);
impl<S: Scalar> Wide<S> {
    pub fn of(x: f64) -> Self {
        Wide([S::of(x); 8])
    }
    #[inline(always)]
    pub fn val(&self) -> f64 {
        self.0[0].val()
    }
}

pub trait Vector: Copy {
    type S: Scalar;
    /// Lanes.
    const N: usize;
    fn splat(x: Self::S) -> Self;
    /// A literal.
    #[inline(always)]
    fn lit(x: f64) -> Self {
        Self::splat(Self::S::of(x))
    }
    /// `0, 1, 2, ...`
    fn ramp() -> Self;
    /// First `N` elements; panics on a shorter slice.
    fn load(x: &[Self::S]) -> Self;
    /// A constant that is already spread over memory.
    #[inline(always)]
    fn wide(x: &Wide<Self::S>) -> Self {
        Self::splat(x.0[0])
    }
    fn store(self, x: &mut [Self::S]);
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
    fn div(self, o: Self) -> Self;
    /// `self * a + b`
    fn fma(self, a: Self, b: Self) -> Self;
    /// `b - self * a`
    fn fnma(self, a: Self, b: Self) -> Self;
    /// `self * a - b`
    fn fms(self, a: Self, b: Self) -> Self;
    fn sqrt(self) -> Self;
    fn min(self, o: Self) -> Self;
    fn max(self, o: Self) -> Self;
    /// Mask `self > o`.
    fn gt(self, o: Self) -> Self;
    /// Mask `self >= o`.
    fn ge(self, o: Self) -> Self;
    fn and(self, o: Self) -> Self;
    /// `self & !mask`
    fn and_not(self, mask: Self) -> Self;
    fn xor(self, o: Self) -> Self;
    /// `mask ? self : o`
    fn select(self, mask: Self, o: Self) -> Self;
    /// Nearest integer, ties to even.
    fn round(self) -> Self;
    /// The last lane in every lane.
    fn last(self) -> Self;
    /// Sign bits of the lanes.
    fn bits(self) -> u32;
    /// `bits(lane) >> shift` when it is the same in every lane of both vectors.
    fn equal_keys(self, o: Self, shift: u32) -> Option<i64>;
    /// Smallest and largest lane (no NaN).
    fn range(self) -> (Self::S, Self::S);
    /// Evaluate a map. A vector made of several splits here, so that lanes in
    /// different pieces cost only the hardware vector they are in.
    #[inline(always)]
    fn eval_map<const F: usize, const N: usize>(self, map: &LogMap<Self::S, F, N>) -> [Self; F] {
        match map.eval_common(self) {
            Some(y) => y,
            None => map.eval_mixed(self),
        }
    }
    /// The same for one vector.
    #[inline(always)]
    fn common_key(self, shift: u32) -> Option<i64> {
        self.equal_keys(self, shift)
    }
}

/// Two vectors worked on side by side: every operation is issued for both, so
/// a narrow out-of-order window always finds independent work.
#[derive(Copy, Clone, Debug)]
pub struct Twin<V>(V, V);
impl<V: Vector> Vector for Twin<V> {
    type S = V::S;
    const N: usize = 2 * V::N;
    #[inline(always)]
    fn splat(x: V::S) -> Self {
        let v = V::splat(x);
        Twin(v, v)
    }
    #[inline(always)]
    fn ramp() -> Self {
        Twin(V::ramp(), V::ramp().add(V::lit(V::N as f64)))
    }
    #[inline(always)]
    fn load(x: &[V::S]) -> Self {
        Twin(V::load(x), V::load(&x[V::N..]))
    }
    #[inline(always)]
    fn wide(x: &Wide<V::S>) -> Self {
        let v = V::wide(x);
        Twin(v, v)
    }
    #[inline(always)]
    fn store(self, x: &mut [V::S]) {
        let (a, b) = x.split_at_mut(V::N);
        self.0.store(a);
        self.1.store(b);
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        Twin(self.0.add(o.0), self.1.add(o.1))
    }
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        Twin(self.0.sub(o.0), self.1.sub(o.1))
    }
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        Twin(self.0.mul(o.0), self.1.mul(o.1))
    }
    #[inline(always)]
    fn div(self, o: Self) -> Self {
        Twin(self.0.div(o.0), self.1.div(o.1))
    }
    #[inline(always)]
    fn fma(self, a: Self, b: Self) -> Self {
        Twin(self.0.fma(a.0, b.0), self.1.fma(a.1, b.1))
    }
    #[inline(always)]
    fn fnma(self, a: Self, b: Self) -> Self {
        Twin(self.0.fnma(a.0, b.0), self.1.fnma(a.1, b.1))
    }
    #[inline(always)]
    fn fms(self, a: Self, b: Self) -> Self {
        Twin(self.0.fms(a.0, b.0), self.1.fms(a.1, b.1))
    }
    #[inline(always)]
    fn sqrt(self) -> Self {
        Twin(self.0.sqrt(), self.1.sqrt())
    }
    #[inline(always)]
    fn min(self, o: Self) -> Self {
        Twin(self.0.min(o.0), self.1.min(o.1))
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        Twin(self.0.max(o.0), self.1.max(o.1))
    }
    #[inline(always)]
    fn gt(self, o: Self) -> Self {
        Twin(self.0.gt(o.0), self.1.gt(o.1))
    }
    #[inline(always)]
    fn ge(self, o: Self) -> Self {
        Twin(self.0.ge(o.0), self.1.ge(o.1))
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        Twin(self.0.and(o.0), self.1.and(o.1))
    }
    #[inline(always)]
    fn and_not(self, m: Self) -> Self {
        Twin(self.0.and_not(m.0), self.1.and_not(m.1))
    }
    #[inline(always)]
    fn xor(self, o: Self) -> Self {
        Twin(self.0.xor(o.0), self.1.xor(o.1))
    }
    #[inline(always)]
    fn select(self, m: Self, o: Self) -> Self {
        Twin(self.0.select(m.0, o.0), self.1.select(m.1, o.1))
    }
    #[inline(always)]
    fn round(self) -> Self {
        Twin(self.0.round(), self.1.round())
    }
    #[inline(always)]
    fn last(self) -> Self {
        let v = self.1.last();
        Twin(v, v)
    }
    #[inline(always)]
    fn bits(self) -> u32 {
        self.0.bits() | self.1.bits() << V::N
    }
    #[inline(always)]
    fn equal_keys(self, o: Self, shift: u32) -> Option<i64> {
        let a = self.0.equal_keys(self.1, shift)?;
        (o.0.equal_keys(o.1, shift)? == a).then_some(a)
    }
    #[inline(always)]
    fn range(self) -> (V::S, V::S) {
        let (a, b) = (self.0.range(), self.1.range());
        (if b.0 < a.0 { b.0 } else { a.0 }, if b.1 > a.1 { b.1 } else { a.1 })
    }
    #[inline(always)]
    fn eval_map<const F: usize, const N: usize>(self, map: &LogMap<V::S, F, N>) -> [Self; F] {
        if let Some(y) = map.eval_common(self) {
            return y;
        }
        let (a, b) = (self.0.eval_map(map), self.1.eval_map(map));
        let mut y = [self; F];
        let mut f = 0;
        while f < F {
            y[f] = Twin(a[f], b[f]);
            f += 1;
        }
        y
    }
    #[inline(always)]
    fn common_key(self, shift: u32) -> Option<i64> {
        self.0.equal_keys(self.1, shift)
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Portable<S, const N: usize>([S; N]);

macro_rules! zip {
    ($a:expr, $b:expr, $f:expr) => {{
        let (a, b) = ($a.0, $b.0);
        Portable(std::array::from_fn(|i| $f(a[i], b[i])))
    }};
}

impl<S: Scalar, const N: usize> Vector for Portable<S, N> {
    type S = S;
    const N: usize = N;
    fn splat(x: S) -> Self {
        Portable([x; N])
    }
    fn ramp() -> Self {
        Portable(std::array::from_fn(|i| S::of(i as f64)))
    }
    fn load(x: &[S]) -> Self {
        Portable(x[..N].try_into().unwrap())
    }
    fn store(self, x: &mut [S]) {
        x[..N].copy_from_slice(&self.0)
    }
    fn add(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Add))
    }
    fn sub(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Sub))
    }
    fn mul(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Mul))
    }
    fn div(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Div))
    }
    fn fma(self, a: Self, b: Self) -> Self {
        Portable(std::array::from_fn(|i| self.0[i].madd(a.0[i], b.0[i])))
    }
    fn fnma(self, a: Self, b: Self) -> Self {
        self.xor(Self::lit(-0.0)).fma(a, b)
    }
    fn fms(self, a: Self, b: Self) -> Self {
        self.fma(a, b.xor(Self::lit(-0.0)))
    }
    fn sqrt(self) -> Self {
        Portable(self.0.map(S::root))
    }
    fn min(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Min))
    }
    fn max(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Max))
    }
    fn gt(self, o: Self) -> Self {
        zip!(self, o, |a, b| S::mask(a > b))
    }
    fn ge(self, o: Self) -> Self {
        zip!(self, o, |a, b| S::mask(a >= b))
    }
    fn and(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::And))
    }
    fn and_not(self, m: Self) -> Self {
        zip!(self, m, |a: S, b| a.arith(b, Op::AndNot))
    }
    fn xor(self, o: Self) -> Self {
        zip!(self, o, |a: S, b| a.arith(b, Op::Xor))
    }
    fn select(self, m: Self, o: Self) -> Self {
        Portable(std::array::from_fn(|i| if m.0[i].negative() { self.0[i] } else { o.0[i] }))
    }
    fn round(self) -> Self {
        Portable(self.0.map(S::round_even))
    }
    fn last(self) -> Self {
        Portable([self.0[N - 1]; N])
    }
    fn bits(self) -> u32 {
        (0..N).map(|i| (self.0[i].negative() as u32) << i).sum()
    }
    #[inline(always)]
    fn range(self) -> (S, S) {
        self.0.iter().fold((self.0[0], self.0[0]), |r, &x| (if x < r.0 { x } else { r.0 }, if x > r.1 { x } else { r.1 }))
    }
    fn equal_keys(self, o: Self, shift: u32) -> Option<i64> {
        let k = self.0[0].key(shift);
        self.0.iter().chain(&o.0).all(|x| x.key(shift) == k).then_some(k)
    }
}

#[cfg(target_arch = "x86_64")]
pub mod avx {
    use super::Wide;
    use super::Vector;
    use std::arch::x86_64::*;

    macro_rules! avx_vector {
        ($name:ident, $s:ty, $v:ty, $n:expr, $round:ident, $set1:ident, $ramp:expr, $loadu:ident, $storeu:ident, $add:ident, $sub:ident,
         $mul:ident, $div:ident, $fma:ident, $fnma:ident, $fms:ident, $sqrt:ident, $min:ident, $max:ident, $cmp:ident,
         $and:ident, $andnot:ident, $xor:ident, $blend:ident, $movemask:ident, $last:expr, $cast:ident, $castback:ident,
         $srl:ident, $first:expr, $eq:ident, $low:expr, $range:expr) => {
            /// Only constructed inside functions compiled with `avx2,fma` and entered
            /// after a runtime check (`frame.rs`), which is what makes the intrinsics sound.
            #[derive(Copy, Clone)]
            pub struct $name($v);
            impl Vector for $name {
                type S = $s;
                const N: usize = $n;
                #[inline(always)]
                fn splat(x: $s) -> Self {
                    // SAFETY (here and below): see the type's documentation.
                    $name(unsafe { $set1(x) })
                }
                #[inline(always)]
                fn ramp() -> Self {
                    $name(unsafe { $ramp })
                }
                #[inline(always)]
                fn load(x: &[$s]) -> Self {
                    assert!(x.len() >= $n);
                    $name(unsafe { $loadu(x.as_ptr()) })
                }
                #[inline(always)]
                fn wide(x: &Wide<$s>) -> Self {
                    Self::load(&x.0)
                }
                #[inline(always)]
                fn store(self, x: &mut [$s]) {
                    assert!(x.len() >= $n);
                    unsafe { $storeu(x.as_mut_ptr(), self.0) }
                }
                #[inline(always)]
                fn add(self, o: Self) -> Self {
                    $name(unsafe { $add(self.0, o.0) })
                }
                #[inline(always)]
                fn sub(self, o: Self) -> Self {
                    $name(unsafe { $sub(self.0, o.0) })
                }
                #[inline(always)]
                fn mul(self, o: Self) -> Self {
                    $name(unsafe { $mul(self.0, o.0) })
                }
                #[inline(always)]
                fn div(self, o: Self) -> Self {
                    $name(unsafe { $div(self.0, o.0) })
                }
                #[inline(always)]
                fn fma(self, a: Self, b: Self) -> Self {
                    $name(unsafe { $fma(self.0, a.0, b.0) })
                }
                #[inline(always)]
                fn fnma(self, a: Self, b: Self) -> Self {
                    $name(unsafe { $fnma(self.0, a.0, b.0) })
                }
                #[inline(always)]
                fn fms(self, a: Self, b: Self) -> Self {
                    $name(unsafe { $fms(self.0, a.0, b.0) })
                }
                #[inline(always)]
                fn sqrt(self) -> Self {
                    $name(unsafe { $sqrt(self.0) })
                }
                #[inline(always)]
                fn min(self, o: Self) -> Self {
                    $name(unsafe { $min(self.0, o.0) })
                }
                #[inline(always)]
                fn max(self, o: Self) -> Self {
                    $name(unsafe { $max(self.0, o.0) })
                }
                #[inline(always)]
                fn gt(self, o: Self) -> Self {
                    $name(unsafe { $cmp::<_CMP_GT_OQ>(self.0, o.0) })
                }
                #[inline(always)]
                fn ge(self, o: Self) -> Self {
                    $name(unsafe { $cmp::<_CMP_GE_OQ>(self.0, o.0) })
                }
                #[inline(always)]
                fn and(self, o: Self) -> Self {
                    $name(unsafe { $and(self.0, o.0) })
                }
                #[inline(always)]
                fn and_not(self, m: Self) -> Self {
                    $name(unsafe { $andnot(m.0, self.0) })
                }
                #[inline(always)]
                fn xor(self, o: Self) -> Self {
                    $name(unsafe { $xor(self.0, o.0) })
                }
                #[inline(always)]
                fn select(self, m: Self, o: Self) -> Self {
                    $name(unsafe { $blend(o.0, self.0, m.0) })
                }
                #[inline(always)]
                fn round(self) -> Self {
                    $name(unsafe { $round::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(self.0) })
                }
                #[inline(always)]
                fn last(self) -> Self {
                    $name(unsafe { $last(self.0) })
                }
                #[inline(always)]
                fn bits(self) -> u32 {
                    unsafe { $movemask(self.0) as u32 }
                }
                #[inline(always)]
                fn range(self) -> ($s, $s) {
                    unsafe { $range(self.0) }
                }
                #[inline(always)]
                fn equal_keys(self, o: Self, shift: u32) -> Option<i64> {
                    unsafe {
                        let n = _mm_cvtsi32_si128(shift as i32);
                        let a = $srl($cast(self.0), n);
                        let b = $srl($cast(o.0), n);
                        let first = $first(a);
                        let same = _mm256_and_si256($eq(a, first), $eq(b, first));
                        if $movemask($castback(same)) == (1 << $n) - 1 {
                            Some($low(_mm256_castsi256_si128(a)) as i64)
                        } else {
                            None
                        }
                    }
                }
            }
        };
    }
    avx_vector!(
        F64x4, f64, __m256d, 4, _mm256_round_pd, _mm256_set1_pd, _mm256_setr_pd(0.0, 1.0, 2.0, 3.0), _mm256_loadu_pd, _mm256_storeu_pd,
        _mm256_add_pd, _mm256_sub_pd, _mm256_mul_pd, _mm256_div_pd, _mm256_fmadd_pd, _mm256_fnmadd_pd, _mm256_fmsub_pd,
        _mm256_sqrt_pd, _mm256_min_pd, _mm256_max_pd, _mm256_cmp_pd, _mm256_and_pd, _mm256_andnot_pd, _mm256_xor_pd,
        _mm256_blendv_pd, _mm256_movemask_pd, _mm256_permute4x64_pd::<0xff>, _mm256_castpd_si256, _mm256_castsi256_pd,
        _mm256_srl_epi64, _mm256_permute4x64_epi64::<0>, _mm256_cmpeq_epi64, _mm_cvtsi128_si64, range_pd
    );
    avx_vector!(
        F32x8, f32, __m256, 8, _mm256_round_ps, _mm256_set1_ps, _mm256_setr_ps(0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0), _mm256_loadu_ps,
        _mm256_storeu_ps, _mm256_add_ps, _mm256_sub_ps, _mm256_mul_ps, _mm256_div_ps, _mm256_fmadd_ps, _mm256_fnmadd_ps,
        _mm256_fmsub_ps, _mm256_sqrt_ps, _mm256_min_ps, _mm256_max_ps, _mm256_cmp_ps, _mm256_and_ps, _mm256_andnot_ps,
        _mm256_xor_ps, _mm256_blendv_ps, _mm256_movemask_ps, last_ps, _mm256_castps_si256, _mm256_castsi256_ps,
        _mm256_srl_epi32, first_epi32, _mm256_cmpeq_epi32, _mm_cvtsi128_si32, range_ps
    );
    #[inline(always)]
    unsafe fn range_pd(x: __m256d) -> (f64, f64) {
        unsafe {
            let (a, b) = (_mm256_castpd256_pd128(x), _mm256_extractf128_pd::<1>(x));
            let (lo, hi) = (_mm_min_pd(a, b), _mm_max_pd(a, b));
            let (lo, hi) = (_mm_min_sd(lo, _mm_unpackhi_pd(lo, lo)), _mm_max_sd(hi, _mm_unpackhi_pd(hi, hi)));
            (_mm_cvtsd_f64(lo), _mm_cvtsd_f64(hi))
        }
    }
    #[inline(always)]
    unsafe fn range_ps(x: __m256) -> (f32, f32) {
        unsafe {
            let (a, b) = (_mm256_castps256_ps128(x), _mm256_extractf128_ps::<1>(x));
            let (lo, hi) = (_mm_min_ps(a, b), _mm_max_ps(a, b));
            let (lo, hi) = (_mm_min_ps(lo, _mm_movehl_ps(lo, lo)), _mm_max_ps(hi, _mm_movehl_ps(hi, hi)));
            let (lo, hi) = (_mm_min_ss(lo, _mm_movehdup_ps(lo)), _mm_max_ss(hi, _mm_movehdup_ps(hi)));
            (_mm_cvtss_f32(lo), _mm_cvtss_f32(hi))
        }
    }
    #[inline(always)]
    unsafe fn last_ps(x: __m256) -> __m256 {
        unsafe { _mm256_permutevar8x32_ps(x, _mm256_set1_epi32(7)) }
    }
    #[inline(always)]
    unsafe fn first_epi32(x: __m256i) -> __m256i {
        unsafe { _mm256_broadcastd_epi32(_mm256_castsi256_si128(x)) }
    }
}

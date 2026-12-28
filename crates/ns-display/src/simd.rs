//! Eight f32 at a time, with or without AVX2.
//!
//! `load` and `store` check their bounds in debug builds only: the checks cost more than
//! the arithmetic. `engine` states the length of every line it passes, and the tests run the whole
//! operator with the checks on.

pub trait Simd: Copy {
    fn splat(v: f32) -> Self;
    fn load(s: &[f32], i: usize) -> Self;
    fn store(self, s: &mut [f32], i: usize);
    fn add(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
    /// `self * b + c`
    fn madd(self, b: Self, c: Self) -> Self;
    /// `a0 b0 a1 b1 .. a3 b3` and `a4 b4 .. a7 b7`
    fn interleave(a: Self, b: Self) -> (Self, Self);
}

#[derive(Clone, Copy)]
pub struct Plain([f32; 8]);

impl Simd for Plain {
    #[inline(always)]
    fn splat(v: f32) -> Self {
        Plain([v; 8])
    }
    #[inline(always)]
    fn load(s: &[f32], i: usize) -> Self {
        Plain(s[i..i + 8].try_into().unwrap())
    }
    #[inline(always)]
    fn store(self, s: &mut [f32], i: usize) {
        s[i..i + 8].copy_from_slice(&self.0);
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        Plain(std::array::from_fn(|k| self.0[k] + o.0[k]))
    }
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        Plain(std::array::from_fn(|k| self.0[k] * o.0[k]))
    }
    #[inline(always)]
    fn madd(self, b: Self, c: Self) -> Self {
        Plain(std::array::from_fn(|k| self.0[k] * b.0[k] + c.0[k]))
    }
    #[inline(always)]
    fn interleave(a: Self, b: Self) -> (Self, Self) {
        let f = |s: usize| Plain(std::array::from_fn(|k| if k % 2 == 0 { a.0[s + k / 2] } else { b.0[s + k / 2] }));
        (f(0), f(4))
    }
}

/// Only constructed inside functions compiled for AVX2 and FMA, after detection.
#[cfg(target_arch = "x86_64")]
#[derive(Clone, Copy)]
pub struct Avx(std::arch::x86_64::__m256);

#[cfg(target_arch = "x86_64")]
impl Simd for Avx {
    #[inline(always)]
    fn splat(v: f32) -> Self {
        // SAFETY: see the type; the same holds for every block below.
        unsafe { Avx(std::arch::x86_64::_mm256_set1_ps(v)) }
    }
    #[inline(always)]
    fn load(s: &[f32], i: usize) -> Self {
        debug_assert!(i + 8 <= s.len(), "load of {i}..{} from {}", i + 8, s.len());
        // SAFETY: the caller keeps `i + 8 <= s.len()`; unaligned load.
        unsafe { Avx(std::arch::x86_64::_mm256_loadu_ps(s.as_ptr().add(i))) }
    }
    #[inline(always)]
    fn store(self, s: &mut [f32], i: usize) {
        debug_assert!(i + 8 <= s.len(), "store to {i}..{} of {}", i + 8, s.len());
        // SAFETY: the caller keeps `i + 8 <= s.len()`; unaligned store.
        unsafe { std::arch::x86_64::_mm256_storeu_ps(s.as_mut_ptr().add(i), self.0) }
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        unsafe { Avx(std::arch::x86_64::_mm256_add_ps(self.0, o.0)) }
    }
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        unsafe { Avx(std::arch::x86_64::_mm256_mul_ps(self.0, o.0)) }
    }
    #[inline(always)]
    fn madd(self, b: Self, c: Self) -> Self {
        unsafe { Avx(std::arch::x86_64::_mm256_fmadd_ps(self.0, b.0, c.0)) }
    }
    #[inline(always)]
    fn interleave(a: Self, b: Self) -> (Self, Self) {
        use std::arch::x86_64::*;
        unsafe {
            let (l, h) = (_mm256_unpacklo_ps(a.0, b.0), _mm256_unpackhi_ps(a.0, b.0));
            (Avx(_mm256_permute2f128_ps::<0x20>(l, h)), Avx(_mm256_permute2f128_ps::<0x31>(l, h)))
        }
    }
}

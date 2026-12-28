//! Four-lane vectors. One kernel source, two instantiations: AVX2+FMA and a
//! portable one that uses the same operation order (with `mul_add`), so both
//! give identical bits.

pub trait Vector: Copy {
    fn splat(x: f64) -> Self;
    fn load(x: &[f64; 4]) -> Self;
    fn store(self, x: &mut [f64; 4]);
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
    fn div(self, o: Self) -> Self;
    /// `self * a + b`
    fn fma(self, a: Self, b: Self) -> Self;
    /// `b - self * a`
    fn fnma(self, a: Self, b: Self) -> Self;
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
    /// Sign bits of the lanes.
    fn bits(self) -> u32;
    /// `(bits(lane) >> shift) - base` for each lane.
    fn key(self, shift: u32, base: i64) -> [i64; 4];
}

#[derive(Copy, Clone)]
pub struct Portable([f64; 4]);

macro_rules! zip {
    ($a:expr, $b:expr, $f:expr) => {{
        let (a, b) = ($a.0, $b.0);
        Portable([$f(a[0], b[0]), $f(a[1], b[1]), $f(a[2], b[2]), $f(a[3], b[3])])
    }};
}
fn mask(b: bool) -> f64 {
    f64::from_bits(if b { u64::MAX } else { 0 })
}

impl Vector for Portable {
    fn splat(x: f64) -> Self {
        Portable([x; 4])
    }
    fn load(x: &[f64; 4]) -> Self {
        Portable(*x)
    }
    fn store(self, x: &mut [f64; 4]) {
        *x = self.0
    }
    fn add(self, o: Self) -> Self {
        zip!(self, o, |a, b| a + b)
    }
    fn sub(self, o: Self) -> Self {
        zip!(self, o, |a, b| a - b)
    }
    fn mul(self, o: Self) -> Self {
        zip!(self, o, |a, b| a * b)
    }
    fn div(self, o: Self) -> Self {
        zip!(self, o, |a, b| a / b)
    }
    fn fma(self, a: Self, b: Self) -> Self {
        Portable([0, 1, 2, 3].map(|i| self.0[i].mul_add(a.0[i], b.0[i])))
    }
    fn fnma(self, a: Self, b: Self) -> Self {
        Portable([0, 1, 2, 3].map(|i| (-self.0[i]).mul_add(a.0[i], b.0[i])))
    }
    fn sqrt(self) -> Self {
        Portable(self.0.map(f64::sqrt))
    }
    fn min(self, o: Self) -> Self {
        zip!(self, o, |a: f64, b: f64| if a < b { a } else { b })
    }
    fn max(self, o: Self) -> Self {
        zip!(self, o, |a: f64, b: f64| if a > b { a } else { b })
    }
    fn gt(self, o: Self) -> Self {
        zip!(self, o, |a, b| mask(a > b))
    }
    fn ge(self, o: Self) -> Self {
        zip!(self, o, |a, b| mask(a >= b))
    }
    fn and(self, o: Self) -> Self {
        zip!(self, o, |a: f64, b: f64| f64::from_bits(a.to_bits() & b.to_bits()))
    }
    fn and_not(self, m: Self) -> Self {
        zip!(self, m, |a: f64, b: f64| f64::from_bits(a.to_bits() & !b.to_bits()))
    }
    fn xor(self, o: Self) -> Self {
        zip!(self, o, |a: f64, b: f64| f64::from_bits(a.to_bits() ^ b.to_bits()))
    }
    fn select(self, m: Self, o: Self) -> Self {
        Portable([0, 1, 2, 3].map(|i| if m.0[i].to_bits() >> 63 == 1 { self.0[i] } else { o.0[i] }))
    }
    fn bits(self) -> u32 {
        (0..4).map(|i| ((self.0[i].to_bits() >> 63) as u32) << i).sum()
    }
    fn key(self, shift: u32, base: i64) -> [i64; 4] {
        self.0.map(|x| (x.to_bits() >> shift) as i64 - base)
    }
}

#[cfg(target_arch = "x86_64")]
pub mod avx {
    use super::Vector;
    use std::arch::x86_64::*;

    /// Only constructed inside functions compiled with `avx2,fma` and entered
    /// after a runtime check (`frame.rs`), which is what makes the intrinsics sound.
    #[derive(Copy, Clone)]
    pub struct Avx(__m256d);

    macro_rules! op {
        ($e:expr) => {
            // SAFETY: see the type's documentation.
            Avx(unsafe { $e })
        };
    }
    impl Vector for Avx {
        #[inline(always)]
        fn splat(x: f64) -> Self {
            op!(_mm256_set1_pd(x))
        }
        #[inline(always)]
        fn load(x: &[f64; 4]) -> Self {
            op!(_mm256_loadu_pd(x.as_ptr()))
        }
        #[inline(always)]
        fn store(self, x: &mut [f64; 4]) {
            // SAFETY: x has room for four doubles.
            unsafe { _mm256_storeu_pd(x.as_mut_ptr(), self.0) }
        }
        #[inline(always)]
        fn add(self, o: Self) -> Self {
            op!(_mm256_add_pd(self.0, o.0))
        }
        #[inline(always)]
        fn sub(self, o: Self) -> Self {
            op!(_mm256_sub_pd(self.0, o.0))
        }
        #[inline(always)]
        fn mul(self, o: Self) -> Self {
            op!(_mm256_mul_pd(self.0, o.0))
        }
        #[inline(always)]
        fn div(self, o: Self) -> Self {
            op!(_mm256_div_pd(self.0, o.0))
        }
        #[inline(always)]
        fn fma(self, a: Self, b: Self) -> Self {
            op!(_mm256_fmadd_pd(self.0, a.0, b.0))
        }
        #[inline(always)]
        fn fnma(self, a: Self, b: Self) -> Self {
            op!(_mm256_fnmadd_pd(self.0, a.0, b.0))
        }
        #[inline(always)]
        fn sqrt(self) -> Self {
            op!(_mm256_sqrt_pd(self.0))
        }
        #[inline(always)]
        fn min(self, o: Self) -> Self {
            op!(_mm256_min_pd(self.0, o.0))
        }
        #[inline(always)]
        fn max(self, o: Self) -> Self {
            op!(_mm256_max_pd(self.0, o.0))
        }
        #[inline(always)]
        fn gt(self, o: Self) -> Self {
            op!(_mm256_cmp_pd::<_CMP_GT_OQ>(self.0, o.0))
        }
        #[inline(always)]
        fn ge(self, o: Self) -> Self {
            op!(_mm256_cmp_pd::<_CMP_GE_OQ>(self.0, o.0))
        }
        #[inline(always)]
        fn and(self, o: Self) -> Self {
            op!(_mm256_and_pd(self.0, o.0))
        }
        #[inline(always)]
        fn and_not(self, m: Self) -> Self {
            op!(_mm256_andnot_pd(m.0, self.0))
        }
        #[inline(always)]
        fn xor(self, o: Self) -> Self {
            op!(_mm256_xor_pd(self.0, o.0))
        }
        #[inline(always)]
        fn select(self, m: Self, o: Self) -> Self {
            op!(_mm256_blendv_pd(o.0, self.0, m.0))
        }
        #[inline(always)]
        fn bits(self) -> u32 {
            // SAFETY: as above.
            unsafe { _mm256_movemask_pd(self.0) as u32 }
        }
        #[inline(always)]
        fn key(self, shift: u32, base: i64) -> [i64; 4] {
            let mut out = [0i64; 4];
            // SAFETY: as above; out has room for four i64.
            unsafe {
                let k = _mm256_srl_epi64(_mm256_castpd_si256(self.0), _mm_cvtsi32_si128(shift as i32));
                let k = _mm256_sub_epi64(k, _mm256_set1_epi64x(base));
                _mm256_storeu_si256(out.as_mut_ptr().cast(), k);
            }
            out
        }
    }
}

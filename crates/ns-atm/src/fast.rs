//! Elementary functions on four lanes (AVX2 + FMA) for the hot path of `patch`: series with argument reduction.
use std::arch::x86_64::*;
use std::f64::consts::{FRAC_2_PI, LN_2};

macro_rules! horner4 {
    ($z:expr; $a:expr $(, $b:expr)*) => {{
        let p = _mm256_set1_pd($a);
        $(let p = _mm256_fmadd_pd(p, $z, _mm256_set1_pd($b));)*
        p
    }};
}
macro_rules! horner {
    ($z:expr; $a:expr $(, $b:expr)*) => {{
        let p: f64 = $a;
        $(let p = p.mul_add($z, $b);)*
        p
    }};
}

/// Natural logarithm of positive normal numbers, absolute error < 3e-11: x = 2^e m, m in [1/sqrt2, sqrt2),
/// ln m = 2 atanh((m-1)/(m+1)).
#[inline]
#[target_feature(enable = "avx2,fma")]
pub fn ln4(x: __m256d) -> __m256d {
    let bits = _mm256_castpd_si256(x);
    // subtracting the bit pattern of 1/sqrt2 puts the mantissa into [1/sqrt2, sqrt2)
    let off = _mm256_set1_epi64x(0x3fe6_a09e_667f_3bcd);
    let t = _mm256_sub_epi64(bits, off);
    let e = _mm256_srli_epi64(_mm256_add_epi64(t, _mm256_set1_epi64x(1024 << 52)), 52);
    let ed = _mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(e, _mm256_set1_epi64x(0x4330_0000_0000_0000))), _mm256_set1_pd(4503599627370496.0 + 1024.0));
    let m = _mm256_castsi256_pd(_mm256_add_epi64(_mm256_and_si256(t, _mm256_set1_epi64x(0x000f_ffff_ffff_ffff)), off));
    let one = _mm256_set1_pd(1.0);
    let s = _mm256_div_pd(_mm256_sub_pd(m, one), _mm256_add_pd(m, one));
    let z = _mm256_mul_pd(s, s);
    let p = horner4!(z; 1.0 / 11.0, 1.0 / 9.0, 1.0 / 7.0, 1.0 / 5.0, 1.0 / 3.0, 1.0);
    let s2 = _mm256_add_pd(s, s);
    _mm256_fmadd_pd(ed, _mm256_set1_pd(LN_2), _mm256_mul_pd(p, s2))
}

/// exp for |x| <= 700, relative error < 2e-11.
#[inline]
#[target_feature(enable = "avx2,fma")]
pub fn exp4(x: __m256d) -> __m256d {
    let n = _mm256_round_pd::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(_mm256_mul_pd(x, _mm256_set1_pd(1.0 / LN_2)));
    // ln 2 in two parts
    let r = _mm256_fnmadd_pd(n, _mm256_set1_pd(6.931_471_803_691_238_2e-1), x);
    let r = _mm256_fnmadd_pd(n, _mm256_set1_pd(1.908_214_929_270_587_7e-10), r);
    let p = horner4!(r; 1.0 / 362_880.0, 1.0 / 40_320.0, 1.0 / 5_040.0, 1.0 / 720.0, 1.0 / 120.0, 1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0, 1.0);
    // 2^n through the exponent bits
    let i = _mm256_castpd_si256(_mm256_add_pd(n, _mm256_set1_pd(6_755_399_441_055_744.0 + 1023.0)));
    _mm256_mul_pd(p, _mm256_castsi256_pd(_mm256_slli_epi64(i, 52)))
}

/// (sin x, cos x) for |x| <= 1e5.
#[inline]
#[target_feature(enable = "avx2,fma")]
pub fn sincos(x: f64) -> (f64, f64) {
    let q = (x * FRAC_2_PI).round_ties_even();
    // pi/2 in two parts
    let r = q.mul_add(-6.123_233_995_736_766e-17, q.mul_add(-1.570_796_326_794_896_6, x));
    let z = r * r;
    let s = horner!(z; -1.0 / 1_307_674_368_000.0, 1.0 / 6_227_020_800.0, -1.0 / 39_916_800.0, 1.0 / 362_880.0, -1.0 / 5_040.0, 1.0 / 120.0, -1.0 / 6.0);
    let s = (s * z).mul_add(r, r);
    let c = horner!(z; 1.0 / 20_922_789_888_000.0, -1.0 / 87_178_291_200.0, 1.0 / 479_001_600.0, -1.0 / 3_628_800.0, 1.0 / 40_320.0, -1.0 / 720.0, 1.0 / 24.0, -0.5, 1.0);
    match q as i64 & 3 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

/// (sin x, cos x) on four lanes, |x| <= 1e5.
#[inline]
#[target_feature(enable = "avx2,fma")]
pub fn sincos4(x: __m256d) -> (__m256d, __m256d) {
    let q = _mm256_round_pd::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(_mm256_mul_pd(x, _mm256_set1_pd(FRAC_2_PI)));
    let r = _mm256_fnmadd_pd(q, _mm256_set1_pd(1.570_796_326_794_896_6), x);
    let r = _mm256_fnmadd_pd(q, _mm256_set1_pd(6.123_233_995_736_766e-17), r);
    let z = _mm256_mul_pd(r, r);
    let s = horner4!(z; -1.0 / 1_307_674_368_000.0, 1.0 / 6_227_020_800.0, -1.0 / 39_916_800.0, 1.0 / 362_880.0, -1.0 / 5_040.0, 1.0 / 120.0, -1.0 / 6.0);
    let s = _mm256_fmadd_pd(_mm256_mul_pd(s, z), r, r);
    let c = horner4!(z; 1.0 / 20_922_789_888_000.0, -1.0 / 87_178_291_200.0, 1.0 / 479_001_600.0, -1.0 / 3_628_800.0, 1.0 / 40_320.0, -1.0 / 720.0, 1.0 / 24.0, -0.5, 1.0);
    // the quadrant in the lowest bits: odd exchanges sin and cos, 2 and 3 change the sign of sin, 1 and 2 that of cos
    let i = _mm256_castpd_si256(_mm256_add_pd(q, _mm256_set1_pd(6_755_399_441_055_744.0)));
    let swap = _mm256_castsi256_pd(_mm256_slli_epi64::<63>(i));
    let two = _mm256_set1_epi64x(2);
    let ss = _mm256_castsi256_pd(_mm256_slli_epi64::<62>(_mm256_and_si256(i, two)));
    let sc = _mm256_castsi256_pd(_mm256_slli_epi64::<62>(_mm256_and_si256(_mm256_add_epi64(i, _mm256_set1_epi64x(1)), two)));
    (_mm256_xor_pd(_mm256_blendv_pd(s, c, swap), ss), _mm256_xor_pd(_mm256_blendv_pd(c, s, swap), sc))
}

#[inline]
#[target_feature(enable = "avx2,fma")]
pub fn lanes(x: __m256d) -> [f64; 4] {
    let mut o = [0.0; 4];
    unsafe { _mm256_storeu_pd(o.as_mut_ptr(), x) };
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;
    #[target_feature(enable = "avx2,fma")]
    fn call(x: [f64; 4], f: fn(__m256d) -> __m256d) -> [f64; 4] {
        lanes(f(_mm256_setr_pd(x[0], x[1], x[2], x[3])))
    }
    proptest! {
        #![proptest_config(ProptestConfig::with_cases(2000))]
        #[test]
        fn ln_and_exp_agree_with_the_standard_library(a in -690.0f64..690.0, b in 0.3f64..3.0, c in -1e-3f64..1e-3) {
            crate::simd::assert_cpu();
            let x = [a.exp(), b, 1.0 + c, a];
            let l = unsafe { call([x[0], x[1], x[2], 1.0], |v| ln4(v)) };
            for i in 0..3 {
                prop_assert!((l[i] - x[i].ln()).abs() < 3e-11, "ln {} = {} not {}", x[i], l[i], x[i].ln());
            }
            prop_assert_eq!(l[3], 0.0);
            let e = unsafe { call([a, b, c, 0.0], |v| exp4(v)) };
            for (i, v) in [a, b, c, 0.0].into_iter().enumerate() {
                prop_assert!((e[i] / v.exp() - 1.0).abs() < 2e-11, "exp {v} = {} not {}", e[i], v.exp());
            }
        }
        #[test]
        fn four_lanes_of_sincos_agree_with_the_standard_library(x in prop::array::uniform4(prop_oneof![-10.0f64..10.0, -1e5f64..1e5])) {
            let s = unsafe { call(x, |v| unsafe { sincos4(v).0 }) };
            let c = unsafe { call(x, |v| unsafe { sincos4(v).1 }) };
            for i in 0..4 {
                let (e, f) = x[i].sin_cos();
                prop_assert!((s[i] - e).abs() < 2e-14 && (c[i] - f).abs() < 2e-14, "sincos {}: {} {} expected {e} {f}", x[i], s[i], c[i]);
            }
        }
        #[test]
        fn sincos_agrees_with_the_standard_library(x in prop_oneof![-10.0f64..10.0, -1e5f64..1e5]) {
            crate::simd::assert_cpu();
            let (s, c) = unsafe { sincos(x) };
            let tol = 1e-15 + 1e-16 * x.abs();
            prop_assert!((s - x.sin()).abs() < tol.max(4e-15) && (c - x.cos()).abs() < tol.max(4e-15), "{x}: {s} {c} not {} {}", x.sin(), x.cos());
        }
    }
}

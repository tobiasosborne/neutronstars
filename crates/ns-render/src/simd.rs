//! Eight-lane f32 kernels for the spectral loops. The arithmetic (order and
//! fused operations) is the same with and without AVX2, so are the results.

/// Both back ends offer the same operations. Comparisons give all-ones or
/// all-zeros lanes (false for NaN); `select(m, a, b)` takes `a` where `m`.
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod avx {
    // Safety, for the whole module: AVX2 and FMA are compile-time features
    // here, and loads and stores go through references to whole arrays.
    use std::arch::x86_64::*;
    #[derive(Clone, Copy)]
    pub struct F8(__m256);
    macro_rules! binary {
        ($($name:ident $op:ident),*) => {$(
            #[inline(always)]
            pub fn $name(self, b: F8) -> F8 {
                unsafe { F8($op(self.0, b.0)) }
            }
        )*};
    }
    impl F8 {
        binary!(mul _mm256_mul_ps, add _mm256_add_ps, sub _mm256_sub_ps, div _mm256_div_ps, min _mm256_min_ps, max _mm256_max_ps, and _mm256_and_ps);
        #[inline(always)]
        pub fn splat(v: f32) -> F8 {
            unsafe { F8(_mm256_set1_ps(v)) }
        }
        #[inline(always)]
        pub fn load(v: &[f32; 8]) -> F8 {
            unsafe { F8(_mm256_loadu_ps(v.as_ptr())) }
        }
        #[inline(always)]
        pub fn store(self, o: &mut [f32; 8]) {
            unsafe { _mm256_storeu_ps(o.as_mut_ptr(), self.0) }
        }
        /// Four values, then four zeros.
        #[inline(always)]
        pub fn load4(v: &[f32; 4]) -> F8 {
            unsafe { F8(_mm256_zextps128_ps256(_mm_loadu_ps(v.as_ptr()))) }
        }
        /// The lower four lanes.
        #[inline(always)]
        pub fn store4(self, o: &mut [f32; 4]) {
            unsafe { _mm_storeu_ps(o.as_mut_ptr(), _mm256_castps256_ps128(self.0)) }
        }
        /// The lower four lanes twice.
        #[inline(always)]
        pub fn twice(self) -> F8 {
            unsafe { F8(_mm256_permute2f128_ps::<0>(self.0, self.0)) }
        }
        /// Four times `a`, four times `b`.
        #[inline(always)]
        pub fn halves(a: f32, b: f32) -> F8 {
            unsafe { F8(_mm256_insertf128_ps::<1>(_mm256_castps128_ps256(_mm_set1_ps(a)), _mm_set1_ps(b))) }
        }
        /// self * b + c, one rounding.
        #[inline(always)]
        pub fn mul_add(self, b: F8, c: F8) -> F8 {
            unsafe { F8(_mm256_fmadd_ps(self.0, b.0, c.0)) }
        }
        #[inline(always)]
        pub fn sqrt(self) -> F8 {
            unsafe { F8(_mm256_sqrt_ps(self.0)) }
        }
        #[inline(always)]
        pub fn floor(self) -> F8 {
            unsafe { F8(_mm256_floor_ps(self.0)) }
        }
        #[inline(always)]
        pub fn lt(self, b: F8) -> F8 {
            unsafe { F8(_mm256_cmp_ps::<_CMP_LT_OQ>(self.0, b.0)) }
        }
        #[inline(always)]
        pub fn select(self, a: F8, b: F8) -> F8 {
            unsafe { F8(_mm256_blendv_ps(b.0, a.0, self.0)) }
        }
        /// Sign bits, lane 0 lowest.
        #[inline(always)]
        pub fn bits(self) -> u8 {
            unsafe { _mm256_movemask_ps(self.0) as u8 }
        }
        /// Whole numbers in the range of i32.
        #[inline(always)]
        pub fn store_int(self, o: &mut [i32; 8]) {
            unsafe { _mm256_storeu_si256(o.as_mut_ptr().cast(), _mm256_cvttps_epi32(self.0)) }
        }
    }
}

#[cfg(any(test, not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))))]
mod plain {
    use std::array::from_fn;
    #[derive(Clone, Copy)]
    pub struct F8([f32; 8]);
    const MASK: [f32; 2] = [0.0, f32::from_bits(u32::MAX)];
    impl F8 {
        pub fn splat(v: f32) -> F8 {
            F8([v; 8])
        }
        pub fn load(v: &[f32; 8]) -> F8 {
            F8(*v)
        }
        pub fn store(self, o: &mut [f32; 8]) {
            *o = self.0
        }
        pub fn load4(v: &[f32; 4]) -> F8 {
            F8(from_fn(|i| if i < 4 { v[i] } else { 0.0 }))
        }
        pub fn store4(self, o: &mut [f32; 4]) {
            o.copy_from_slice(&self.0[..4])
        }
        pub fn twice(self) -> F8 {
            F8(from_fn(|i| self.0[i % 4]))
        }
        pub fn halves(a: f32, b: f32) -> F8 {
            F8(from_fn(|i| if i < 4 { a } else { b }))
        }
        pub fn mul(self, b: F8) -> F8 {
            F8(from_fn(|i| self.0[i] * b.0[i]))
        }
        pub fn add(self, b: F8) -> F8 {
            F8(from_fn(|i| self.0[i] + b.0[i]))
        }
        pub fn sub(self, b: F8) -> F8 {
            F8(from_fn(|i| self.0[i] - b.0[i]))
        }
        pub fn div(self, b: F8) -> F8 {
            F8(from_fn(|i| self.0[i] / b.0[i]))
        }
        pub fn mul_add(self, b: F8, c: F8) -> F8 {
            F8(from_fn(|i| self.0[i].mul_add(b.0[i], c.0[i])))
        }
        pub fn min(self, b: F8) -> F8 {
            F8(from_fn(|i| if self.0[i] < b.0[i] { self.0[i] } else { b.0[i] }))
        }
        pub fn max(self, b: F8) -> F8 {
            F8(from_fn(|i| if self.0[i] > b.0[i] { self.0[i] } else { b.0[i] }))
        }
        pub fn and(self, b: F8) -> F8 {
            F8(from_fn(|i| f32::from_bits(self.0[i].to_bits() & b.0[i].to_bits())))
        }
        pub fn sqrt(self) -> F8 {
            F8(self.0.map(f32::sqrt))
        }
        pub fn floor(self) -> F8 {
            F8(self.0.map(f32::floor))
        }
        pub fn lt(self, b: F8) -> F8 {
            F8(from_fn(|i| MASK[(self.0[i] < b.0[i]) as usize]))
        }
        pub fn select(self, a: F8, b: F8) -> F8 {
            F8(from_fn(|i| if self.0[i].is_sign_negative() { a.0[i] } else { b.0[i] }))
        }
        pub fn bits(self) -> u8 {
            (0..8).fold(0, |m, i| m | (self.0[i].is_sign_negative() as u8) << i)
        }
        pub fn store_int(self, o: &mut [i32; 8]) {
            *o = self.0.map(|v| v as i32)
        }
    }
}
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
pub use avx::F8;
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma")))]
pub use plain::F8;

/// Bands per pixel are 4 or a multiple of 8; this is the number of `lane`
/// groups they take.
pub const fn groups<const NB: usize>() -> usize {
    assert!(NB == 4 || NB % 8 == 0);
    NB.div_ceil(8)
}
/// Lane group `c` of a band array.
#[inline(always)]
pub fn lane<const NB: usize>(v: &[f32; NB], c: usize) -> F8 {
    if NB == 4 { F8::load4(v[..4].try_into().unwrap()) } else { F8::load(v[8 * c..8 * c + 8].try_into().unwrap()) }
}
#[inline(always)]
pub fn put<const NB: usize>(v: &mut [f32; NB], c: usize, x: F8) {
    if NB == 4 { x.store4((&mut v[..4]).try_into().unwrap()) } else { x.store((&mut v[8 * c..8 * c + 8]).try_into().unwrap()) }
}
/// sum_k w[k] v[k], in that order.
#[inline(always)]
pub fn blend<const NB: usize, const K: usize>(v: [&[f32; NB]; K], w: [f32; K]) -> [f32; NB] {
    let mut o = [0f32; NB];
    for c in 0..groups::<NB>() {
        let mut s = lane(v[0], c).mul(F8::splat(w[0]));
        for k in 1..K {
            s = lane(v[k], c).mul_add(F8::splat(w[k]), s);
        }
        put(&mut o, c, s);
    }
    o
}
/// o += k v
#[inline(always)]
pub fn axpy<const NB: usize>(o: &mut [f32; NB], v: &[f32; NB], k: f32) {
    let k = F8::splat(k);
    for c in 0..groups::<NB>() {
        let s = lane(v, c).mul_add(k, lane(o, c));
        put(o, c, s);
    }
}
#[inline(always)]
pub fn scaled<const NB: usize>(v: &[f32; NB], k: f32) -> [f32; NB] {
    let mut o = [0f32; NB];
    let k = F8::splat(k);
    for c in 0..groups::<NB>() {
        put(&mut o, c, lane(v, c).mul(k));
    }
    o
}

/// (smallest value, all finite) of a buffer. The smallest is NaN-blind; the
/// flag is not: x * 0 is NaN for NaN and infinity.
pub fn survey(v: &[f32]) -> (f32, bool) {
    let (mut lo, mut z) = (F8::splat(f32::INFINITY), F8::splat(0.0));
    let (c, r) = v.as_chunks::<8>();
    for c in c {
        let x = F8::load(c);
        lo = x.min(lo);
        z = x.mul_add(F8::splat(0.0), z);
    }
    let (mut a, mut b) = ([0f32; 8], [0f32; 8]);
    lo.store(&mut a);
    z.store(&mut b);
    (a.iter().chain(r).copied().fold(f32::INFINITY, f32::min), b.iter().chain(r).all(|v| v.is_finite()))
}

#[cfg(all(test, target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod tests {
    use super::{avx, plain};
    use crate::mock::uniform;

    /// Every operation of the two back ends, on numbers of both signs,
    /// denormals, zeros, infinities and NaN, bit for bit.
    #[test]
    fn back_ends_agree() {
        let odd = [0.0, -0.0, f32::INFINITY, f32::NEG_INFINITY, f32::NAN, 1e-40, -1e-40, f32::MAX];
        let mut n = 0u64;
        for round in 0..4000u64 {
            let v = |k: u64| -> [f32; 8] {
                std::array::from_fn(|i| {
                    let u = |j: u64| uniform(7, round * 128 + k * 32 + i as u64 * 4 + j);
                    if round % 4 == 0 && u(0) < 0.3 {
                        odd[(u(1) * 8.0) as usize]
                    } else {
                        ((u(1) * 2.0 - 1.0) * (10f64).powf(u(2) * 12.0 - 6.0)) as f32
                    }
                })
            };
            let (a, b, c) = (v(0), v(1), v(2));
            macro_rules! run {
                ($m:ident) => {{
                    let (x, y, z) = ($m::F8::load(&a), $m::F8::load(&b), $m::F8::load(&c));
                    let four = |v: &[f32; 8]| $m::F8::load4(v[..4].try_into().unwrap());
                    let mut low = [0f32; 4];
                    x.store4(&mut low);
                    let list = [
                        four(&a), four(&b).twice(), $m::F8::halves(a[0], b[0]), $m::F8::load4(&low),
                        x.mul(y), x.add(y), x.sub(y), x.div(y), x.min(y), x.max(y), x.mul_add(y, z), x.sqrt(), x.floor(), x.lt(y), x.lt(y).and(y.lt(z)),
                        x.lt(y).select(y, z), x.select(y, z), $m::F8::splat(a[0]),
                    ];
                    let bits = [x.bits(), x.lt(y).bits(), y.lt(z).bits()];
                    (list.map(|v| { let mut o = [0f32; 8]; v.store(&mut o); o }), bits)
                }};
            }
            let (p, q) = (run!(avx), run!(plain));
            assert_eq!(p.1, q.1, "sign bits, round {round}");
            for (k, (p, q)) in p.0.iter().zip(&q.0).enumerate() {
                for i in 0..8 {
                    // The payload and sign of a NaN are free, except in masks.
                    let same = p[i].to_bits() == q[i].to_bits() || p[i].is_nan() && q[i].is_nan();
                    assert!(same, "operation {k}, lane {i}: {:e} and {:e} from a = {:e}, b = {:e}, c = {:e}", p[i], q[i], a[i], b[i], c[i]);
                    n += 1;
                }
            }
            let t: [f32; 8] = std::array::from_fn(|i| (uniform(13, round * 8 + i as u64) * 4000.0 - 2000.0) as f32);
            let (mut pi, mut qi) = ([0i32; 8], [0i32; 8]);
            avx::F8::load(&t).floor().store_int(&mut pi);
            plain::F8::load(&t).floor().store_int(&mut qi);
            assert_eq!(pi, qi);
        }
        println!("{n} results of AVX2 and scalar code bit-identical");
    }
}

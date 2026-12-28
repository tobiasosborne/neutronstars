//! Eight-lane f32 kernels for the spectral loops. The arithmetic (order and
//! fused operations) is the same with and without AVX2, so are the results.

#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod imp {
    use std::arch::x86_64::*;
    #[derive(Clone, Copy)]
    pub struct F8(__m256);
    impl F8 {
        #[inline(always)]
        pub fn splat(v: f32) -> F8 {
            // Safety: AVX2 and FMA are compile-time target features here.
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
        #[inline(always)]
        pub fn mul(self, b: F8) -> F8 {
            unsafe { F8(_mm256_mul_ps(self.0, b.0)) }
        }
        #[inline(always)]
        pub fn add(self, b: F8) -> F8 {
            unsafe { F8(_mm256_add_ps(self.0, b.0)) }
        }
        #[inline(always)]
        pub fn sub(self, b: F8) -> F8 {
            unsafe { F8(_mm256_sub_ps(self.0, b.0)) }
        }
        /// self * b + c, one rounding.
        #[inline(always)]
        pub fn mul_add(self, b: F8, c: F8) -> F8 {
            unsafe { F8(_mm256_fmadd_ps(self.0, b.0, c.0)) }
        }
        #[inline(always)]
        pub fn min(self, b: F8) -> F8 {
            unsafe { F8(_mm256_min_ps(self.0, b.0)) }
        }
    }
}

#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma")))]
mod imp {
    #[derive(Clone, Copy)]
    pub struct F8([f32; 8]);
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
        pub fn mul(self, b: F8) -> F8 {
            F8(std::array::from_fn(|i| self.0[i] * b.0[i]))
        }
        pub fn add(self, b: F8) -> F8 {
            F8(std::array::from_fn(|i| self.0[i] + b.0[i]))
        }
        pub fn sub(self, b: F8) -> F8 {
            F8(std::array::from_fn(|i| self.0[i] - b.0[i]))
        }
        pub fn mul_add(self, b: F8, c: F8) -> F8 {
            F8(std::array::from_fn(|i| self.0[i].mul_add(b.0[i], c.0[i])))
        }
        pub fn min(self, b: F8) -> F8 {
            F8(std::array::from_fn(|i| if self.0[i] < b.0[i] { self.0[i] } else { b.0[i] }))
        }
    }
}
pub use imp::F8;

/// Lane group `c` of a band array whose length is a multiple of 8.
#[inline(always)]
pub fn lane<const NB: usize>(v: &[f32; NB], c: usize) -> F8 {
    F8::load(v[8 * c..8 * c + 8].try_into().unwrap())
}
#[inline(always)]
pub fn put<const NB: usize>(v: &mut [f32; NB], c: usize, x: F8) {
    x.store((&mut v[8 * c..8 * c + 8]).try_into().unwrap())
}
/// sum_k w[k] v[k], in that order.
#[inline(always)]
pub fn blend<const NB: usize, const K: usize>(v: [&[f32; NB]; K], w: [f32; K]) -> [f32; NB] {
    let mut o = [0f32; NB];
    let w = w.map(F8::splat);
    for c in 0..NB / 8 {
        let mut s = lane(v[0], c).mul(w[0]);
        for k in 1..K {
            s = lane(v[k], c).mul_add(w[k], s);
        }
        put(&mut o, c, s);
    }
    o
}
/// o += k v
#[inline(always)]
pub fn axpy<const NB: usize>(o: &mut [f32; NB], v: &[f32; NB], k: f32) {
    let k = F8::splat(k);
    for c in 0..NB / 8 {
        let s = lane(v, c).mul_add(k, lane(o, c));
        put(o, c, s);
    }
}
#[inline(always)]
pub fn scaled<const NB: usize>(v: &[f32; NB], k: f32) -> [f32; NB] {
    let mut o = [0f32; NB];
    let k = F8::splat(k);
    for c in 0..NB / 8 {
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

//! Dense LU with partial pivoting, row oriented.
pub struct Lu {
    n: usize,
    a: Vec<f64>,
    p: Vec<usize>,
}

/// y -= f x
#[target_feature(enable = "avx2,fma")]
fn axpy(y: &mut [f64], f: f64, x: &[f64]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y = (-f).mul_add(*x, *y);
    }
}
#[target_feature(enable = "avx2,fma")]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = [0.0; 8];
    let k = a.len() / 8 * 8;
    for (a, b) in a[..k].chunks_exact(8).zip(b[..k].chunks_exact(8)) {
        for i in 0..8 {
            s[i] = a[i].mul_add(b[i], s[i]);
        }
    }
    let mut t = 0.0;
    for i in k..a.len() {
        t = a[i].mul_add(b[i], t);
    }
    for v in s {
        t += v;
    }
    t
}

/// Panel width of the blocked elimination.
const NB: usize = 32;
const _: () = assert!(NB % 4 == 0);

impl Lu {
    /// Factor the row-major n x n matrix `a`.
    pub fn new(a: Vec<f64>, n: usize) -> Lu {
        assert_eq!(a.len(), n * n);
        crate::simd::assert_cpu();
        unsafe { Self::factor(a, n) }
    }
    #[target_feature(enable = "avx2,fma")]
    fn factor(mut a: Vec<f64>, n: usize) -> Lu {
        let mut p: Vec<usize> = (0..n).collect();
        for k0 in (0..n).step_by(NB) {
            let k1 = (k0 + NB).min(n);
            // panel
            for k in k0..k1 {
                let mut m = k;
                for i in k + 1..n {
                    if a[i * n + k].abs() > a[m * n + k].abs() {
                        m = i;
                    }
                }
                let piv = a[m * n + k];
                assert!(piv != 0.0 && piv.is_finite(), "Lu: pivot {piv} in column {k} of {n}");
                if m != k {
                    let (x, y) = a.split_at_mut(m * n);
                    x[k * n..][..n].swap_with_slice(&mut y[..n]);
                    p.swap(k, m);
                }
                let (up, lo) = a.split_at_mut((k + 1) * n);
                let rk = &up[k * n..];
                for r in lo.chunks_exact_mut(n) {
                    let f = r[k] / piv;
                    r[k] = f;
                    axpy(&mut r[k + 1..k1], f, &rk[k + 1..k1]);
                }
            }
            // rows of U right of the panel, then the trailing matrix, four pivot rows at a time
            let (up, lo) = a.split_at_mut(k1 * n);
            for k in k0..k1 {
                let (x, y) = up.split_at_mut((k + 1) * n);
                for r in y.chunks_exact_mut(n) {
                    let f = r[k];
                    axpy(&mut r[k1..], f, &x[k * n + k1..][..n - k1]);
                }
            }
            for r in lo.chunks_exact_mut(n) {
                let (l, t) = r.split_at_mut(k1);
                // rows below the panel exist only if it is full, so its width is a multiple of four
                for k in (k0..k1).step_by(4) {
                    let [f0, f1, f2, f3] = [l[k], l[k + 1], l[k + 2], l[k + 3]];
                    let row = |i: usize| &up[(k + i) * n + k1..][..n - k1];
                    let (x0, x1, x2, x3) = (row(0), row(1), row(2), row(3));
                    let t = &mut t[..n - k1];
                    for j in 0..n - k1 {
                        t[j] = (-f3).mul_add(x3[j], (-f2).mul_add(x2[j], (-f1).mul_add(x1[j], (-f0).mul_add(x0[j], t[j]))));
                    }
                }
            }
        }
        Lu { n, a, p }
    }
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        assert_eq!(b.len(), self.n);
        unsafe { self.subst(b) }
    }
    #[target_feature(enable = "avx2,fma")]
    fn subst(&self, b: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut x: Vec<f64> = self.p.iter().map(|&i| b[i]).collect();
        for i in 0..n {
            x[i] -= dot(&self.a[i * n..][..i], &x[..i]);
        }
        for i in (0..n).rev() {
            x[i] = (x[i] - dot(&self.a[i * n + i + 1..][..n - i - 1], &x[i + 1..])) / self.a[i * n + i];
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]
        /// A x is recovered for random matrices of every size around the panel width, rows needing exchanges.
        #[test]
        fn solves_random_systems(n in 1usize..100, seed in any::<u64>()) {
            let mut s = seed | 1;
            let mut r = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
            let a: Vec<f64> = (0..n * n).map(|_| r()).collect();
            let x: Vec<f64> = (0..n).map(|_| r()).collect();
            let b: Vec<f64> = (0..n).map(|i| (0..n).map(|j| a[i * n + j] * x[j]).sum()).collect();
            let lu = Lu::new(a.clone(), n);
            // the pivot is the largest entry of its column: no multiplier exceeds one
            for i in 0..n {
                for j in 0..i {
                    prop_assert!(lu.a[i * n + j].abs() <= 1.0, "multiplier {i} {j} = {}", lu.a[i * n + j]);
                }
            }
            let y = lu.solve(&b);
            // backward stable: the residual is small whatever the condition number
            let yn = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for i in 0..n {
                let q: f64 = (0..n).map(|j| a[i * n + j] * y[j]).sum();
                prop_assert!((q - b[i]).abs() < 1e-14 * (n * n) as f64 * (1.0 + yn), "row {} residual {:e}", i, q - b[i]);
            }
        }
    }

    #[test]
    #[should_panic(expected = "pivot")]
    fn singular_matrix_is_refused() {
        Lu::new(vec![1.0, 2.0, 2.0, 4.0], 2);
    }
}

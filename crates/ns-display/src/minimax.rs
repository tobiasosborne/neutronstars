//! Linear minimax fits: minimise `max_i |sum_j A_ij x_j - 1|`.
//!
//! Lawson's iteration: weighted least squares whose weights are multiplied by the
//! residuals until the largest residuals level out. The fit only proposes coefficients.
//! Whoever uses them certifies the error on a finer set.

use rayon::prelude::*;

/// Rows scaled so that every target is 1.
pub struct Rows {
    pub n: usize,
    /// Row-major, `rows * n`.
    pub a: Vec<f64>,
}

/// Best coefficients found and the largest residual on the rows.
#[derive(Debug, Clone)]
pub struct Fit {
    pub x: Vec<f64>,
    pub max_residual: f64,
}

/// `ridge` is relative to the mean diagonal of the column-scaled normal matrix.
pub fn fit(rows: &Rows, iterations: usize, ridge: f64) -> Fit {
    let n = rows.n;
    assert!(n > 0 && rows.a.len().is_multiple_of(n), "{} numbers do not make rows of {n}", rows.a.len());
    let m = rows.a.len() / n;
    assert!(m >= n, "{m} rows for {n} unknowns");
    // Column scaling to unit maximum.
    let mut scale = vec![0.0f64; n];
    for r in rows.a.chunks_exact(n) {
        for (s, a) in scale.iter_mut().zip(r) {
            assert!(a.is_finite(), "non-finite entry in the fit matrix");
            *s = s.max(a.abs());
        }
    }
    let live: Vec<usize> = (0..n).filter(|&j| scale[j] > 0.0).collect();
    let k = live.len();
    let a: Vec<f64> = rows.a.chunks_exact(n).flat_map(|r| live.iter().map(|&j| r[j] / scale[j])).collect();
    let mut w = vec![1.0 / m as f64; m];
    let mut best = Fit { x: vec![0.0; n], max_residual: f64::INFINITY };
    for _ in 0..iterations {
        let y = weighted_least_squares(&a, k, &w, ridge);
        let e: Vec<f64> = a
            .par_chunks_exact(k)
            .map(|r| (r.iter().zip(&y).map(|(a, y)| a * y).sum::<f64>() - 1.0).abs())
            .collect();
        let max = e.iter().cloned().fold(0.0, f64::max);
        assert!(max.is_finite(), "the least-squares step diverged");
        if max < best.max_residual {
            let mut x = vec![0.0; n];
            for (&j, y) in live.iter().zip(&y) {
                x[j] = y / scale[j];
            }
            best = Fit { x, max_residual: max };
        }
        if max < 1e-14 {
            break;
        }
        // The floor keeps every row in play.
        let mut sum = 0.0;
        for (w, e) in w.iter_mut().zip(&e) {
            *w = *w * (e / max) + 1e-9 / m as f64;
            sum += *w;
        }
        w.iter_mut().for_each(|w| *w /= sum);
    }
    best
}

fn weighted_least_squares(a: &[f64], n: usize, w: &[f64], ridge: f64) -> Vec<f64> {
    let block = 512;
    let zero = || (vec![0.0; n * n], vec![0.0; n]);
    let (mut g, mut b) = a
        .par_chunks(block * n)
        .zip(w.par_chunks(block))
        .fold(zero, |(mut g, mut b), (rows, w)| {
            accumulate(rows, w, n, &mut g, &mut b);
            (g, b)
        })
        .reduce(zero, |(mut g, mut b), (g2, b2)| {
            g.iter_mut().zip(&g2).for_each(|(a, b)| *a += b);
            b.iter_mut().zip(&b2).for_each(|(a, b)| *a += b);
            (g, b)
        });
    let trace: f64 = (0..n).map(|i| g[i * n + i]).sum::<f64>() / n as f64;
    for i in 0..n {
        g[i * n + i] += ridge * trace;
    }
    cholesky_solve(&mut g, n, &mut b);
    b
}

/// Adds `sum w r r^T` (lower triangle) and `sum w r`.
fn accumulate(rows: &[f64], w: &[f64], n: usize, g: &mut [f64], b: &mut [f64]) {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
        #[target_feature(enable = "avx2,fma")]
        fn wide(rows: &[f64], w: &[f64], n: usize, g: &mut [f64], b: &mut [f64]) {
            accumulate_body::<true>(rows, w, n, g, b);
        }
        // SAFETY: both features were just detected.
        unsafe { wide(rows, w, n, g, b) };
        return;
    }
    accumulate_body::<false>(rows, w, n, g, b);
}

#[inline(always)]
fn accumulate_body<const FMA: bool>(rows: &[f64], w: &[f64], n: usize, g: &mut [f64], b: &mut [f64]) {
    let madd = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
    // Four rows at a time, to touch the matrix four times less often.
    for (r, w) in rows.chunks(4 * n).zip(w.chunks(4)) {
        for i in 0..n {
            for (r, w) in r.chunks_exact(n).zip(w) {
                b[i] += w * r[i];
            }
            let g = &mut g[i * n..i * n + i + 1];
            if w.len() == 4 {
                let (r0, r) = r.split_at(n);
                let (r1, r) = r.split_at(n);
                let (r2, r3) = r.split_at(n);
                let s = [w[0] * r0[i], w[1] * r1[i], w[2] * r2[i], w[3] * r3[i]];
                if s == [0.0; 4] {
                    continue;
                }
                let k = g.len();
                let (r0, r1, r2, r3) = (&r0[..k], &r1[..k], &r2[..k], &r3[..k]);
                for j in 0..k {
                    g[j] = madd(s[0], r0[j], madd(s[1], r1[j], madd(s[2], r2[j], madd(s[3], r3[j], g[j]))));
                }
            } else {
                for (r, w) in r.chunks_exact(n).zip(w) {
                    let s = w * r[i];
                    for (g, r) in g.iter_mut().zip(r) {
                        *g = madd(s, *r, *g);
                    }
                }
            }
        }
    }
}

/// Solves `G x = b` in place for a symmetric positive definite `G` (lower triangle).
pub(crate) fn cholesky_solve(g: &mut [f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = g[i * n + j] - (0..j).map(|k| g[i * n + k] * g[j * n + k]).sum::<f64>();
            if i == j {
                assert!(s > 0.0, "normal matrix is not positive definite at pivot {i}: {s:e}; raise the ridge");
                g[i * n + i] = s.sqrt();
            } else {
                g[i * n + j] = s / g[j * n + j];
            }
        }
    }
    for i in 0..n {
        let s: f64 = b[i] - (0..i).map(|k| g[i * n + k] * b[k]).sum::<f64>();
        b[i] = s / g[i * n + i];
    }
    for i in (0..n).rev() {
        let s: f64 = b[i] - (i + 1..n).map(|k| g[k * n + i] * b[k]).sum::<f64>();
        b[i] = s / g[i * n + i];
    }
}

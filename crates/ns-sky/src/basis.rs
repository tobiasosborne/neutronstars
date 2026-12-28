//! A small linear basis for the diffuse spectra. Light adds linearly, so the
//! sum over a pixel's stars of flux * shape is kept as K numbers if every
//! shape is (nearly) a combination of K basis spectra.

use crate::sed::N_NU;

/// Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations.
/// Returns (eigenvalues, eigenvectors as rows), largest first.
pub fn jacobi(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    assert_eq!(a.len(), n * n);
    let mut v = vec![0.0; n * n];
    (0..n).for_each(|i| v[i * n + i] = 1.0);
    let scale: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    for sweep in 0..60 {
        let off: f64 = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).map(|(i, j)| a[i * n + j].powi(2)).sum::<f64>().sqrt();
        if off <= 1e-15 * scale {
            break;
        }
        assert!(sweep < 59, "Jacobi did not converge: off-diagonal {off:e} of {scale:e}");
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq.abs() <= 1e-18 * scale {
                    continue;
                }
                let th = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k * n + p], a[k * n + q]);
                    a[k * n + p] = c * x - s * y;
                    a[k * n + q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p * n + k], a[q * n + k]);
                    a[p * n + k] = c * x - s * y;
                    a[q * n + k] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (v[p * n + k], v[q * n + k]);
                    v[p * n + k] = c * x - s * y;
                    v[q * n + k] = s * x + c * y;
                }
            }
        }
    }
    let mut ix: Vec<usize> = (0..n).collect();
    ix.sort_by(|i, j| a[j * n + j].total_cmp(&a[i * n + i]));
    (ix.iter().map(|i| a[i * n + i]).collect(), ix.iter().map(|i| v[i * n..(i + 1) * n].to_vec()).collect())
}

pub struct Basis {
    pub k: usize,
    /// k rows of N_NU, orthonormal under the metric `m`
    pub rows: Vec<f64>,
    m: Vec<f64>,
}

impl Basis {
    /// Leading `k` principal spectra of the shapes, `weight` per shape. The metric
    /// divides by the mean spectrum, so relative errors count equally at
    /// every wavelength.
    pub fn new(shapes: &[f32], weight: &[f64], k: usize) -> Self {
        let n = shapes.len() / N_NU;
        assert_eq!(weight.len(), n);
        let wt: f64 = weight.iter().sum();
        let mean: Vec<f64> = (0..N_NU).map(|i| (0..n).map(|s| weight[s] * shapes[s * N_NU + i] as f64).sum::<f64>() / wt).collect();
        let m: Vec<f64> = mean.iter().map(|x| 1.0 / x).collect();
        let mut c = vec![0.0; N_NU * N_NU];
        let mut y = [0.0; N_NU];
        for s in (0..n).filter(|s| weight[*s] > 0.0) {
            for i in 0..N_NU {
                y[i] = shapes[s * N_NU + i] as f64 * m[i];
            }
            for i in 0..N_NU {
                let t = weight[s] / wt * y[i];
                for j in i..N_NU {
                    c[i * N_NU + j] += t * y[j];
                }
            }
        }
        for i in 0..N_NU {
            for j in 0..i {
                c[i * N_NU + j] = c[j * N_NU + i];
            }
        }
        let (_, v) = jacobi(c, N_NU);
        let rows = v[..k].iter().flat_map(|r| r.iter().zip(&mean).map(|(a, b)| a * b).collect::<Vec<_>>()).collect();
        Self { k, rows, m }
    }

    pub fn project(&self, shape: &[f32]) -> Vec<f64> {
        (0..self.k).map(|k| (0..N_NU).map(|i| self.rows[k * N_NU + i] * shape[i] as f64 * self.m[i] * self.m[i]).sum()).collect()
    }
    pub fn expand(&self, c: &[f64]) -> Vec<f64> {
        (0..N_NU).map(|i| (0..self.k).map(|k| c[k] * self.rows[k * N_NU + i]).sum()).collect()
    }
}

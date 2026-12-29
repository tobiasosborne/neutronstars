//! A positive long-range kernel as a sum of Gaussians on a stack of coarser grids.
//!
//! Level `l + 1` is level `l` filtered with the 8-tap binomial and decimated by two. On each
//! level a few truncated Gaussians act, and the result returns through the transposed
//! filters. An element of the operator between fine pixels `(x, y)` and `(x', y')` is
//! `sum_g w_g u_g(x, x') u_g(y, y')`, with the one-dimensional factors computed here
//! in f64. The fast code in `engine` applies the same numbers in f32.

/// The decimation filter: coarse cell `j` collects fine cells `2j - 3 ..= 2j + 4`.
pub const TAPS: [f64; 8] = [
    1.0 / 128.0,
    7.0 / 128.0,
    21.0 / 128.0,
    35.0 / 128.0,
    35.0 / 128.0,
    21.0 / 128.0,
    7.0 / 128.0,
    1.0 / 128.0,
];

/// Shape of the operator: widths in cells of the level they act on.
#[derive(Clone, Debug, PartialEq)]
pub struct Shape {
    pub fine: Vec<f64>,
    pub coarse: Vec<f64>,
    /// Truncation radius of every Gaussian, cells.
    pub radius: usize,
    /// Number of levels, the fine grid included.
    pub levels: usize,
    /// Half-width of the square stencil that corrects the nearest pixels.
    pub near: usize,
}

impl Shape {
    /// (level, one-sided taps) for every Gaussian, normalised to unit sum.
    pub fn gaussians(&self) -> Vec<(usize, Vec<f64>)> {
        (0..self.levels)
            .flat_map(|l| {
                let s = if l == 0 { &self.fine } else { &self.coarse };
                s.iter().map(move |s| (l, taps(*s, self.radius)))
            })
            .collect()
    }

    /// Classes of the near stencil under the symmetries of the square: `(i, j)`, `i >= j`.
    pub fn orbits(&self) -> Vec<(usize, usize)> {
        (0..=self.near).flat_map(|i| (0..=i).map(move |j| (i, j))).collect()
    }
}

/// `exp(-k^2/(2 s^2))`, `k = 0 ..= r`, scaled so the two-sided sum is 1.
pub fn taps(s: f64, r: usize) -> Vec<f64> {
    assert!(s > 0.0, "Gaussian width {s}");
    let g: Vec<f64> = (0..=r).map(|k| (-0.5 * (k as f64 / s).powi(2)).exp()).collect();
    let sum = g[0] + 2.0 * g[1..].iter().sum::<f64>();
    g.iter().map(|g| g / sum).collect()
}

/// Which coarse cells a fine cell feeds, and how strongly: `(first cell, weights)` per level.
pub type Trace = Vec<(i64, Vec<f64>)>;

/// Follows one fine cell down the stack.
pub fn trace(x: i64, levels: usize) -> Trace {
    let mut out: Trace = vec![(x, vec![1.0])];
    for _ in 1..levels {
        let (x0, v) = out.last().unwrap();
        let (lo, hi) = coarse_range(*x0, *x0 + v.len() as i64);
        let mut w = vec![0.0; (hi - lo) as usize];
        for (j, w) in (lo..hi).zip(&mut w) {
            for (k, t) in TAPS.iter().enumerate() {
                let i = 2 * j - 3 + k as i64 - x0;
                if i >= 0 && (i as usize) < v.len() {
                    *w += t * v[i as usize];
                }
            }
        }
        out.push((lo, w));
    }
    out
}

/// Coarse cells `lo..hi` that touch the fine cells `lo..hi`.
pub fn coarse_range(lo: i64, hi: i64) -> (i64, i64) {
    ((lo - 4).div_euclid(2) + (lo - 4).rem_euclid(2), (hi - 1 + 3).div_euclid(2) + 1)
}

/// One-dimensional factor of every Gaussian between two fine cells.
pub fn factors(g: &[(usize, Vec<f64>)], a: &Trace, b: &Trace, out: &mut [f64]) {
    for ((l, t), out) in g.iter().zip(out) {
        let ((a0, a), (b0, b)) = (&a[*l], &b[*l]);
        let mut s = 0.0;
        for (i, a) in a.iter().enumerate() {
            for (j, b) in b.iter().enumerate() {
                let d = (a0 + i as i64 - b0 - j as i64).unsigned_abs() as usize;
                if d < t.len() {
                    s += a * b * t[d];
                }
            }
        }
        *out = s;
    }
}

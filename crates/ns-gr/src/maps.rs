//! Certified piecewise polynomials of one variable `u > 0`, with pieces cut at
//! the leading bits of the floating-point number `u` (2^m pieces per octave).
use crate::real::Dd;
use crate::simd::Vector;

/// Polynomial degree of every piece.
pub const DEG: usize = 8;
pub const NC: usize = DEG + 1;

/// Chebyshev points of the first kind and the matrix from values there to
/// monomial coefficients, both in double-double.
pub struct Fitter {
    pub nodes: [f64; NC],
    /// coefficient k = sum_j m[k][j] f(node_j)
    m: [[Dd; NC]; NC],
    mf: [[f64; NC]; NC],
}

impl Fitter {
    pub fn new() -> Fitter {
        // nodes rounded to f64 are used exactly as rounded: Lagrange basis
        // polynomials are expanded for those very points
        let nodes: [f64; NC] =
            std::array::from_fn(|j| (std::f64::consts::PI * (j as f64 + 0.5) / NC as f64).cos());
        let mut m = [[Dd::new(0.0); NC]; NC];
        for j in 0..NC {
            let mut p = [Dd::new(0.0); NC];
            p[0] = Dd::new(1.0);
            let mut deg = 0;
            for (i, &x) in nodes.iter().enumerate() {
                if i == j {
                    continue;
                }
                let d = Dd::new(1.0) / Dd::diff(nodes[j], x);
                deg += 1;
                for k in (0..=deg).rev() {
                    let lower = if k > 0 { p[k - 1] } else { Dd::new(0.0) };
                    p[k] = (lower - p[k] * Dd::new(x)) * d;
                }
            }
            for k in 0..NC {
                m[k][j] = p[k];
            }
        }
        let mf = m.map(|r| r.map(|x| x.hi));
        Fitter { nodes, m, mf }
    }
    /// Monomial coefficients of the interpolant. Differences to the middle
    /// value keep the rounding proportional to the variation of `f`.
    pub fn fit(&self, f: &[f64; NC]) -> [f64; NC] {
        let f0 = f[NC / 2];
        let mut c: [f64; NC] =
            std::array::from_fn(|k| (0..NC).map(|j| self.mf[k][j] * (f[j] - f0)).sum());
        c[0] += f0;
        c
    }
    pub fn fit_dd(&self, f: &[Dd; NC]) -> [Dd; NC] {
        std::array::from_fn(|k| {
            (0..NC).fold(Dd::new(0.0), |s, j| s + self.m[k][j] * f[j])
        })
    }
}

/// `F` functions on `[lo, hi]`.
pub struct LogMap<const F: usize> {
    shift: u32,
    base: i64,
    pub lo: f64,
    pub hi: f64,
    /// per piece: mid, 1/half, then the coefficients, highest first, F per degree
    data: Vec<f64>,
}

const HEAD: usize = 2;

pub fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

impl<const F: usize> LogMap<F> {
    const STRIDE: usize = HEAD + F * NC;

    /// Interval of every piece for `2^m` pieces per octave, clipped to `[lo, hi]`.
    pub fn cuts(lo: f64, hi: f64, m: u32) -> Vec<(f64, f64)> {
        assert!(lo > 0.0 && hi > lo && hi.is_finite(), "map interval [{lo}, {hi}]");
        let shift = 52 - m;
        let (a, b) = (lo.to_bits() >> shift, next_down(hi).to_bits() >> shift);
        (a..=b)
            .map(|k| (f64::from_bits(k << shift).max(lo), f64::from_bits((k + 1) << shift).min(hi)))
            .collect()
    }

    pub fn compile(lo: f64, hi: f64, m: u32, fit: &Fitter, mut f: impl FnMut(f64) -> [f64; F]) -> Self {
        let shift = 52 - m;
        let cuts = Self::cuts(lo, hi, m);
        let mut data = Vec::with_capacity(cuts.len() * Self::STRIDE);
        for (a, b) in cuts {
            let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
            let mut v = [[0.0; NC]; F];
            for (j, t) in fit.nodes.iter().enumerate() {
                let y = f(mid + half * t);
                for i in 0..F {
                    v[i][j] = y[i];
                }
            }
            let c = v.map(|x| fit.fit(&x));
            data.push(mid);
            data.push(1.0 / half);
            for k in (0..NC).rev() {
                for ci in &c {
                    data.push(ci[k]);
                }
            }
        }
        LogMap { shift, base: (lo.to_bits() >> shift) as i64, lo, hi, data }
    }

    pub fn len(&self) -> usize {
        self.data.len() / Self::STRIDE
    }
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }
    /// `(mid, half, coefficients [function][power])` of piece `i`.
    pub fn piece(&self, i: usize) -> (f64, f64, [[f64; NC]; F]) {
        let d = &self.data[i * Self::STRIDE..(i + 1) * Self::STRIDE];
        let c = std::array::from_fn(|f| std::array::from_fn(|k| d[HEAD + F * (DEG - k) + f]));
        (d[0], 1.0 / d[1], c)
    }

    /// Values and derivatives with respect to `u` at one argument.
    pub fn value_and_slope(&self, u: f64) -> [(f64, f64); F] {
        assert!(u >= self.lo && u < self.hi, "argument {u} outside the map [{}, {}]", self.lo, self.hi);
        let (mid, half, c) = self.piece(((u.to_bits() >> self.shift) as i64 - self.base) as usize);
        let t = (u - mid) / half;
        c.map(|c| {
            let (mut p, mut d) = (0.0, 0.0);
            for a in c.iter().rev() {
                d = f64::mul_add(d, t, p);
                p = f64::mul_add(p, t, *a);
            }
            (p, d / half)
        })
    }

    /// Evaluate at eight arguments, clamped to the map's interval by the caller.
    #[inline(always)]
    pub fn eval8<V: Vector>(&self, u: [V; 2]) -> [[V; 2]; F] {
        let k0 = u[0].key(self.shift, self.base);
        let k1 = u[1].key(self.shift, self.base);
        let k = k0[0];
        if k0 == [k; 4] && k1 == [k; 4] {
            let d = &self.data[k as usize * Self::STRIDE..][..Self::STRIDE];
            let (mid, ih) = (V::splat(d[0]), V::splat(d[1]));
            let t = [u[0].sub(mid).mul(ih), u[1].sub(mid).mul(ih)];
            let mut y: [[V; 2]; F] = std::array::from_fn(|f| [V::splat(d[HEAD + f]); 2]);
            let mut q = HEAD + F;
            for _ in 0..DEG {
                for (f, yf) in y.iter_mut().enumerate() {
                    let c = V::splat(d[q + f]);
                    yf[0] = yf[0].fma(t[0], c);
                    yf[1] = yf[1].fma(t[1], c);
                }
                q += F;
            }
            y
        } else {
            self.eval8_mixed(u, [k0, k1])
        }
    }

    #[inline(always)]
    fn eval8_mixed<V: Vector>(&self, u: [V; 2], k: [[i64; 4]; 2]) -> [[V; 2]; F] {
        let mut out = [[V::splat(0.0); 2]; F];
        for h in 0..2 {
            let d = k[h].map(|k| &self.data[k as usize * Self::STRIDE..][..Self::STRIDE]);
            let col = |q: usize| V::load(&[d[0][q], d[1][q], d[2][q], d[3][q]]);
            let t = u[h].sub(col(0)).mul(col(1));
            for f in 0..F {
                let mut y = col(HEAD + f);
                for n in 1..=DEG {
                    y = y.fma(t, col(HEAD + F * n + f));
                }
                out[f][h] = y;
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simd::Portable;

    #[test]
    fn interpolant_reproduces_polynomials_and_indexes_every_piece() {
        let fit = Fitter::new();
        let f = |u: f64| [1.0 + u * (2.0 - u * u), u.powi(8) * 1e-2];
        for (lo, hi, m) in [(1.0, 2.0, 3), (0.0123, 2.0, 2), (0.3, 0.31, 4), (0.5, 3.9, 0)] {
            let map = LogMap::<2>::compile(lo, hi, m, &fit, f);
            let mut worst = 0f64;
            for i in 0..=1000 {
                let u = (lo + (hi - lo) * i as f64 / 1000.0).min(next_down(hi));
                let v = (u * 0.999).max(lo);
                let y = map.eval8([Portable::load(&[u, v, u, u]), Portable::splat(u)]);
                let (mut a, mut b) = ([0.0; 4], [0.0; 4]);
                y[0][0].store(&mut a);
                y[1][1].store(&mut b);
                // rounding is proportional to the variation over a piece
                let rel = |x: f64, w: f64| (x - w).abs() / (1.0 + w.abs() + f(hi)[1] / (1u32 << m) as f64);
                worst = worst.max(rel(a[0], f(u)[0])).max(rel(a[1], f(v)[0])).max(rel(b[2], f(u)[1]));
            }
            println!("map [{lo}, {hi}] m {m}: {} pieces, max err/(1+|f|) {worst:.2e} tol 1e-14", map.len());
            assert!(worst < 1e-14);
        }
    }
}

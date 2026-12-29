//! Certified piecewise polynomials of one variable `u > 0`, with pieces cut at
//! the leading bits of the floating-point number `u` (2^m pieces per octave).
use crate::real::Dd;
use crate::simd::{Op, Scalar, Vector, Wide};

/// `N` Chebyshev points of the first kind and the matrix from values there to
/// the coefficients of the degree `N - 1` interpolant.
pub struct Fitter<const N: usize> {
    pub nodes: [f64; N],
    /// coefficient k = sum_j m[k][j] f(node_j)
    m: [[f64; N]; N],
}

impl<const N: usize> Fitter<N> {
    pub fn new() -> Self {
        // nodes rounded to f64 are used exactly as rounded: Lagrange basis
        // polynomials are expanded for those very points, in double-double
        let nodes: [f64; N] = std::array::from_fn(|j| (std::f64::consts::PI * (j as f64 + 0.5) / N as f64).cos());
        let mut m = [[0.0; N]; N];
        for j in 0..N {
            let mut p = [Dd::new(0.0); N];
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
            for k in 0..N {
                m[k][j] = p[k].hi;
            }
        }
        Fitter { nodes, m }
    }
    /// Monomial coefficients of the interpolant. Differences to the middle
    /// value keep the rounding proportional to the variation of `f`.
    pub fn fit(&self, f: &[f64; N]) -> [f64; N] {
        let f0 = f[N / 2];
        let mut c: [f64; N] = std::array::from_fn(|k| (0..N).map(|j| self.m[k][j] * (f[j] - f0)).sum());
        c[0] += f0;
        c
    }
}
impl<const N: usize> Default for Fitter<N> {
    fn default() -> Self {
        Self::new()
    }
}

/// `F` functions on `[lo, hi]`, `N` coefficients per piece. A copy of the first
/// and of the last piece guard the ends, so an argument that rounding pushes a
/// few ulp outside is safe.
pub struct LogMap<S, const F: usize, const N: usize> {
    shift: u32,
    base: i64,
    pub lo: f64,
    pub hi: f64,
    /// per piece: mid, 1/half, then the coefficients, highest first, F per degree
    data: Vec<Wide<S>>,
}

const HEAD: usize = 2;

impl<S: Scalar, const F: usize, const N: usize> LogMap<S, F, N> {
    const STRIDE: usize = HEAD + F * N;

    /// Interval of every piece for `2^m` pieces per octave, clipped to `[lo, hi]`.
    pub fn cuts(lo: f64, hi: f64, m: u32) -> Vec<(f64, f64)> {
        assert!(lo > 0.0 && hi > lo && hi.is_finite(), "map interval [{lo}, {hi}]");
        let shift = S::FRACTION - m;
        let (a, b) = (S::of(lo).key(shift), S::of(hi).next_down().key(shift));
        (a..=b)
            .map(|k| (S::from_key(k, shift).val().max(lo), S::from_key(k + 1, shift).val().min(hi)))
            .collect()
    }

    pub fn compile(lo: f64, hi: f64, m: u32, fit: &Fitter<N>, mut f: impl FnMut(f64) -> [f64; F]) -> Self {
        let shift = S::FRACTION - m;
        let cuts = Self::cuts(lo, hi, m);
        let mut data = Vec::with_capacity((cuts.len() + 2) * Self::STRIDE);
        for (a, b) in cuts {
            // the coefficients belong to the stored midpoint and scale
            let mid = S::of(0.5 * (a + b));
            let inv = S::of(2.0 / (b - a));
            let (m0, half) = (mid.val(), 1.0 / inv.val());
            let mut v = [[0.0; N]; F];
            for (j, t) in fit.nodes.iter().enumerate() {
                let y = f((m0 + half * t).clamp(lo, hi));
                for i in 0..F {
                    v[i][j] = y[i];
                }
            }
            let c = v.map(|x| fit.fit(&x));
            data.push(Wide([mid; 8]));
            data.push(Wide([inv; 8]));
            for k in (0..N).rev() {
                for ci in &c {
                    data.push(Wide::of(ci[k]));
                }
            }
        }
        let last = data.len() - Self::STRIDE;
        data.extend_from_within(last..);
        data.splice(0..0, data[..Self::STRIDE].to_vec());
        LogMap { shift, base: S::of(lo).key(shift) - 1, lo, hi, data }
    }

    /// Pieces, without the guards.
    pub fn len(&self) -> usize {
        self.data.len() / Self::STRIDE - 2
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Pieces per octave are `2^m`.
    pub fn m(&self) -> u32 {
        S::FRACTION - self.shift
    }
    /// `(mid, 1/half, coefficients [function][power])` of piece `i`.
    pub fn piece(&self, i: usize) -> (f64, f64, [[f64; N]; F]) {
        let d = self.at(i as i64 + 1);
        let c = std::array::from_fn(|f| std::array::from_fn(|k| d[HEAD + F * (N - 1 - k) + f].val()));
        (d[0].val(), d[1].val(), c)
    }

    /// Values and derivatives with respect to `u` at one argument.
    pub fn value_and_slope(&self, u: f64) -> [(f64, f64); F] {
        assert!(u >= self.lo && u <= self.hi, "argument {u} outside the map [{}, {}]", self.lo, self.hi);
        let i = (S::of(u).key(self.shift) - self.base - 1).clamp(0, self.len() as i64 - 1);
        let (mid, inv, c) = self.piece(i as usize);
        let t = (u - mid) * inv;
        c.map(|c| {
            let (mut p, mut d) = (0.0, 0.0);
            for a in c.iter().rev() {
                d = f64::mul_add(d, t, p);
                p = f64::mul_add(p, t, *a);
            }
            (p, d * inv)
        })
    }

    #[inline(always)]
    fn at(&self, k: i64) -> &[Wide<S>] {
        &self.data[k as usize * Self::STRIDE..][..Self::STRIDE]
    }

    /// Evaluate at arguments inside the map (up to rounding).
    #[inline(always)]
    pub fn eval<V: Vector<S = S>>(&self, u: V) -> [V; F] {
        u.eval_map(self)
    }

    /// All lanes in one piece, or `None`.
    #[inline(always)]
    pub(crate) fn eval_common<V: Vector<S = S>>(&self, u: V) -> Option<[V; F]> {
        // no closure: it would lose the target features of the caller
        match u.common_key(self.shift) {
            Some(k) => Some(self.horner(k - self.base, u)),
            None => None,
        }
    }

    #[inline(always)]
    fn horner<V: Vector<S = S>>(&self, k: i64, u: V) -> [V; F] {
        let d = self.at(k);
        let t = u.sub(V::wide(&d[0])).mul(V::wide(&d[1]));
        let mut y = [t; F];
        for f in 0..F {
            y[f] = V::wide(&d[HEAD + f]);
        }
        let mut q = HEAD + F;
        for _ in 1..N {
            for f in 0..F {
                y[f] = y[f].fma(t, V::wide(&d[q + f]));
            }
            q += F;
        }
        y
    }

    /// One hardware vector whose lanes lie in several pieces.
    #[inline(always)]
    pub(crate) fn eval_mixed<V: Vector<S = S>>(&self, u: V) -> [V; F] {
        let r = u.range();
        let (mut lo, hi) = (r.0.key(self.shift), r.1.key(self.shift));
        if hi - lo <= 4 {
            // neighbours along a row: evaluate every piece
            let mut y = self.horner(lo - self.base, u);
            while lo < hi {
                lo += 1;
                let z = self.horner(lo - self.base, u);
                let m = u.ge(V::splat(S::from_key(lo, self.shift)));
                for f in 0..F {
                    y[f] = z[f].select(m, y[f]);
                }
            }
            return y;
        }
        let mut lanes = [S::of(0.0); LANES];
        u.store(&mut lanes);
        let mut y = [[S::of(0.0); LANES]; F];
        for (i, x) in lanes[..V::N].iter().enumerate() {
            let d = self.at(x.key(self.shift) - self.base);
            let t = x.arith(d[0].0[0], Op::Sub).arith(d[1].0[0], Op::Mul);
            for f in 0..F {
                let mut p = d[HEAD + f].0[0];
                for n in 1..N {
                    p = p.madd(t, d[HEAD + F * n + f].0[0]);
                }
                y[f][i] = p;
            }
        }
        let mut out = [u; F];
        for f in 0..F {
            out[f] = V::load(&y[f]);
        }
        out
    }
}

/// Lanes of the widest vector.
const LANES: usize = 32;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simd::Portable;

    fn check<S: Scalar, const L: usize>(tol: f64) {
        let fit = Fitter::<9>::new();
        let f = |u: f64| [1.0 + u * (2.0 - u * u), u.powi(8) * 1e-2];
        for (lo, hi, m) in [(1.0, 2.0, 3), (0.0123, 2.0, 2), (0.3, 0.31, 4), (0.5, 3.9, 0)] {
            let map = LogMap::<S, 2, 9>::compile(lo, hi, m, &fit, f);
            let mut worst = 0f64;
            for i in 0..=1000 {
                let u = lo + (hi - lo) * i as f64 / 1000.0;
                // a neighbour in the next piece, a far one, and equal arguments
                let v = (u * [0.999, 0.5, 1.0][i % 3]).max(lo);
                let (u, v) = (S::of(u), S::of(v));
                let mut a = vec![u; L];
                a[1] = v;
                let y = map.eval(Portable::<S, L>::load(&a));
                let z = map.eval(Portable::<S, L>::splat(u));
                let (mut p, mut q) = ([u; 8], [u; 8]);
                y[0].store(&mut p);
                z[1].store(&mut q);
                // rounding is proportional to the variation over a piece
                let rel = |x: S, w: f64| (x.val() - w).abs() / (1.0 + w.abs() + f(hi)[1] / (1u32 << m) as f64);
                worst = worst.max(rel(p[0], f(u.val())[0])).max(rel(p[1], f(v.val())[0])).max(rel(q[2], f(u.val())[1]));
            }
            println!("map [{lo}, {hi}] m {m}: {} pieces, max err/(1+|f|) {worst:.2e} tol {tol:.0e}", map.len());
            assert!(worst < tol);
        }
    }
    #[test]
    fn interpolant_reproduces_polynomials_and_indexes_every_piece() {
        check::<f64, 4>(1e-14);
        check::<f32, 8>(5e-6);
    }
}

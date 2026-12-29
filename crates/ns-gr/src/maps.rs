//! Certified piecewise polynomials of one variable `u > 0`, with pieces cut at
//! the leading bits of the floating-point number `u` (2^m pieces per octave).
use crate::simd::{Op, Scalar, Vector, Wide};
use std::f64::consts::PI;

/// Interpolation at `N` Chebyshev points of the first kind, `t_j` in `(-1, 1)`.
pub struct Fitter<const N: usize> {
    pub nodes: [f64; N],
    /// Chebyshev coefficient `k` = `sum_j cheb[k][j] f(t_j)`
    cheb: [[f64; N]; N],
    /// power `i` of the Chebyshev polynomial `k`, an integer
    power: [[f64; N]; N],
    /// `int_{t_j}^1 T_k dt`, and for `j = N` over the whole of `[-1, 1]`
    tail: Vec<[f64; N]>,
}

impl<const N: usize> Fitter<N> {
    pub fn new() -> Self {
        let angle = |j: usize| PI * (j as f64 + 0.5) / N as f64;
        let cheb = |k: usize, j: usize| if k == 0 { 1.0 } else { 2.0 * (k as f64 * angle(j)).cos() } / N as f64;
        let mut power = [[0.0; N]; N];
        power[0][0] = 1.0;
        power[1][1] = 1.0;
        for k in 2..N {
            for i in 0..N {
                power[k][i] = if i > 0 { 2.0 * power[k - 1][i - 1] } else { 0.0 } - power[k - 2][i];
            }
        }
        // int T_k = (cos((k + 1) a)/(k + 1) - cos((k - 1) a)/(k - 1))/2, t = cos a
        let primitive = |k: usize, a: f64| match k {
            0 => a.cos(),
            1 => 0.25 * (2.0 * a).cos(),
            _ => 0.5 * (((k + 1) as f64 * a).cos() / (k + 1) as f64 - ((k - 1) as f64 * a).cos() / (k - 1) as f64),
        };
        let tail = (0..=N)
            .map(|j| std::array::from_fn(|k| primitive(k, 0.0) - primitive(k, if j < N { angle(j) } else { PI })))
            .collect();
        Fitter {
            nodes: std::array::from_fn(|j| angle(j).cos()),
            cheb: std::array::from_fn(|k| std::array::from_fn(|j| cheb(k, j))),
            power,
            tail,
        }
    }
    /// `(f0, a)`: the interpolant is `f0 + sum a_k T_k`. Differences to the
    /// middle value keep the rounding proportional to the variation of `f`.
    fn chebyshev(&self, f: &[f64; N]) -> (f64, [f64; N]) {
        let f0 = f[N / 2];
        let d = f.map(|y| y - f0);
        (f0, std::array::from_fn(|k| (0..N).map(|j| self.cheb[k][j] * d[j]).sum()))
    }
    /// Monomial coefficients of the interpolant. The Chebyshev coefficients come
    /// first: they fall geometrically, so the large integers of the high
    /// polynomials meet small numbers.
    pub fn fit(&self, f: &[f64; N]) -> [f64; N] {
        let (f0, a) = self.chebyshev(f);
        let mut c: [f64; N] = std::array::from_fn(|i| (i..N).rev().map(|k| self.power[k][i] * a[k]).sum());
        c[0] += f0;
        c
    }
    /// Bound of `max |p| / max_j |p(t_j)|` on `[-1, 1]`. In `t = cos a` the sum
    /// of the `|l_j|` changes by at most `N - 1` times its maximum per radian
    /// (Bernstein), so a fine grid is enough.
    pub fn lebesgue(&self) -> f64 {
        const GRID: usize = 2000;
        let step = PI / GRID as f64;
        let at = |i: usize| -> f64 {
            let a = i as f64 * step;
            (0..N).map(|j| (0..N).map(|k| self.cheb[k][j] * (k as f64 * a).cos()).sum::<f64>().abs()).sum()
        };
        // the last factor allows arguments a few ulp of f32 outside
        (0..=GRID).map(at).fold(0.0, f64::max) / (1.0 - 0.5 * (N - 1) as f64 * step) * (1.0 + 1e-4)
    }
    /// `(int_{t_j}^1 p dt, int_{-1}^1 p dt, p(-1), p(1))` of the interpolant `p`.
    pub fn integrals(&self, f: &[f64; N]) -> ([f64; N], f64, f64, f64) {
        let (f0, a) = self.chebyshev(f);
        let int = |j: usize, len: f64| f0 * len + (0..N).rev().map(|k| self.tail[j][k] * a[k]).sum::<f64>();
        let low = (0..N).rev().map(|k| if k % 2 == 0 { a[k] } else { -a[k] }).sum::<f64>();
        (
            std::array::from_fn(|j| int(j, 1.0 - self.nodes[j])),
            int(N, 2.0),
            f0 + low,
            f0 + a.iter().rev().sum::<f64>(),
        )
    }
}
/// Where a map wants its functions.
pub struct Piece<const N: usize> {
    /// arguments of the nodes
    pub u: [f64; N],
    /// half length, and the ends of the piece in units of it from the middle:
    /// `-1` and `1` up to rounding
    pub half: f64,
    pub ends: [f64; 2],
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

    /// `f` returns its `F` functions at the nodes of a piece. It is called once
    /// per piece, from the highest to the lowest.
    pub fn compile(lo: f64, hi: f64, m: u32, fit: &Fitter<N>, mut f: impl FnMut(&Piece<N>) -> [[f64; N]; F]) -> Self {
        let shift = S::FRACTION - m;
        let cuts = Self::cuts(lo, hi, m);
        // a guard, the pieces, a guard
        let mut data = vec![Wide([S::of(0.0); 8]); (cuts.len() + 2) * Self::STRIDE];
        for (i, (a, b)) in cuts.iter().enumerate().rev() {
            // the coefficients belong to the stored midpoint and scale
            let mid = S::of(0.5 * (a + b));
            let inv = S::of(2.0 / (b - a));
            let (m0, half) = (mid.val(), 1.0 / inv.val());
            let c = f(&Piece {
                u: fit.nodes.map(|t| (m0 + half * t).clamp(lo, hi)),
                half,
                ends: [(a - m0) * inv.val(), (b - m0) * inv.val()],
            })
            .map(|y| fit.fit(&y));
            let d = &mut data[(i + 1) * Self::STRIDE..][..Self::STRIDE];
            d[0] = Wide([mid; 8]);
            d[1] = Wide([inv; 8]);
            for k in 0..N {
                for (j, ci) in c.iter().enumerate() {
                    d[HEAD + F * (N - 1 - k) + j] = Wide::of(ci[k]);
                }
            }
        }
        let n = cuts.len() * Self::STRIDE;
        data.copy_within(Self::STRIDE..2 * Self::STRIDE, 0);
        data.copy_within(n..n + Self::STRIDE, n + Self::STRIDE);
        LogMap { shift, base: S::of(lo).key(shift) - 1, lo, hi, data }
    }

    /// Pieces, without the guards.
    #[allow(clippy::len_without_is_empty)] // never empty: `cuts` asserts lo < hi
    pub fn len(&self) -> usize {
        self.data.len() / Self::STRIDE - 2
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

    /// The interval of `u` of piece `i`.
    pub fn interval(&self, i: usize) -> (f64, f64) {
        let k = self.base + 1 + i as i64;
        (S::from_key(k, self.shift).val().max(self.lo), S::from_key(k + 1, self.shift).val().min(self.hi))
    }
    /// The same numbers in another format.
    pub(crate) fn cast<T: Scalar>(&self) -> LogMap<T, F, N> {
        let data = self.data.iter().map(|w| Wide([w.0[0].cast(); 8])).collect();
        LogMap { shift: self.shift, base: self.base, lo: self.lo, hi: self.hi, data }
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

    /// Piece `k` (1 for the first) at `u`.
    #[inline(always)]
    pub(crate) fn horner<V: Vector<S = S>>(&self, k: i64, u: V) -> [V; F] {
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
            let map = LogMap::<S, 2, 9>::compile(lo, hi, m, &fit, |p| {
                let y = p.u.map(f);
                [y.map(|y| y[0]), y.map(|y| y[1])]
            });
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
    fn integrals_of_the_interpolant() {
        let fit = Fitter::<10>::new();
        let p = |t: f64| 3.0 + t * (1.0 - t * (2.0 + t.powi(7)));
        let q = |t: f64| t * (3.0 + t * (0.5 - t * (2.0 / 3.0 + 0.1 * t.powi(7))));
        let (tail, all, low, high) = fit.integrals(&fit.nodes.map(p));
        let mut e = (all - (q(1.0) - q(-1.0))).abs().max((low - p(-1.0)).abs()).max((high - p(1.0)).abs());
        for (t, i) in fit.nodes.iter().zip(tail) {
            e = e.max((i - (q(1.0) - q(*t))).abs());
        }
        println!("integrals of a polynomial of degree 9: max error {e:.1e}, tol 5e-15");
        assert!(e < 5e-15);
    }
    #[test]
    fn interpolant_reproduces_polynomials_and_indexes_every_piece() {
        check::<f64, 4>(1e-14);
        check::<f32, 8>(5e-6);
    }

    /// Against `sum_j |l_j(t)|` with `l_j` as products, on a finer grid.
    #[test]
    fn lebesgue_constant() {
        fn check<const N: usize>() {
            let fit = Fitter::<N>::new();
            let sum = |t: f64| -> f64 {
                (0..N).map(|j| (0..N).filter(|k| *k != j).map(|k| (t - fit.nodes[k]) / (fit.nodes[j] - fit.nodes[k])).product::<f64>().abs()).sum()
            };
            let want = (0..=20_000).map(|i| sum((PI * i as f64 / 20_000.0).cos())).fold(0.0, f64::max);
            let got = fit.lebesgue();
            println!("Lebesgue constant, {N} nodes: expected {want:.6} (products), bound {got:.6}, may exceed by 1%");
            assert!(got >= want && got < 1.01 * want);
        }
        check::<7>();
        check::<10>();
    }

    /// Pieces, their ends, the guards beyond both ends, slopes.
    #[test]
    fn pieces_and_guards() {
        fn check<S: Scalar>(tol: f64) {
            let fit = Fitter::<9>::new();
            let f = |u: f64| [u * (3.0 - u), 1.0 + u.powi(3)];
            let slope = |u: f64| [3.0 - 2.0 * u, 3.0 * u * u];
            let (lo, hi, m) = (0.25, 4.0, 2);
            let map = LogMap::<S, 2, 9>::compile(lo, hi, m, &fit, |p| {
                assert!((p.ends[0] + 1.0).abs().max((p.ends[1] - 1.0).abs()) < 1e-15);
                let y = p.u.map(f);
                [y.map(|y| y[0]), y.map(|y| y[1])]
            });
            // four octaves of four pieces
            assert_eq!((map.len(), map.m(), map.shift), (16, 2, S::FRACTION - 2));
            let mut worst = 0f64;
            for i in 0..16 {
                let (a, b) = map.interval(i);
                let octave = 0.25 * (1 << (i / 4)) as f64;
                assert_eq!((a, b), (octave * (1.0 + 0.25 * (i % 4) as f64), octave * (1.25 + 0.25 * (i % 4) as f64)));
                let (mid, inv, c) = map.piece(i);
                assert_eq!((mid, inv), (0.5 * (a + b), 2.0 / (b - a)));
                // both functions are cubics: Taylor coefficients at the middle
                let h = 0.5 * (b - a);
                let want = [[f(mid)[0], h * slope(mid)[0], -h * h, 0.0], [f(mid)[1], h * slope(mid)[1], 3.0 * mid * h * h, h * h * h]];
                for (c, w) in c.iter().zip(want) {
                    for k in 0..9 {
                        // rounding of a_8 times the integers of T_8, up to 256
                        worst = worst.max((c[k] - w.get(k).unwrap_or(&0.0)).abs() / (65.0 * 20.0));
                    }
                }
                for u in [a, a + 0.3 * h, mid, b - 0.1 * h] {
                    for (j, (p, d)) in map.value_and_slope(u).into_iter().enumerate() {
                        // a derivative multiplies rounding by up to 8^2/h
                        worst = worst.max((p - f(u)[j]).abs() / 65.0).max((d - slope(u)[j]).abs() * h / (65.0 * 20.0));
                    }
                }
            }
            for (j, (p, _)) in map.value_and_slope(hi).into_iter().enumerate() {
                worst = worst.max((p - f(hi)[j]).abs() / 65.0);
            }
            // rounding may push an argument just outside: guards continue the last pieces
            let below = S::of(lo).next_down();
            let far = S::of(0.7);
            for (u, v) in [(below, below), (S::of(hi), S::of(hi)), (below, far), (S::of(hi), far)] {
                let mut lanes = [v; 8];
                lanes[1] = u;
                let y = map.eval(Portable::<S, 8>::load(&lanes));
                for (j, y) in y.iter().enumerate() {
                    let mut out = [v; 8];
                    y.store(&mut out);
                    worst = worst.max((out[1].val() - f(u.val())[j]).abs() / 65.0).max((out[0].val() - f(v.val())[j]).abs() / 65.0);
                }
            }
            println!("pieces, coefficients, slopes, guards: max error {worst:.1e} of the range, tol {tol:.0e}");
            assert!(worst < tol);
        }
        check::<f64>(1e-14);
        check::<f32>(1e-6);
    }
}

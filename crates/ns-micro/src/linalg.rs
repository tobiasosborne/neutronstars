//! Complex numbers, banded LU, dense symmetric eigenproblems. Written here so
//! that the physics path has no external numerics.

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}
pub const fn c64(re: f64, im: f64) -> C64 {
    C64 { re, im }
}

/// Field operations shared by `f64` and `C64`.
pub trait Num:
    Copy
    + Default
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + std::fmt::Debug
    + Send
    + Sync
{
    fn re(x: f64) -> Self;
    fn real(self) -> f64;
    /// |x|_1, enough for pivoting and convergence tests.
    fn mag(self) -> f64;
    /// Principal square root.
    fn root(self) -> Self;
    fn scale(self, k: f64) -> Self;
}
impl Num for f64 {
    fn re(x: f64) -> f64 {
        x
    }
    fn real(self) -> f64 {
        self
    }
    fn mag(self) -> f64 {
        self.abs()
    }
    fn root(self) -> f64 {
        self.sqrt()
    }
    fn scale(self, k: f64) -> f64 {
        self * k
    }
}
impl Num for C64 {
    fn re(x: f64) -> C64 {
        c64(x, 0.0)
    }
    fn real(self) -> f64 {
        self.re
    }
    fn mag(self) -> f64 {
        self.re.abs() + self.im.abs()
    }
    fn root(self) -> C64 {
        let m = self.re.hypot(self.im);
        let a = (0.5 * (m + self.re.abs())).sqrt();
        if a == 0.0 {
            return c64(0.0, 0.0);
        }
        let b = 0.5 * self.im / a;
        if self.re >= 0.0 { c64(a, b) } else { c64(b.abs(), a.copysign(self.im)) }
    }
    fn scale(self, k: f64) -> C64 {
        c64(self.re * k, self.im * k)
    }
}
impl C64 {
    pub fn expi(phi: f64) -> C64 {
        let (s, c) = phi.sin_cos();
        c64(c, s)
    }
    pub fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}
impl Add for C64 {
    type Output = C64;
    #[inline(always)]
    fn add(self, o: C64) -> C64 {
        c64(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C64 {
    type Output = C64;
    #[inline(always)]
    fn sub(self, o: C64) -> C64 {
        c64(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C64 {
    type Output = C64;
    #[inline(always)]
    fn mul(self, o: C64) -> C64 {
        c64(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Div for C64 {
    type Output = C64;
    #[inline(always)]
    fn div(self, o: C64) -> C64 {
        let n = 1.0 / o.norm2();
        c64((self.re * o.re + self.im * o.im) * n, (self.im * o.re - self.re * o.im) * n)
    }
}
impl Neg for C64 {
    type Output = C64;
    #[inline(always)]
    fn neg(self) -> C64 {
        c64(-self.re, -self.im)
    }
}
impl AddAssign for C64 {
    #[inline(always)]
    fn add_assign(&mut self, o: C64) {
        *self = *self + o;
    }
}
impl SubAssign for C64 {
    #[inline(always)]
    fn sub_assign(&mut self, o: C64) {
        *self = *self - o;
    }
}

/// Square matrix with half-bandwidth `k`, stored by rows with room for the
/// fill-in of partial pivoting: entry (i, j) at `i * (3k+1) + (j + k - i)`.
#[derive(Clone, Debug)]
pub struct Banded<T> {
    pub n: usize,
    pub k: usize,
    a: Vec<T>,
}
impl<T: Num> Banded<T> {
    pub fn zeros(n: usize, k: usize) -> Self {
        Banded { n, k, a: vec![T::default(); n * (3 * k + 1)] }
    }
    #[inline(always)]
    fn at(&self, i: usize, j: usize) -> usize {
        debug_assert!(i < self.n && j < self.n && j + self.k >= i && j <= i + 2 * self.k);
        i * (3 * self.k + 1) + (j + self.k - i)
    }
    pub fn get(&self, i: usize, j: usize) -> T {
        if i.abs_diff(j) > self.k { T::default() } else { self.a[self.at(i, j)] }
    }
    pub fn add(&mut self, i: usize, j: usize, v: T) {
        let p = self.at(i, j);
        self.a[p] += v;
    }
    /// `self + s * o` for matrices of the same shape.
    pub fn axpy(&self, s: T, o: &Self) -> Self {
        assert!(self.n == o.n && self.k == o.k, "Banded::axpy: shapes ({}, {}) and ({}, {})", self.n, self.k, o.n, o.k);
        Banded { n: self.n, k: self.k, a: self.a.iter().zip(&o.a).map(|(&x, &y)| x + s * y).collect() }
    }
    pub fn mul_vec(&self, x: &[T]) -> Vec<T> {
        assert_eq!(x.len(), self.n, "Banded::mul_vec: length");
        (0..self.n)
            .map(|i| {
                let (lo, hi) = (i.saturating_sub(self.k), (i + self.k + 1).min(self.n));
                let row = &self.a[self.at(i, lo)..];
                let mut s = T::default();
                for (v, y) in row.iter().zip(&x[lo..hi]) {
                    s += *v * *y;
                }
                s
            })
            .collect()
    }
    /// LU factorisation with row pivoting.
    pub fn lu(mut self) -> BandedLu<T> {
        let (n, k, w) = (self.n, self.k, 3 * self.k + 1);
        let mut piv = vec![0; n];
        for c in 0..n {
            let last = (c + k + 1).min(n);
            let p = (c..last).max_by(|&i, &j| self.a[self.at(i, c)].mag().total_cmp(&self.a[self.at(j, c)].mag())).unwrap();
            piv[c] = p;
            let hi = (c + 2 * k + 1).min(n);
            if p != c {
                for j in c..hi {
                    let (x, y) = (self.at(c, j), self.at(p, j));
                    self.a.swap(x, y);
                }
            }
            let d = self.a[self.at(c, c)];
            assert!(d.mag() > 0.0, "BandedLu: singular at row {c} of {n}");
            let len = hi - c;
            for i in c + 1..last {
                let ic = self.at(i, c);
                let f = self.a[ic] / d;
                self.a[ic] = f;
                if f.mag() == 0.0 {
                    continue;
                }
                let cc = c * w + k;
                let (top, bot) = self.a.split_at_mut(i * w);
                let src = &top[cc + 1..cc + len];
                let dst = &mut bot[c + k - i + 1..c + k - i + len];
                for (y, x) in dst.iter_mut().zip(src) {
                    *y -= f * *x;
                }
            }
        }
        BandedLu { m: self, piv }
    }
}
pub struct BandedLu<T> {
    m: Banded<T>,
    piv: Vec<usize>,
}
impl<T: Num> BandedLu<T> {
    pub fn solve(&self, b: &[T]) -> Vec<T> {
        let (n, k) = (self.m.n, self.m.k);
        let mut x = b.to_vec();
        for c in 0..n {
            x.swap(c, self.piv[c]);
            let xc = x[c];
            for i in c + 1..(c + k + 1).min(n) {
                x[i] -= self.m.a[self.m.at(i, c)] * xc;
            }
        }
        for i in (0..n).rev() {
            let mut s = x[i];
            for j in i + 1..(i + 2 * k + 1).min(n) {
                s -= self.m.a[self.m.at(i, j)] * x[j];
            }
            x[i] = s / self.m.a[self.m.at(i, i)];
        }
        x
    }
}

pub fn dot<T: Num>(a: &[T], b: &[T]) -> T {
    let mut s = T::default();
    for (x, y) in a.iter().zip(b) {
        s += *x * *y;
    }
    s
}

/// Eigenvalues (ascending) and eigenvectors (rows) of a dense real symmetric
/// matrix: Householder reduction and implicit QL.
pub fn sym_eig(a: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    assert!(n > 0 && a.iter().all(|r| r.len() == n), "sym_eig: need a square matrix");
    let mut z: Vec<Vec<f64>> = a.to_vec();
    let (mut d, mut e) = (vec![0.0; n], vec![0.0; n]);
    for i in (1..n).rev() {
        let mut h = 0.0;
        if i > 1 {
            let scale: f64 = z[i][..i].iter().map(|x| x.abs()).sum();
            if scale == 0.0 {
                e[i] = z[i][i - 1];
            } else {
                for x in &mut z[i][..i] {
                    *x /= scale;
                    h += *x * *x;
                }
                let f = z[i][i - 1];
                let g = -h.sqrt().copysign(f);
                e[i] = scale * g;
                h -= f * g;
                z[i][i - 1] = f - g;
                let vi: Vec<f64> = z[i][..i].to_vec();
                let mut ff = 0.0;
                for j in 0..i {
                    z[j][i] = vi[j] / h;
                    let mut g = 0.0;
                    for k in 0..=j {
                        g += z[j][k] * vi[k];
                    }
                    for k in j + 1..i {
                        g += z[k][j] * vi[k];
                    }
                    e[j] = g / h;
                    ff += e[j] * vi[j];
                }
                let hh = ff / (h + h);
                for j in 0..i {
                    let f = vi[j];
                    let g = e[j] - hh * f;
                    e[j] = g;
                    for k in 0..=j {
                        z[j][k] -= f * e[k] + g * vi[k];
                    }
                }
            }
        } else {
            e[i] = z[i][i - 1];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;
    for i in 0..n {
        if d[i] != 0.0 {
            // Accumulate: Z <- Z - (Z u) u^T / h, row-friendly.
            let ui: Vec<f64> = z[i][..i].to_vec();
            let mut g = vec![0.0; i];
            for k in 0..i {
                let f = ui[k];
                for j in 0..i {
                    g[j] += f * z[k][j];
                }
            }
            for k in 0..i {
                let f = z[k][i];
                for j in 0..i {
                    z[k][j] -= g[j] * f;
                }
            }
        }
        d[i] = z[i][i];
        z[i][i] = 1.0;
        for j in 0..i {
            z[j][i] = 0.0;
            z[i][j] = 0.0;
        }
    }
    // Rows as eigenvectors: transpose once, then rotate rows.
    let mut v: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| z[j][i]).collect()).collect();
    ql(&mut d, &mut e, &mut v);
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| d[i].total_cmp(&d[j]));
    (idx.iter().map(|&i| d[i]).collect(), idx.iter().map(|&i| std::mem::take(&mut v[i])).collect())
}

/// Implicit QL on a tridiagonal matrix: diagonal `d`, subdiagonal `e[1..]`.
/// Rows of `v` are rotated along.
pub fn ql(d: &mut [f64], e: &mut [f64], v: &mut [Vec<f64>]) {
    let n = d.len();
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;
    for l in 0..n {
        for it in 0.. {
            let mut m = l;
            while m + 1 < n {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            assert!(it < 80, "ql: no convergence for eigenvalue {l}");
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + r.copysign(g));
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut early = false;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    early = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                let (lo, hi) = v.split_at_mut(i + 1);
                for (x, y) in lo[i].iter_mut().zip(hi[0].iter_mut()) {
                    let f = *y;
                    *y = s * *x + c * f;
                    *x = c * *x - s * f;
                }
            }
            if early {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
}

/// Lowest `want` solutions of `H x = E S x` by Lanczos on `(H - sigma S)^-1 S`
/// with full reorthogonalisation. `sigma` must lie below the spectrum.
/// Eigenvectors are S-normalised. Panics if they do not converge.
pub fn lowest_states(h: &Banded<f64>, s: &Banded<f64>, sigma: f64, want: usize, tol: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = h.n;
    let want = want.min(n);
    let lu = h.axpy(-sigma, s).lu();
    // A fixed pseudo-random start has weight on every state.
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut q: Vec<f64> = (0..n)
        .map(|_| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed as f64 / u64::MAX as f64 - 0.3
        })
        .collect();
    let mut sq = s.mul_vec(&q);
    let nrm = dot(&q, &sq).sqrt();
    q.iter_mut().chain(sq.iter_mut()).for_each(|x| *x /= nrm);
    let (mut qs, mut sqs) = (vec![q], vec![sq]);
    let (mut al, mut be) = (vec![], vec![0.0]);
    let max = (10 * want + 200).min(n);
    loop {
        let j = al.len();
        let mut w = lu.solve(&sqs[j]);
        al.push(dot(&w, &sqs[j]));
        for _ in 0..2 {
            for (q, sq) in qs.iter().zip(&sqs) {
                let c = dot(&w, sq);
                for (x, y) in w.iter_mut().zip(q) {
                    *x -= c * y;
                }
            }
        }
        let sw = s.mul_vec(&w);
        let b = dot(&w, &sw).max(0.0).sqrt();
        let m = al.len();
        let done = b < 1e-14 * al[0].abs();
        if m >= max || done || (m > want + 10 && m.is_multiple_of(20)) {
            let mut d = al.clone();
            let mut e = be.clone();
            let mut v: Vec<Vec<f64>> = (0..m).map(|i| (0..m).map(|j| f64::from(i == j)).collect()).collect();
            ql(&mut d, &mut e, &mut v);
            let mut idx: Vec<usize> = (0..m).collect();
            idx.sort_by(|&i, &j| d[j].total_cmp(&d[i]));
            idx.truncate(want);
            // residual of the Ritz pair, translated to an energy error
            let worst = idx.iter().map(|&i| (b * v[i][m - 1]).powi(2) / d[i].powi(3).abs()).fold(0.0, f64::max);
            if worst < tol || done {
                let vecs: Vec<Vec<f64>> = idx
                    .iter()
                    .map(|&i| {
                        let mut x = vec![0.0; n];
                        for (c, q) in v[i].iter().zip(&qs) {
                            for (a, b) in x.iter_mut().zip(q) {
                                *a += c * b;
                            }
                        }
                        // Ritz vectors keep traces of the random start at the top of the
                        // spectrum, which a Rayleigh quotient magnifies. One more step kills them.
                        let mut x = lu.solve(&s.mul_vec(&x));
                        let nrm = dot(&x, &s.mul_vec(&x)).sqrt();
                        x.iter_mut().for_each(|v| *v /= nrm);
                        x
                    })
                    .collect();
                let vals = vecs.iter().map(|x| dot(x, &h.mul_vec(x)) / dot(x, &s.mul_vec(x))).collect();
                return (vals, vecs);
            }
            assert!(m < max, "lowest_states: {want} states not converged after {m} steps, error {worst:.1e} > {tol:.1e}");
        }
        w.iter_mut().for_each(|x| *x /= b);
        sqs.push(sw.into_iter().map(|x| x / b).collect());
        qs.push(w);
        be.push(b);
    }
}

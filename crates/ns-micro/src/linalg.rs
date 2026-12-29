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
    /// `D A D` with a diagonal `D`.
    pub fn scaled(&self, d: &[f64]) -> Self {
        assert_eq!(d.len(), self.n, "Banded::scaled: length");
        let mut o = self.clone();
        for i in 0..self.n {
            for j in i.saturating_sub(self.k)..(i + self.k + 1).min(self.n) {
                let p = o.at(i, j);
                o.a[p] = o.a[p].scale(d[i] * d[j]);
            }
        }
        o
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

/// Dense complex symmetric matrix, row-major.
#[derive(Clone, Debug)]
pub struct Sym {
    pub n: usize,
    pub a: Vec<C64>,
}
impl Sym {
    pub fn zeros(n: usize) -> Sym {
        Sym { n, a: vec![C64::default(); n * n] }
    }
    pub fn add(&mut self, i: usize, j: usize, v: C64) {
        self.a[i * self.n + j] += v;
        if i != j {
            self.a[j * self.n + i] += v;
        }
    }
    pub fn mul_vec(&self, x: &[C64]) -> Vec<C64> {
        self.a.chunks_exact(self.n).map(|r| dot(r, x)).collect()
    }
    /// Reduce to tridiagonal form `T = Q^T A Q` by complex orthogonal reflections,
    /// carrying the rows of `b` along: on return `b_k <- Q^T b_k`.
    /// The reflections keep the bilinear product `x^T y`, not the norm, so they can
    /// grow; `Tri::growth` reports the largest factor met. A real reflection onto a
    /// random first axis comes first: starting from a physical state the Krylov
    /// vectors of a complex-scaled problem run into near-isotropic ones.
    pub fn tridiagonalise(mut self, b: &mut [Vec<C64>]) -> Tri {
        let n = self.n;
        let first = self.scramble(b);
        let (mut d, mut e) = (vec![C64::default(); n], vec![C64::default(); n]);
        let mut refl = Vec::with_capacity(n.saturating_sub(2));
        let mut growth = 1.0f64;
        // Lower triangle, reflected so that the active block shrinks from the end:
        // row i of `re`/`im` holds A[n-1-i][n-1-j], j <= i.
        let tri = |i: usize| i * (i + 1) / 2;
        let (mut re, mut im) = (vec![0.0; tri(n)], vec![0.0; tri(n)]);
        for i in 0..n {
            for j in 0..=i {
                let x = self.a[(n - 1 - i) * n + n - 1 - j];
                re[tri(i) + j] = x.re;
                im[tri(i) + j] = x.im;
            }
        }
        drop(std::mem::take(&mut self.a));
        let (mut vr, mut vi, mut pr, mut pi) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for c in 0..n.saturating_sub(1) {
            let m = n - 1 - c; // size of the remaining block; its row m is column c
            d[c] = c64(re[tri(m) + m], im[tri(m) + m]);
            // v[j] belongs to original row n-1-j; the first subdiagonal entry is v[m-1].
            vr[..m].copy_from_slice(&re[tri(m)..tri(m) + m]);
            vi[..m].copy_from_slice(&im[tri(m)..tri(m) + m]);
            let at = |r: &[f64], i: &[f64], k: usize| c64(r[k], i[k]);
            let top = at(&vr, &vi, m - 1);
            let tail: f64 = vr[..m - 1].iter().chain(&vi[..m - 1]).map(|x| x * x).sum();
            if tail == 0.0 {
                e[c + 1] = top;
                refl.push((vec![], C64::default()));
                continue;
            }
            let ss = c64(
                vr[..m].iter().zip(&vi[..m]).map(|(a, b)| a * a - b * b).sum(),
                2.0 * vr[..m].iter().zip(&vi[..m]).map(|(a, b)| a * b).sum::<f64>(),
            );
            let mut s = ss.root();
            // Sign that avoids cancellation.
            if (top + s).norm2() < (top - s).norm2() {
                s = -s;
            }
            growth = growth.max((tail + top.norm2()) / ss.mag().max(1e-300));
            let h = ss + s * top; // v'^T v' / 2 with v' = v + s e_1
            vr[m - 1] += s.re;
            vi[m - 1] += s.im;
            e[c + 1] = -s;
            let hi = c64(1.0, 0.0) / h;
            // p = A v / h, K = v^T p / 2h, q = p - K v, A <- A - v q^T - q v^T
            rank2(&mut re[..tri(m)], &mut im[..tri(m)], &vr[..m], &vi[..m], &mut pr[..m], &mut pi[..m], hi);
            let v: Vec<C64> = (0..m).rev().map(|k| c64(vr[k], vi[k])).collect();
            for bk in b.iter_mut() {
                let f = dot(&v, &bk[c + 1..]) * hi;
                for (x, vj) in bk[c + 1..].iter_mut().zip(&v) {
                    *x -= f * *vj;
                }
            }
            refl.push((v, hi));
        }
        d[n - 1] = c64(re[0], im[0]);
        Tri { d, e, first, refl, growth }
    }
    /// `P A P`, `P = 1 - v v^T` with fixed pseudo-random `v`; returns `v`.
    fn scramble(&mut self, b: &mut [Vec<C64>]) -> Vec<f64> {
        let n = self.n;
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut v: Vec<f64> = (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                x as f64 / u64::MAX as f64 - 0.5
            })
            .collect();
        let h = (2.0 / v.iter().map(|a| a * a).sum::<f64>()).sqrt();
        v.iter_mut().for_each(|a| *a *= h);
        for row in self.a.chunks_exact_mut(n) {
            reflect(&v, row);
        }
        // Columns of the result are rows of its transpose.
        let mut f = vec![C64::default(); n];
        for (row, vi) in self.a.chunks_exact(n).zip(&v) {
            for (f, a) in f.iter_mut().zip(row) {
                *f += a.scale(*vi);
            }
        }
        for (row, vi) in self.a.chunks_exact_mut(n).zip(&v) {
            for (a, f) in row.iter_mut().zip(&f) {
                *a -= f.scale(*vi);
            }
        }
        for b in b {
            reflect(&v, b);
        }
        v
    }
    /// All eigenvalues and c-normalised eigenvectors (rows), ascending real part.
    pub fn eig(&self) -> (Vec<C64>, Vec<Vec<C64>>) {
        let n = self.n;
        let mut q: Vec<Vec<C64>> = (0..n).map(|i| (0..n).map(|j| c64(f64::from(i == j), 0.0)).collect()).collect();
        let t = self.clone().tridiagonalise(&mut q);
        // Rows of q hold Q^T e_i, that is Q itself; the eigenvectors are Q z.
        let (mut d, mut e) = (t.d.clone(), t.e.clone());
        let mut v: Vec<Vec<C64>> = (0..n).map(|i| (0..n).map(|j| q[j][i]).collect()).collect();
        cql(&mut d, &mut e, &mut v);
        let mut idx: Vec<usize> = (0..n).collect();
        idx.sort_by(|&i, &j| d[i].re.total_cmp(&d[j].re));
        (idx.iter().map(|&i| d[i]).collect(), idx.iter().map(|&i| std::mem::take(&mut v[i])).collect())
    }
}

/// One Householder step on a packed lower triangle.
fn rank2(re: &mut [f64], im: &mut [f64], vr: &[f64], vi: &[f64], pr: &mut [f64], pi: &mut [f64], hi: C64) {
    #[cfg(target_arch = "x86_64")]
    {
        #[target_feature(enable = "avx2,fma")]
        unsafe fn wide(re: &mut [f64], im: &mut [f64], vr: &[f64], vi: &[f64], pr: &mut [f64], pi: &mut [f64], hi: C64) {
            rank2_body(re, im, vr, vi, pr, pi, hi);
        }
        if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
            // SAFETY: the features were just detected.
            return unsafe { wide(re, im, vr, vi, pr, pi, hi) };
        }
    }
    rank2_body(re, im, vr, vi, pr, pi, hi);
}
#[inline(always)]
fn rank2_body(re: &mut [f64], im: &mut [f64], vr: &[f64], vi: &[f64], pr: &mut [f64], pi: &mut [f64], hi: C64) {
    let m = vr.len();
    pr.fill(0.0);
    pi.fill(0.0);
    // p = A v from the lower triangle: row i serves p[i] and p[..i].
    let mut o = 0;
    for i in 0..m {
        let (rr, ri) = (&re[o..o + i], &im[o..o + i]);
        let (xr, xi) = (vr[i], vi[i]);
        let mut s = [[0.0f64; 4]; 2];
        let (pr0, pi0) = (&mut pr[..i], &mut pi[..i]);
        let (vr0, vi0) = (&vr[..i], &vi[..i]);
        let k4 = i / 4 * 4;
        let mut k = 0;
        while k < k4 {
            for l in 0..4 {
                let (a, b) = (rr[k + l], ri[k + l]);
                s[0][l] += a * vr0[k + l] - b * vi0[k + l];
                s[1][l] += a * vi0[k + l] + b * vr0[k + l];
                pr0[k + l] += a * xr - b * xi;
                pi0[k + l] += a * xi + b * xr;
            }
            k += 4;
        }
        for k in k4..i {
            let (a, b) = (rr[k], ri[k]);
            s[0][0] += a * vr0[k] - b * vi0[k];
            s[1][0] += a * vi0[k] + b * vr0[k];
            pr0[k] += a * xr - b * xi;
            pi0[k] += a * xi + b * xr;
        }
        let (a, b) = (re[o + i], im[o + i]);
        pr[i] += s[0].iter().sum::<f64>() + a * xr - b * xi;
        pi[i] += s[1].iter().sum::<f64>() + a * xi + b * xr;
        o += i + 1;
    }
    let mut k = C64::default();
    for i in 0..m {
        let p = c64(pr[i], pi[i]) * hi;
        pr[i] = p.re;
        pi[i] = p.im;
        k += p * c64(vr[i], vi[i]);
    }
    k = k * hi.scale(0.5);
    for i in 0..m {
        let q = k * c64(vr[i], vi[i]);
        pr[i] -= q.re;
        pi[i] -= q.im;
    }
    let mut o = 0;
    for i in 0..m {
        let (xr, xi, qr, qi) = (vr[i], vi[i], pr[i], pi[i]);
        let n = i + 1;
        let (rr, ri) = (&mut re[o..o + n], &mut im[o..o + n]);
        let (vr0, vi0, pr0, pi0) = (&vr[..n], &vi[..n], &pr[..n], &pi[..n]);
        for k in 0..n {
            rr[k] -= xr * pr0[k] - xi * pi0[k] + qr * vr0[k] - qi * vi0[k];
            ri[k] -= xr * pi0[k] + xi * pr0[k] + qr * vi0[k] + qi * vr0[k];
        }
        o += n;
    }
}

/// `x <- (1 - v v^T) x` with `v^T v = 2`.
fn reflect(v: &[f64], x: &mut [C64]) {
    let f = x.iter().zip(v).fold(C64::default(), |s, (a, b)| s + a.scale(*b));
    for (x, v) in x.iter_mut().zip(v) {
        *x -= f.scale(*v);
    }
}

/// Complex symmetric tridiagonal matrix: diagonal `d`, off-diagonal `e[1..]`.
#[derive(Clone, Debug)]
pub struct Tri {
    pub d: Vec<C64>,
    pub e: Vec<C64>,
    first: Vec<f64>,
    refl: Vec<(Vec<C64>, C64)>,
    pub growth: f64,
}
impl Tri {
    /// `(T - z)^{-1} b` by elimination with row pivoting.
    pub fn solve(&self, z: C64, b: &[C64]) -> Vec<C64> {
        let n = self.d.len();
        let zero = C64::default();
        let mut x = b.to_vec();
        // Rows (u0, u1, u2) of the upper factor.
        let mut u = Vec::with_capacity(n);
        let (mut p, mut q) = (self.d[0] - z, if n > 1 { self.e[1] } else { zero });
        for i in 0..n - 1 {
            let (a, bb, c) = (self.e[i + 1], self.d[i + 1] - z, if i + 2 < n { self.e[i + 2] } else { zero });
            if a.norm2() > p.norm2() {
                let f = p / a;
                u.push((a, bb, c));
                x.swap(i, i + 1);
                let xi = x[i];
                x[i + 1] -= f * xi;
                (p, q) = (q - f * bb, -(f * c));
            } else {
                let f = a / p;
                u.push((p, q, zero));
                let xi = x[i];
                x[i + 1] -= f * xi;
                (p, q) = (bb - f * q, c);
            }
        }
        if p.norm2() == 0.0 {
            p = c64(1e-300, 0.0);
        }
        u.push((p, zero, zero));
        for i in (0..n).rev() {
            let mut s = x[i];
            if i + 1 < n {
                s -= u[i].1 * x[i + 1];
            }
            if i + 2 < n {
                s -= u[i].2 * x[i + 2];
            }
            x[i] = s / u[i].0;
        }
        x
    }
    /// Map coefficients in the tridiagonal basis back: `Q x`.
    pub fn back(&self, mut x: Vec<C64>) -> Vec<C64> {
        for (c, (v, hi)) in self.refl.iter().enumerate().rev() {
            if v.is_empty() {
                continue;
            }
            let f = dot(v, &x[c + 1..]) * *hi;
            for (y, vj) in x[c + 1..].iter_mut().zip(v) {
                *y -= f * *vj;
            }
        }
        reflect(&self.first, &mut x);
        x
    }
    /// The transposed map, `Q^T x`: a vector into the tridiagonal basis.
    pub fn forward(&self, mut x: Vec<C64>) -> Vec<C64> {
        reflect(&self.first, &mut x);
        for (c, (v, hi)) in self.refl.iter().enumerate() {
            if v.is_empty() {
                continue;
            }
            let f = dot(v, &x[c + 1..]) * *hi;
            for (y, vj) in x[c + 1..].iter_mut().zip(v) {
                *y -= f * *vj;
            }
        }
        x
    }
    /// Eigenvalues, with the rows of `v` rotated along.
    pub fn eigenvalues(&self, v: &mut [Vec<C64>]) -> Vec<C64> {
        let (mut d, mut e) = (self.d.clone(), self.e.clone());
        cql(&mut d, &mut e, v);
        d
    }
}

/// Implicit QL for a complex symmetric tridiagonal matrix (bilinear, not Hermitian).
fn cql(d: &mut [C64], e: &mut [C64], v: &mut [Vec<C64>]) {
    let n = d.len();
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = C64::default();
    let one = c64(1.0, 0.0);
    for l in 0..n {
        for it in 0.. {
            let mut m = l;
            while m + 1 < n && e[m].mag() > f64::EPSILON * (d[m].mag() + d[m + 1].mag()) {
                m += 1;
            }
            if m == l {
                break;
            }
            assert!(it < 200, "cql: no convergence for eigenvalue {l} of {n}");
            let g = (d[l + 1] - d[l]) / e[l].scale(2.0);
            let mut r = (g * g + one).root();
            if (g + r).norm2() < (g - r).norm2() {
                r = -r;
            }
            let mut g = d[m] - d[l] + e[l] / (g + r);
            let (mut s, mut c, mut p) = (one, one, C64::default());
            let mut early = false;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                r = (f * f + g * g).root();
                e[i + 1] = r;
                if r.norm2() < 1e-28 * (f.norm2() + g.norm2()) {
                    // Isotropic vector: deflate here and restart with a new shift.
                    d[i + 1] -= p;
                    e[m] = C64::default();
                    early = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + (c * b).scale(2.0);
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
            e[m] = C64::default();
        }
    }
}

//! Complex arithmetic and the 4x4 complex Schur decomposition used by the
//! condensed-surface boundary problem. Own code (PRD contract: kernels are ours).

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct C {
    pub re: f64,
    pub im: f64,
}

pub const ZERO: C = C { re: 0.0, im: 0.0 };
pub const ONE: C = C { re: 1.0, im: 0.0 };
pub const I: C = C { re: 0.0, im: 1.0 };

#[inline(always)]
pub const fn c(re: f64, im: f64) -> C {
    C { re, im }
}

impl C {
    #[inline(always)]
    pub fn conj(self) -> C {
        c(self.re, -self.im)
    }
    #[inline(always)]
    pub fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    #[inline(always)]
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    /// Principal square root (Re >= 0).
    pub fn sqrt(self) -> C {
        if self.re == 0.0 && self.im == 0.0 {
            return ZERO;
        }
        let m = self.abs();
        if self.re >= 0.0 {
            let t = (0.5 * (m + self.re)).sqrt();
            c(t, 0.5 * self.im / t)
        } else {
            let t = (0.5 * (m - self.re)).sqrt();
            let s = if self.im < 0.0 { -t } else { t };
            c(0.5 * self.im / s, s)
        }
    }
    #[inline(always)]
    pub fn inv(self) -> C {
        // Smith's algorithm: no overflow for |z| up to the f64 range.
        if self.re.abs() >= self.im.abs() {
            let r = self.im / self.re;
            let d = self.re + self.im * r;
            c(1.0 / d, -r / d)
        } else {
            let r = self.re / self.im;
            let d = self.re * r + self.im;
            c(r / d, -1.0 / d)
        }
    }
    #[inline(always)]
    pub fn scale(self, s: f64) -> C {
        c(self.re * s, self.im * s)
    }
}

impl Add for C {
    type Output = C;
    #[inline(always)]
    fn add(self, o: C) -> C {
        c(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C {
    type Output = C;
    #[inline(always)]
    fn sub(self, o: C) -> C {
        c(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C {
    type Output = C;
    #[inline(always)]
    fn mul(self, o: C) -> C {
        c(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Div for C {
    type Output = C;
    #[inline(always)]
    fn div(self, o: C) -> C {
        self * o.inv()
    }
}
impl Neg for C {
    type Output = C;
    #[inline(always)]
    fn neg(self) -> C {
        c(-self.re, -self.im)
    }
}
impl AddAssign for C {
    #[inline(always)]
    fn add_assign(&mut self, o: C) {
        *self = *self + o;
    }
}
impl SubAssign for C {
    #[inline(always)]
    fn sub_assign(&mut self, o: C) {
        *self = *self - o;
    }
}

pub type M4 = [[C; 4]; 4];
pub type M2 = [[C; 2]; 2];

/// Unitary 2x2 acting on rows/columns (p, p+1): [[cs, sn], [-conj(sn), cs]]
/// with cs real, chosen so that the rotation maps (a, b) to (r, 0).
#[inline(always)]
fn givens(a: C, b: C) -> (f64, C) {
    let nb = b.norm2();
    if nb == 0.0 {
        return (1.0, ZERO);
    }
    let na = a.norm2();
    if na == 0.0 {
        return (0.0, ONE);
    }
    let r = (na + nb).sqrt();
    let aa = na.sqrt();
    let cs = aa / r;
    // sn = (a/|a|) conj(b) / r
    let sn = (a.scale(1.0 / aa) * b.conj()).scale(1.0 / r);
    (cs, sn)
}

#[inline(always)]
fn rot_rows(m: &mut M4, p: usize, cs: f64, sn: C, from: usize) {
    for j in from..4 {
        let (x, y) = (m[p][j], m[p + 1][j]);
        m[p][j] = x.scale(cs) + sn * y;
        m[p + 1][j] = y.scale(cs) - sn.conj() * x;
    }
}
#[inline(always)]
fn rot_cols(m: &mut M4, p: usize, cs: f64, sn: C, to: usize) {
    for row in m.iter_mut().take(to) {
        let (x, y) = (row[p], row[p + 1]);
        row[p] = x.scale(cs) + sn.conj() * y;
        row[p + 1] = y.scale(cs) - sn * x;
    }
}

/// Complex Schur form A = Z T Z^+, T upper triangular, Z unitary.
/// Shifted QR on the Hessenberg form. Panics if it does not converge.
pub fn schur4(a: &M4) -> (M4, M4) {
    let (t, z, _) = schur4_counted(a);
    (t, z)
}
/// The same with the number of QR sweeps.
fn schur4_counted(a: &M4) -> (M4, M4, usize) {
    let mut sweeps = 0;
    let mut t = *a;
    let mut z = [[ZERO; 4]; 4];
    for (i, row) in z.iter_mut().enumerate() {
        row[i] = ONE;
    }
    // Hessenberg by Givens rotations on adjacent rows, bottom up.
    for col in 0..2 {
        for p in ((col + 1)..3).rev() {
            let (cs, sn) = givens(t[p][col], t[p + 1][col]);
            rot_rows(&mut t, p, cs, sn, 0);
            rot_cols(&mut t, p, cs, sn, 4);
            rot_cols(&mut z, p, cs, sn, 4);
            t[p + 1][col] = ZERO;
        }
    }
    let mut hi = 3usize;
    let mut iter = 0;
    while hi > 0 {
        let s = t[hi][hi].abs() + t[hi - 1][hi - 1].abs();
        let s = if s == 0.0 { 1.0 } else { s };
        // deflate
        let mut lo = hi;
        while lo > 0 {
            let sub = t[lo][lo - 1].re.abs() + t[lo][lo - 1].im.abs();
            let d = t[lo][lo].abs() + t[lo - 1][lo - 1].abs();
            if sub <= 1e-16 * if d == 0.0 { s } else { d } {
                t[lo][lo - 1] = ZERO;
                break;
            }
            lo -= 1;
        }
        if lo == hi {
            hi -= 1;
            iter = 0;
            continue;
        }
        iter += 1;
        sweeps += 1;
        assert!(iter < 80, "schur4: no convergence for {a:?}");
        // Wilkinson shift from the trailing 2x2.
        let (p, q, r, d) = (t[hi - 1][hi - 1], t[hi - 1][hi], t[hi][hi - 1], t[hi][hi]);
        let shift = if iter % 11 == 0 {
            d + c(r.abs(), 0.0)
        } else {
            let half = (p - d).scale(0.5);
            let disc = (half * half + q * r).sqrt();
            let (l1, l2) = (d + half + disc, d + half - disc);
            if (l1 - d).norm2() < (l2 - d).norm2() { l1 } else { l2 }
        };
        // one implicit single-shift sweep on the active block lo..=hi
        let mut x = t[lo][lo] - shift;
        let mut y = t[lo + 1][lo];
        for k in lo..hi {
            let (cs, sn) = givens(x, y);
            rot_rows(&mut t, k, cs, sn, k.saturating_sub(1));
            rot_cols(&mut t, k, cs, sn, (k + 3).min(4));
            rot_cols(&mut z, k, cs, sn, 4);
            if k > lo {
                t[k + 1][k - 1] = ZERO;
            }
            if k + 1 < hi {
                x = t[k + 1][k];
                y = t[k + 2][k];
            }
        }
    }
    (t, z, sweeps)
}

/// Swap the adjacent diagonal elements p and p+1 of an upper-triangular T,
/// updating Z, so that the eigenvalue order changes and A = Z T Z^+ holds.
fn swap_schur(t: &mut M4, z: &mut M4, p: usize) {
    let (a, b, d) = (t[p][p], t[p][p + 1], t[p + 1][p + 1]);
    // eigenvector of [[a, b], [0, d]] for d is (b, d - a)
    let (cs, sn) = givens(b, d - a);
    rot_rows(t, p, cs, sn, 0);
    rot_cols(t, p, cs, sn, 4);
    rot_cols(z, p, cs, sn, 4);
    t[p + 1][p] = ZERO;
    t[p][p] = d;
    t[p + 1][p + 1] = a;
}

/// Orthonormal basis (two columns) of the invariant subspace of `a` whose
/// eigenvalues satisfy `want`. Exactly two must qualify. Works at repeated
/// eigenvalues, where eigenvectors do not.
pub fn invariant_pair(a: &M4, want: impl Fn(C, usize, &M4) -> bool) -> ([[C; 2]; 4], [C; 2]) {
    let (mut t, mut z) = schur4(a);
    let flags: Vec<bool> = (0..4).map(|i| want(t[i][i], i, &t)).collect();
    let n = flags.iter().filter(|f| **f).count();
    assert!(
        n == 2,
        "invariant_pair: {n} eigenvalues qualify, need 2; eigenvalues {:?}",
        (0..4).map(|i| t[i][i]).collect::<Vec<_>>()
    );
    let mut flags = [flags[0], flags[1], flags[2], flags[3]];
    // bubble the wanted ones to the front
    for _ in 0..4 {
        for p in 0..3 {
            if !flags[p] && flags[p + 1] {
                swap_schur(&mut t, &mut z, p);
                flags.swap(p, p + 1);
            }
        }
    }
    let mut out = [[ZERO; 2]; 4];
    for i in 0..4 {
        out[i] = [z[i][0], z[i][1]];
    }
    (out, [t[0][0], t[1][1]])
}

/// Solve A X = B for 4x4 A and 4x2 B by Gaussian elimination with partial
/// pivoting. Panics on a singular matrix.
pub fn solve4x2(a: &M4, b: &[[C; 2]; 4]) -> [[C; 2]; 4] {
    let mut m = *a;
    let mut x = *b;
    for k in 0..4 {
        let mut piv = k;
        for i in k + 1..4 {
            if m[i][k].norm2() > m[piv][k].norm2() {
                piv = i;
            }
        }
        assert!(m[piv][k].norm2() > 0.0, "solve4x2: singular matrix {a:?}");
        m.swap(k, piv);
        x.swap(k, piv);
        let inv = m[k][k].inv();
        for i in k + 1..4 {
            let f = m[i][k] * inv;
            if f == ZERO {
                continue;
            }
            for j in k + 1..4 {
                let v = f * m[k][j];
                m[i][j] -= v;
            }
            for j in 0..2 {
                let v = f * x[k][j];
                x[i][j] -= v;
            }
        }
    }
    for k in (0..4).rev() {
        for j in 0..2 {
            let mut s = x[k][j];
            for l in k + 1..4 {
                s -= m[k][l] * x[l][j];
            }
            x[k][j] = s / m[k][k];
        }
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mul(a: &M4, b: &M4) -> M4 {
        let mut o = [[ZERO; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    o[i][j] += a[i][k] * b[k][j];
                }
            }
        }
        o
    }

    /// Random matrices with entries in the unit square.
    fn random(n: usize) -> impl Iterator<Item = M4> {
        let mut s = 12345u64;
        (0..n).map(move |_| {
            let mut r = || {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
            };
            std::array::from_fn(|_| std::array::from_fn(|_| c(r(), r())))
        })
    }

    #[test]
    fn schur_reconstructs_random_matrices() {
        let (mut worst, mut sweeps, mut most) = (0.0f64, 0, 0);
        for a in random(2000) {
            let (t, z, n) = schur4_counted(&a);
            (sweeps, most) = (sweeps + n, most.max(n));
            let mut zh = z;
            for i in 0..4 {
                for j in 0..4 {
                    zh[i][j] = z[j][i].conj();
                    if i > j {
                        assert_eq!(t[i][j], ZERO, "T not triangular");
                    }
                }
            }
            let back = mul(&mul(&z, &t), &zh);
            for i in 0..4 {
                for j in 0..4 {
                    worst = worst.max((back[i][j] - a[i][j]).abs());
                }
            }
        }
        // Wilkinson's shift converges at least quadratically: two to three sweeps per eigenvalue
        let mean = sweeps as f64 / 2000.0;
        println!("schur4: max |Z T Z+ - A| = {worst:.2e}, tol 1e-13; sweeps: mean {mean:.3} (limit 10.1), most {most} (limit 17)");
        assert!(worst < 1e-13 && mean < 10.1 && most <= 17);
    }

    /// A V = V S for the span V of the two eigenvalues of largest imaginary part.
    #[test]
    fn invariant_pair_spans_an_invariant_subspace() {
        let mut worst = 0.0f64;
        for a in random(2000) {
            let top = |q: C, _: usize, t: &M4| (0..4).filter(|k| t[*k][*k].im > q.im).count() < 2;
            let (v, w) = invariant_pair(&a, top);
            let (t, _) = schur4(&a);
            let mut im: Vec<f64> = (0..4).map(|k| t[k][k].im).collect();
            im.sort_by(|x, y| y.total_cmp(x));
            worst = worst.max((w[0].im + w[1].im - im[0] - im[1]).abs());
            for j in 0..2 {
                let av: [C; 4] = std::array::from_fn(|i| (0..4).fold(ZERO, |s, k| s + a[i][k] * v[k][j]));
                // remove the projection on V; nothing must be left
                let p: [C; 2] = std::array::from_fn(|l| (0..4).fold(ZERO, |s, k| s + v[k][l].conj() * av[k]));
                for i in 0..4 {
                    worst = worst.max((av[i] - v[i][0] * p[0] - v[i][1] * p[1]).abs());
                }
            }
        }
        println!("invariant_pair: worst residual {worst:.2e}, tol 1e-12");
        assert!(worst < 1e-12);
    }

    #[test]
    fn sqrt_squares_back_in_every_quadrant() {
        for (re, im) in [(3.0, 4.0), (-3.0, 4.0), (-3.0, -4.0), (3.0, -4.0), (-2.0, 0.0), (0.0, 5.0)] {
            let w = c(re, im).sqrt();
            assert!((w * w - c(re, im)).abs() < 1e-14 && w.re >= 0.0);
        }
        // on the cut the root lies on the positive imaginary axis
        assert_eq!(c(-4.0, 0.0).sqrt(), c(0.0, 2.0));
    }

    #[test]
    fn arithmetic_by_hand() {
        let (a, b) = (c(1.0, 2.0), c(3.0, -4.0));
        assert_eq!(a + b, c(4.0, -2.0));
        assert_eq!(a - b, c(-2.0, 6.0));
        assert_eq!(a * b, c(11.0, 2.0));
        // (1 + 2i)(3 + 4i) / 25
        assert!((a / b - c(-0.2, 0.4)).abs() < 1e-16);
        assert_eq!(-a, c(-1.0, -2.0));
        let mut s = a;
        s += b;
        assert_eq!(s, c(4.0, -2.0));
        s -= a;
        assert_eq!(s, b);
        assert!((I.inv() + I).abs() == 0.0 && (a.inv() * a - ONE).abs() < 1e-16);
    }
}

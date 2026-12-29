//! Solvers against their defining equations on random matrices.
#![allow(clippy::needless_range_loop)]
use ns_micro::linalg::*;

struct Rng(u64);
impl Rng {
    fn f(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 as f64 / u64::MAX as f64 - 0.5
    }
}
fn cmax(v: impl Iterator<Item = C64>) -> f64 {
    v.map(|x| x.mag()).fold(0.0, f64::max)
}

#[test]
fn real_symmetric_eigenproblem() {
    let mut r = Rng(7);
    for n in [1, 2, 3, 17, 60] {
        let mut a = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in 0..=i {
                a[i][j] = r.f() * 10f64.powi((i % 5) as i32);
                a[j][i] = a[i][j];
            }
        }
        let (d, v) = sym_eig(&a);
        let mut worst = 0.0f64;
        for k in 0..n {
            for i in 0..n {
                worst = worst.max((dot(&a[i], &v[k]) - d[k] * v[k][i]).abs());
            }
            for l in 0..=k {
                worst = worst.max((dot(&v[k], &v[l]) - f64::from(k == l)).abs());
            }
            assert!(k == 0 || d[k] >= d[k - 1]);
        }
        println!("n = {n}: worst residual {worst:.1e}, tolerance 1e-10 (entries up to 1e4)");
        assert!(worst < 1e-10);
    }
}

#[test]
fn complex_symmetric_eigenproblem_and_response() {
    let mut r = Rng(99);
    for n in [1, 2, 3, 40, 90] {
        let mut a = Sym::zeros(n);
        for i in 0..n {
            for j in 0..i {
                a.add(i, j, c64(r.f(), 0.5 * r.f()));
            }
            a.add(i, i, c64(i as f64 * 0.3, -0.1 * i as f64));
        }
        let (d, v) = a.eig();
        let mut worst = 0.0f64;
        for k in 0..n {
            let av = a.mul_vec(&v[k]);
            worst = worst.max(cmax(av.iter().zip(&v[k]).map(|(x, y)| *x - d[k] * *y)));
            worst = worst.max((dot(&v[k], &v[k]) - c64(1.0, 0.0)).mag());
        }
        // b^T (A - z)^{-1} b three ways: spectral sum, tridiagonal solve, defining equation.
        let b: Vec<C64> = (0..n).map(|_| c64(r.f(), r.f())).collect();
        let z = c64(1.234, 0.4);
        let sum = v.iter().zip(&d).fold(C64::default(), |s, (x, e)| { let p = dot(x, &b); s + p * p / (*e - z) });
        let mut qb = vec![b.clone()];
        let t = a.clone().tridiagonalise(&mut qb);
        let y = t.solve(z, &qb[0]);
        let tri = dot(&qb[0], &y);
        let x = t.back(y);
        let ax = a.mul_vec(&x);
        let res = cmax((0..n).map(|i| ax[i] - z * x[i] - b[i]));
        println!("n = {n}: eigen residual {worst:.1e}, response {:.1e}, linear residual {res:.1e}, growth {:.1}; tolerance 1e-10 growth", (sum - tri).mag(), t.growth);
        let tol = 1e-10 * t.growth;
        assert!(worst < tol && (sum - tri).mag() < tol * (1.0 + sum.mag()) && res < tol);
    }
}

#[test]
fn banded_lu_solves() {
    let mut r = Rng(5);
    for (n, k) in [(1, 0), (5, 1), (30, 4), (30, 29)] {
        let mut a = Banded::<C64>::zeros(n, k);
        for i in 0..n {
            for j in i.saturating_sub(k)..(i + k + 1).min(n) {
                a.add(i, j, c64(r.f(), r.f()));
            }
        }
        let x: Vec<C64> = (0..n).map(|_| c64(r.f(), r.f())).collect();
        let y = a.clone().lu().solve(&a.mul_vec(&x));
        let err = cmax(x.iter().zip(&y).map(|(a, b)| *a - *b));
        println!("n = {n}, k = {k}: error {err:.1e}, tolerance 1e-10");
        assert!(err < 1e-10);
    }
}

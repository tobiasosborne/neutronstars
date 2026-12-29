//! Interpolation and quadrature helpers against polynomials known in closed form.
//! The special functions themselves are tested in `gaunt.rs` against `oracle/special.txt`.
use ns_micro::special::*;

/// `7 - 3 x + 0.5 x^2 + 0.25 x^5` with its first two derivatives.
fn poly(x: f64) -> (f64, f64, f64) {
    (7.0 - 3.0 * x + 0.5 * x * x + 0.25 * x.powi(5), -3.0 + x + 1.25 * x.powi(4), 1.0 + 5.0 * x.powi(3))
}

#[test]
fn chebyshev_nodes_are_the_roots() {
    let (a, b, n) = (1.5, 4.0, 7);
    let x = Cheb::nodes(a, b, n);
    assert_eq!(x.len(), n);
    for (k, x) in x.iter().enumerate() {
        // T_7(t) = 64 t^7 - 112 t^5 + 56 t^3 - 7 t
        let t = (2.0 * x - a - b) / (b - a);
        let t7 = 64.0 * t.powi(7) - 112.0 * t.powi(5) + 56.0 * t.powi(3) - 7.0 * t;
        println!("node {k}: {x:.15}, T_7 = {t7:.1e} (tol 1e-13)");
        assert!(t7.abs() < 1e-13 && (a..=b).contains(x));
    }
    assert!(x.windows(2).all(|w| w[0] > w[1]), "descending, as `fit` samples them");
    let mut seen = vec![];
    Cheb::fit(a, b, n, |x| { seen.push(x); 0.0 });
    assert_eq!(seen, x);
}

#[test]
fn chebyshev_series_reproduce_a_polynomial() {
    let (a, b) = (-0.7, 2.3);
    let c = Cheb::from_nodes(a, b, &Cheb::nodes(a, b, 9).iter().map(|&x| poly(x).0).collect::<Vec<_>>());
    let m = c.to_monomial();
    let mut worst = [0.0f64; 4];
    for i in 0..=40 {
        let x = a + (b - a) * i as f64 / 40.0;
        let ((p, d, dd), (q, e, ee)) = (poly(x), c.eval2(x));
        let t = (2.0 * x - a - b) / (b - a);
        let h = m.iter().rev().fold(0.0, |s, c| s * t + c);
        for (w, y) in worst.iter_mut().zip([(c.eval(x) - p).abs().max((h - p).abs()), (q - p).abs(), (e - d).abs(), (ee - dd).abs()]) {
            *w = w.max(y);
        }
    }
    println!("value {:.1e} (tol 1e-13), with derivatives {:.1e} {:.1e} {:.1e} (tol 1e-13, 1e-12, 1e-11)", worst[0], worst[1], worst[2], worst[3]);
    assert!(worst[0] < 1e-13 && worst[1] < 1e-13 && worst[2] < 1e-12 && worst[3] < 1e-11);
    // Degree 5: the higher coefficients vanish.
    assert!(c.c[6..].iter().all(|c| c.abs() < 1e-14));
    // Shortest series.
    let l = Cheb::fit(0.0, 2.0, 2, |x| 3.0 * x + 1.0);
    assert!((l.eval(0.3) - 1.9).abs() < 1e-15 && l.to_monomial().iter().zip([4.0, 3.0]).all(|(a, b)| (a - b).abs() < 1e-14));
}

#[test]
fn gauss_legendre_is_exact_to_degree_2n_minus_1() {
    let mut worst = 0.0f64;
    for n in [1usize, 2, 3, 4, 10, 24, 64] {
        let (x, w) = gauss_legendre(n);
        assert!(x.windows(2).all(|v| v[0] < v[1]) && w.iter().all(|w| *w > 0.0));
        for p in [0, 1, 2 * n - 2, 2 * n - 1] {
            let s: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(p as i32)).sum();
            let e = if p % 2 == 0 { 2.0 / (p + 1) as f64 } else { 0.0 };
            worst = worst.max((s - e).abs());
        }
    }
    println!("worst moment error {worst:.1e} (tol 2e-14)");
    assert!(worst < 2e-14);
    // Two points: +-1/sqrt 3, weight 1.
    let (x, w) = gauss_legendre(2);
    assert!((x[1] - 1.0 / 3f64.sqrt()).abs() < 1e-15 && (w[0] - 1.0).abs() < 1e-14);
}

//! Vacuum polarisation against the closed form and the published fits.
use ns_micro::constants::*;
use ns_micro::vacuum::vacuum;

#[test]
fn matches_closed_form_and_limits() {
    let txt = include_str!("../oracle/vacuum.txt");
    let mut worst = 0.0f64;
    for l in txt.lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let c = vacuum(v[0] * b_qed());
        let e = [(c.a_hat, v[1]), (c.q, v[2]), (c.m, v[3])].map(|(x, y)| (x / y - 1.0).abs());
        println!("b = {}: a_hat {:.10e} q {:.10e} m {:.10e}, relative errors {e:.1?}", v[0], c.a_hat, c.q, c.m);
        worst = e.iter().fold(worst, |w, &e| w.max(e));
    }
    println!("worst {worst:.1e}, tolerance 1e-12");
    assert!(worst < 1e-12);
    let b = 1e-4;
    let c = vacuum(b * b_qed());
    let d = ALPHA_F / (45.0 * std::f64::consts::PI) * b * b;
    for (n, x, y) in [("a_hat", c.a_hat, -2.0 * d), ("q", c.q, 7.0 * d), ("m", c.m, -4.0 * d)] {
        println!("weak field {n}: expected {y:.10e}, computed {x:.10e}, tolerance 5e-8");
        assert!((x / y - 1.0).abs() < 5e-8);
    }
}

#[test]
fn published_fits_have_the_stated_errors() {
    // PLCH04 eqs. A7-A9 (opacity.vacuum-coeffs-fit), stated maxima 1.1 % at
    // b = 0.07, 2.3 % at 0.4, 4.2 % at 0.3. Verification target, never input.
    let pi = std::f64::consts::PI;
    let fa = |b: f64| -2.0 * ALPHA_F / (9.0 * pi) * (1.0 + b * b / 5.0 * (1.0 + 0.25487 * b.powf(0.75)) / (1.0 + 0.75 * b.powf(1.25))).ln();
    let fq = |b: f64| 7.0 * ALPHA_F / (45.0 * pi) * b * b * (1.0 + 1.2 * b) / (1.0 + 1.33 * b + 0.56 * b * b);
    let fm = |b: f64| -ALPHA_F / (3.0 * pi) * b * b / (3.75 + 2.7 * b.powf(1.25) + b * b);
    let (e1, e2, e3) = (
        fa(0.07) / vacuum(0.07 * b_qed()).a_hat - 1.0,
        fq(0.4) / vacuum(0.4 * b_qed()).q - 1.0,
        fm(0.3) / vacuum(0.3 * b_qed()).m - 1.0,
    );
    println!("fit errors: a_hat {:.3}% (stated 1.1), q {:.3}% (2.3), m {:.3}% (4.2)", 100.0 * e1, 100.0 * e2, 100.0 * e3);
    assert!((e1.abs() - 0.011).abs() < 5e-4 && (e2.abs() - 0.023).abs() < 5e-4 && (e3.abs() - 0.042).abs() < 5e-4);
}

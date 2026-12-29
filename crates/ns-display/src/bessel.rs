//! `J_0` and `J_1` for real arguments, to about 1e-13 absolute.

use std::f64::consts::PI;

/// Below this the trapezoidal rule on Bessel's integral is used, above it Hankel's expansion.
const SWITCH: f64 = 25.0;
/// Trapezoid points. The rule's error is `J_{POINTS}(x)`, below 1e-30 for `x <= 25`.
const POINTS: usize = 80;

/// `(J_0(x), J_1(x))`, `x >= 0`.
pub fn j01(x: f64) -> (f64, f64) {
    assert!(x >= 0.0 && x.is_finite(), "Bessel argument {x} must be finite and >= 0");
    if x < SWITCH {
        // J_n(x) = (1/pi) int_0^pi cos(n t - x sin t) dt, periodic trapezoid.
        let (mut j0, mut j1) = (0.0, 0.0);
        for k in 0..POINTS {
            let t = 2.0 * PI * (k as f64 + 0.5) / POINTS as f64;
            let (s, _) = t.sin_cos();
            j0 += (x * s).cos();
            j1 += (t - x * s).cos();
        }
        (j0 / POINTS as f64, j1 / POINTS as f64)
    } else {
        let one = |nu: f64| {
            // P and Q of Hankel's expansion, summed to the smallest term.
            let mu = 4.0 * nu * nu;
            let (mut p, mut q, mut term) = (1.0, 0.0, 1.0f64);
            for k in 1..40 {
                let f = k as f64;
                let next = term * (mu - (2.0 * f - 1.0).powi(2)) / (f * 8.0 * x);
                if next.abs() > term.abs() || next.abs() < 1e-18 {
                    break;
                }
                term = next;
                match k % 4 {
                    1 => q += term,
                    2 => p -= term,
                    3 => q -= term,
                    _ => p += term,
                }
            }
            let chi = x - (0.5 * nu + 0.25) * PI;
            (2.0 / (PI * x)).sqrt() * (p * chi.cos() - q * chi.sin())
        };
        (one(0.0), one(1.0))
    }
}

/// First positive root of `J_1` by bisection (`rt.airy-first-zero`).
pub fn j1_first_zero() -> f64 {
    let (mut a, mut b) = (3.0, 4.5);
    while b - a > 1e-15 * b {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            break;
        }
        if j01(m).1 > 0.0 { a = m } else { b = m }
    }
    0.5 * (a + b)
}

//! Gauss-Legendre quadrature on panels, with an a-posteriori error bound.
//!
//! Nodes come from Newton's iteration on the Legendre recurrence. The bound on
//! a panel is the difference between two rules of different order: an `n`-point rule
//! is exact to degree `2n - 1`, so for an integrand resolved by the panel the
//! low-order error dominates the difference and bounds the high-order error.
//! Panels where the difference exceeds the requested share are bisected.

/// Nodes and weights of the `n`-point Gauss-Legendre rule on `[-1, 1]`.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 1, "Gauss-Legendre needs n >= 1, got {n}");
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        // Tricomi's starting value, then Newton.
        let mut z = -(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let k = k as f64;
                (p0, p1) = (p1, ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k);
            }
            if n == 1 {
                p0 = 1.0;
                p1 = z;
            }
            dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
            let step = p1 / dp;
            z -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        x[i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
    (x, w)
}

/// A pair of rules used together.
#[derive(Clone, Debug)]
pub struct Pair {
    lo: (Vec<f64>, Vec<f64>),
    hi: (Vec<f64>, Vec<f64>),
}

impl Default for Pair {
    /// 7 and 10 points: exact for the product of up to 13 linear interpolants.
    fn default() -> Self {
        Pair { lo: gauss_legendre(7), hi: gauss_legendre(10) }
    }
}

/// Bisections for each interval, twice what a kink takes.
const BUDGET: usize = 48;
/// Bisections shared by the intervals that need more, for narrow lines.
const POOL: usize = 20_000;

/// Integral, error bound and the integral of the absolute value.
#[derive(Clone, Copy, Debug, Default)]
pub struct Integral {
    pub value: f64,
    pub error: f64,
    pub abs: f64,
}

impl Pair {
    /// Points of the high-order rule on `[a, b]` with their weights.
    pub fn nodes(&self, a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> + '_ {
        let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
        self.hi.0.iter().zip(&self.hi.1).map(move |(x, w)| (c + h * x, h * w))
    }

    fn panel(&self, f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> (f64, f64, f64) {
        let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
        let lo: f64 = self.lo.0.iter().zip(&self.lo.1).map(|(x, w)| w * f(c + h * x)).sum();
        let (mut hi, mut abs) = (0.0, 0.0);
        for (x, w) in self.hi.0.iter().zip(&self.hi.1) {
            let t = w * f(c + h * x);
            hi += t;
            abs += t.abs();
        }
        (hi * h, (hi - lo).abs() * h, abs * h)
    }

    /// Integrate over consecutive panels `knots[i]..knots[i+1]`. Panels whose bound
    /// exceeds `rtol` times their own absolute integral are bisected, up to 24 times and
    /// with at most `BUDGET` bisections per interval and `POOL` more for the whole integral:
    /// noise in `f` above `rtol` never converges. What stays unresolved is in the bound.
    /// The bound includes rounding: 8 eps times the absolute integral.
    pub fn integrate(&self, f: &dyn Fn(f64) -> f64, knots: &[f64], rtol: f64) -> Integral {
        let mut out = Integral::default();
        let mut stack = Vec::new();
        let mut pool = POOL;
        for k in knots.windows(2) {
            stack.push((k[0], k[1], 0));
            let mut budget = BUDGET;
            while let Some((a, b, depth)) = stack.pop() {
                let (v, e, m) = self.panel(f, a, b);
                if e > rtol * m && depth < 24 && budget + pool > 0 {
                    if budget > 0 { budget -= 1 } else { pool -= 1 }
                    let c = 0.5 * (a + b);
                    stack.push((a, c, depth + 1));
                    stack.push((c, b, depth + 1));
                } else {
                    out.value += v;
                    out.error += e;
                    out.abs += m;
                }
            }
        }
        out.error += 8.0 * f64::EPSILON * out.abs;
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_legendre_is_exact_to_degree_2n_minus_1_and_no_further() {
        for n in 1..=16 {
            let (x, w) = gauss_legendre(n);
            for d in 0..=2 * n {
                let got: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(d as i32)).sum();
                let want = if d % 2 == 0 { 2.0 / (d as f64 + 1.0) } else { 0.0 };
                let err = (got - want).abs();
                if d < 2 * n {
                    assert!(err < 4e-15, "n={n} d={d}: expected {want}, computed {got}, error {err:e}");
                } else {
                    assert!(err > 1e-10, "n={n} d={d} must not be exact, error {err:e}");
                }
            }
            assert!(x.windows(2).all(|p| p[0] < p[1]), "nodes ascend: {x:?}");
        }
    }

    #[test]
    fn bound_covers_the_error_on_smooth_and_kinked_integrands() {
        let p = Pair::default();
        type Case = (&'static str, Box<dyn Fn(f64) -> f64>, f64);
        let cases: Vec<Case> = vec![
            ("exp", Box::new(f64::exp), std::f64::consts::E - 1.0),
            ("kink", Box::new(|x| (x - 0.3).abs()), 0.5 * (0.09 + 0.49)),
            ("lorentz", Box::new(|x| 1.0 / (1e-4 + (x - 0.5) * (x - 0.5))), 200.0 * (50.0_f64).atan()),
            ("odd", Box::new(|x| x - 0.5), 0.0),
        ];
        for (name, f, want) in cases {
            let r = p.integrate(&*f, &[0.0, 1.0], 1e-12);
            let err = (r.value - want).abs();
            println!("{name}: expected {want}, computed {}, error {err:.2e}, bound {:.2e}", r.value, r.error);
            assert!(err <= r.error, "{name}: error {err:e} above bound {:e}", r.error);
            assert!(r.error <= 1e-9 * r.abs, "{name}: bound {:e} is loose", r.error);
        }
    }

    /// Evaluations, and the integral, of `f` over `knots` at 1e-12.
    fn counted(f: impl Fn(f64) -> f64, knots: &[f64]) -> (usize, Integral) {
        let n = std::cell::Cell::new(0);
        let r = Pair::default().integrate(
            &|x| {
                n.set(n.get() + 1);
                f(x)
            },
            knots,
            1e-12,
        );
        (n.get(), r)
    }

    /// Every bisection adds two panels of 7 + 10 points. A jump is followed down 24 times, noise until
    /// the 48 bisections of each interval and the shared 20 000 are gone.
    #[test]
    fn effort_is_limited() {
        let (n, r) = counted(|_| 3.0, &[0.0, 1.0, 4.0]);
        assert_eq!(n, 2 * 17);
        assert!((r.value - 12.0).abs() < 1e-14 && (r.abs - 12.0).abs() < 1e-14);
        let (n, r) = counted(|x| if x < 1.0 / 3.0 { 1.0 } else { -2.0 }, &[0.0, 1.0]);
        println!("jump: {n} evaluations, value {:.10}, bound {:.1e}, absolute integral {:.10}", r.value, r.error, r.abs);
        assert_eq!(n, (1 + 2 * 24) * 17);
        assert!((r.value + 1.0).abs() <= r.error && r.error < 1e-6);
        assert!((r.abs - 5.0 / 3.0).abs() < 1e-6);
        let noise = |x: f64| 1.0 + 1e-6 * ((x.to_bits().wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 40) as f64 / 16_777_216.0 - 0.5);
        for intervals in [1usize, 2, 3] {
            let knots: Vec<f64> = (0..=intervals).map(|k| k as f64).collect();
            let (n, r) = counted(noise, &knots);
            println!("noise on {intervals} intervals: {n} evaluations, value {:.9}, bound {:.1e}", r.value, r.error);
            assert_eq!(n, (intervals + 2 * (48 * intervals + 20_000)) * 17);
            assert!((r.value - intervals as f64).abs() <= r.error && r.error < 1e-6 * intervals as f64);
        }
    }
}

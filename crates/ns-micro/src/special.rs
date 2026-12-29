//! Special functions written here: Chebyshev fits of our own integrals,
//! modified Bessel functions, log-gamma, digamma, quadrature rules.

use std::sync::OnceLock;

/// Chebyshev series on `[a, b]`, built from samples of a function we compute.
#[derive(Clone, Debug)]
pub struct Cheb {
    pub a: f64,
    pub b: f64,
    pub c: Vec<f64>,
}

impl Cheb {
    /// Interpolate `f` at the `n` Chebyshev points of the first kind.
    pub fn fit(a: f64, b: f64, n: usize, mut f: impl FnMut(f64) -> f64) -> Self {
        assert!(b > a && n >= 2, "Cheb::fit: bad interval [{a}, {b}] or n = {n}");
        let pi = std::f64::consts::PI;
        let y: Vec<f64> = (0..n)
            .map(|k| {
                let t = (pi * (k as f64 + 0.5) / n as f64).cos();
                f(0.5 * (a + b) + 0.5 * (b - a) * t)
            })
            .collect();
        Self::from_nodes(a, b, &y)
    }
    /// Abscissae used by [`Cheb::fit`], in the same order.
    pub fn nodes(a: f64, b: f64, n: usize) -> Vec<f64> {
        let pi = std::f64::consts::PI;
        (0..n)
            .map(|k| 0.5 * (a + b) + 0.5 * (b - a) * (pi * (k as f64 + 0.5) / n as f64).cos())
            .collect()
    }
    /// Series from samples at [`Cheb::nodes`].
    pub fn from_nodes(a: f64, b: f64, y: &[f64]) -> Self {
        let n = y.len();
        let pi = std::f64::consts::PI;
        let c = (0..n)
            .map(|j| {
                let s: f64 = (0..n)
                    .map(|k| y[k] * (pi * j as f64 * (k as f64 + 0.5) / n as f64).cos())
                    .sum();
                s * if j == 0 { 1.0 } else { 2.0 } / n as f64
            })
            .collect();
        Cheb { a, b, c }
    }
    /// Clenshaw evaluation.
    #[inline]
    pub fn eval(&self, x: f64) -> f64 {
        let t = (2.0 * x - self.a - self.b) / (self.b - self.a);
        let (mut b1, mut b2) = (0.0, 0.0);
        for &c in self.c.iter().skip(1).rev() {
            let b0 = 2.0 * t * b1 - b2 + c;
            b2 = b1;
            b1 = b0;
        }
        t * b1 - b2 + self.c[0]
    }
    /// Value, first and second derivative.
    pub fn eval2(&self, x: f64) -> (f64, f64, f64) {
        let s = 2.0 / (self.b - self.a);
        let t = s * (x - self.a) - 1.0;
        // T_k, T_k', T_k'' by their three-term recurrences.
        let (mut p, mut q) = ([1.0, 0.0, 0.0], [t, 1.0, 0.0]);
        let mut o = [self.c[0], 0.0, 0.0];
        for &c in &self.c[1..] {
            for i in 0..3 {
                o[i] += c * q[i];
            }
            let n = [2.0 * t * q[0] - p[0], 2.0 * q[0] + 2.0 * t * q[1] - p[1], 4.0 * q[1] + 2.0 * t * q[2] - p[2]];
            (p, q) = (q, n);
        }
        (o[0], s * o[1], s * s * o[2])
    }
    /// Power-basis coefficients in `t` in `[-1, 1]`, lowest order first.
    pub fn to_monomial(&self) -> Vec<f64> {
        let n = self.c.len();
        let mut out = vec![0.0; n];
        let mut tm = vec![0.0; n]; // T_{k-1}
        let mut tk = vec![0.0; n]; // T_k
        tm[0] = 1.0;
        out[0] += self.c[0];
        if n > 1 {
            tk[1] = 1.0;
            out[1] += self.c[1];
        }
        for k in 2..n {
            let mut tn = vec![0.0; n];
            for i in 0..n {
                if i > 0 {
                    tn[i] += 2.0 * tk[i - 1];
                }
                tn[i] -= tm[i];
            }
            for i in 0..n {
                out[i] += self.c[k] * tn[i];
            }
            tm = tk;
            tk = tn;
        }
        out
    }
}

/// Gauss-Legendre nodes and weights on `[-1, 1]` by Newton iteration.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 1, "gauss_legendre: n = {n}");
    let (mut x, mut w) = (vec![0.0; n], vec![0.0; n]);
    let nf = n as f64;
    for i in 0..n {
        let mut z = -(std::f64::consts::PI * (i as f64 + 0.75) / (nf + 0.5)).cos();
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            if n == 1 {
                p0 = 1.0;
                p1 = z;
            }
            dp = nf * (z * p1 - p0) / (z * z - 1.0);
            let dz = p1 / dp;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        x[i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
    (x, w)
}

/// `int_0^inf exp(-x (cosh t - 1)) cosh(nu t) dt = e^x K_nu(x)`, by the
/// trapezoidal rule, which converges exponentially here. Slow reference path.
pub fn bessel_k_scaled_integral(nu: f64, x: f64) -> f64 {
    assert!(x > 0.0, "bessel_k_scaled_integral: x = {x}");
    // Strip half-width pi/2 with cos > 0: error ~ exp(-pi^2/h).
    // The peak narrows like x^{-1/2}, so the step does too.
    let h = 0.1 * (3.0 / x.sqrt()).min(1.0);
    let mut s = 0.5;
    let mut k = 1;
    loop {
        let t = h * k as f64;
        let term = (-2.0 * x * (0.5 * t).sinh().powi(2)).exp() * (nu * t).cosh();
        s += term;
        if term < 1e-18 * s {
            return h * s;
        }
        k += 1;
        assert!(k < 100_000, "bessel_k_scaled_integral: no convergence at x = {x}");
    }
}

use std::f64::consts::EULER_GAMMA as EULER;

/// `(e^x K_0(x), e^x K_1(x))`. Ascending series below `x = 2`; above, a
/// Chebyshev series in `4/x - 1` of our own integral, built on first use.
#[inline]
pub fn bessel_k01_scaled(x: f64) -> (f64, f64) {
    static TAB: OnceLock<[Cheb; 2]> = OnceLock::new();
    if x < 2.0 {
        assert!(x > 0.0, "bessel_k01_scaled: x = {x}");
        let y = 0.25 * x * x;
        let l = (0.5 * x).ln();
        // K0 = sum y^k/k!^2 (psi(k+1) - ln(x/2)); K1 from the matching series.
        let (mut t, mut psi) = (1.0, -EULER);
        let (mut k0, mut k1s) = (0.0, 0.0);
        let mut k = 0.0;
        while t > 1e-19 {
            k0 += t * (psi - l);
            // term of (x/2) sum y^k/(k!(k+1)!) (ln(x/2) - (psi(k+1)+psi(k+2))/2)
            k1s += t / (k + 1.0) * (l - psi - 0.5 / (k + 1.0));
            k += 1.0;
            psi += 1.0 / k;
            t *= y / (k * k);
        }
        let ex = x.exp();
        return (ex * k0, ex * (1.0 / x + 0.5 * x * k1s));
    }
    let tab = TAB.get_or_init(|| {
        [0.0, 1.0].map(|nu| {
            Cheb::fit(-1.0, 1.0, 28, |t| {
                // t = 4/x - 1, x in [2, inf)
                let x = 4.0 / (t + 1.0);
                x.sqrt() * bessel_k_scaled_integral(nu, x)
            })
        })
    });
    let t = 4.0 / x - 1.0;
    let r = 1.0 / x.sqrt();
    (r * tab[0].eval(t), r * tab[1].eval(t))
}

/// Digamma for `x > 0`: recurrence up, then the asymptotic series.
pub fn digamma(mut x: f64) -> f64 {
    assert!(x > 0.0, "digamma: x = {x}");
    let mut s = 0.0;
    while x < 12.0 {
        s -= 1.0 / x;
        x += 1.0;
    }
    let y = 1.0 / (x * x);
    s + x.ln() - 0.5 / x
        - y * (1.0 / 12.0
            - y * (1.0 / 120.0
                - y * (1.0 / 252.0 - y * (1.0 / 240.0 - y * (1.0 / 132.0 - y * 691.0 / 32760.0)))))
}

/// `ln Gamma(x)` for `x > 0`: recurrence up, then Stirling.
pub fn ln_gamma(mut x: f64) -> f64 {
    assert!(x > 0.0, "ln_gamma: x = {x}");
    let mut p = 1.0;
    while x < 12.0 {
        p *= x;
        x += 1.0;
    }
    let y = 1.0 / (x * x);
    let corr = (1.0 / 12.0
        - y * (1.0 / 360.0 - y * (1.0 / 1260.0 - y * (1.0 / 1680.0 - y * (1.0 / 1188.0 - y * 691.0 / 360360.0)))))
        / x;
    (x - 0.5) * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI).ln() + corr - p.ln()
}

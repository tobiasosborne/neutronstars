//! Gauss-Legendre and Gauss-Lobatto-Legendre rules and the element basis.
use std::sync::OnceLock;

/// Legendre P_n(x) and P_n'(x) by recurrence.
fn legendre(n: usize, x: f64) -> (f64, f64) {
    let (mut p0, mut p1) = (1.0, x);
    if n == 0 {
        return (1.0, 0.0);
    }
    for k in 2..=n {
        let k = k as f64;
        let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
        p0 = p1;
        p1 = p2;
    }
    let n = n as f64;
    let dp = if (1.0 - x * x).abs() < 1e-300 {
        x.signum().powi(n as i32 + 1) * n * (n + 1.0) / 2.0
    } else {
        n * (p0 - x * p1) / (1.0 - x * x)
    };
    (p1, dp)
}

/// n-point Gauss-Legendre rule on [a, b]: (nodes ascending, weights).
pub fn gauss_legendre(n: usize, a: f64, b: f64) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 1, "gauss_legendre: n = {n}");
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = -(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..100 {
            let (p, dp) = legendre(n, z);
            let dz = p / dp;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        let (_, dp) = legendre(n, z);
        x[i] = 0.5 * (a + b) + 0.5 * (b - a) * z;
        w[i] = (b - a) / ((1.0 - z * z) * dp * dp);
    }
    (x, w)
}

/// Element order of the depth discretisation and nodes per element.
pub const P: usize = 4;
pub const NP: usize = P + 1;

/// Gauss-Lobatto-Legendre basis of order `P` on [-1, 1].
pub struct Basis {
    pub x: [f64; NP],
    pub w: [f64; NP],
    /// d[q][i] = dphi_i/dxi at node q
    pub d: [[f64; NP]; NP],
    bary: [f64; NP],
}

impl Basis {
    pub fn get() -> &'static Basis {
        static B: OnceLock<Basis> = OnceLock::new();
        B.get_or_init(Basis::new)
    }
    fn new() -> Basis {
        let mut x = [0.0; NP];
        let mut w = [0.0; NP];
        let n = P as f64;
        for i in 0..NP {
            let mut z = -(std::f64::consts::PI * i as f64 / n).cos();
            if i > 0 && i < P {
                for _ in 0..100 {
                    // root of P_n'(z): Newton with P'' from the Legendre equation
                    let (p, dp) = legendre(P, z);
                    let d2 = (2.0 * z * dp - n * (n + 1.0) * p) / (1.0 - z * z);
                    let dz = dp / d2;
                    z -= dz;
                    if dz.abs() < 1e-16 {
                        break;
                    }
                }
            }
            x[i] = z;
            let (p, _) = legendre(P, z);
            w[i] = 2.0 / (n * (n + 1.0) * p * p);
        }
        let mut bary = [1.0; NP];
        for i in 0..NP {
            for j in 0..NP {
                if i != j {
                    bary[i] /= x[i] - x[j];
                }
            }
        }
        let mut d = [[0.0; NP]; NP];
        for q in 0..NP {
            let mut s = 0.0;
            for i in 0..NP {
                if i != q {
                    d[q][i] = bary[i] / bary[q] / (x[q] - x[i]);
                    s += d[q][i];
                }
            }
            d[q][q] = -s;
        }
        Basis { x, w, d, bary }
    }
    /// Values phi_i(xi).
    pub fn eval(&self, xi: f64) -> [f64; NP] {
        let mut v = [0.0; NP];
        for i in 0..NP {
            if (xi - self.x[i]).abs() < 1e-15 {
                v[i] = 1.0;
                return v;
            }
        }
        let l: f64 = self.x.iter().map(|&a| xi - a).product();
        for i in 0..NP {
            v[i] = l * self.bary[i] / (xi - self.x[i]);
        }
        v
    }
    /// Derivatives phi_i'(xi): the derivative is a degree P-1 polynomial, interpolated from the nodes.
    pub fn deriv(&self, xi: f64) -> [f64; NP] {
        let v = self.eval(xi);
        let mut r = [0.0; NP];
        for i in 0..NP {
            for q in 0..NP {
                r[i] += v[q] * self.d[q][i];
            }
        }
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gauss_rule_is_exact_to_degree_2n_minus_1() {
        for n in 1..=24 {
            let (x, w) = gauss_legendre(n, 0.0, 1.0);
            for k in 0..2 * n {
                let s: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(k as i32)).sum();
                let e = 1.0 / (k as f64 + 1.0);
                assert!((s - e).abs() < 4e-15, "n={n} k={k} got {s} want {e}");
            }
        }
    }
    #[test]
    fn lobatto_basis_integrates_and_differentiates_polynomials() {
        let b = Basis::get();
        assert!((b.x[1] + (3.0f64 / 7.0).sqrt()).abs() < 1e-15, "{:?}", b.x);
        for k in 0..2 * P {
            let s: f64 = (0..NP).map(|i| b.w[i] * b.x[i].powi(k as i32)).sum();
            let e = if k % 2 == 0 { 2.0 / (k as f64 + 1.0) } else { 0.0 };
            assert!((s - e).abs() < 1e-14, "k={k} {s} {e}");
        }
        let f = |x: f64| 1.0 + x - 2.0 * x.powi(3) + 0.5 * x.powi(4);
        let df = |x: f64| 1.0 - 6.0 * x * x + 2.0 * x.powi(3);
        for xi in [-0.93, -0.2, 0.0, 0.31, 0.77] {
            let (v, d) = (b.eval(xi), b.deriv(xi));
            let s: f64 = (0..NP).map(|i| v[i] * f(b.x[i])).sum();
            let t: f64 = (0..NP).map(|i| d[i] * f(b.x[i])).sum();
            assert!((s - f(xi)).abs() < 1e-14 && (t - df(xi)).abs() < 1e-13, "{xi} {s} {t}");
        }
    }
}

//! Zero-field free-free Gaunt factor of hydrogen, exact and thermally averaged.
//!
//! Truth: `opacity.gaunt-exact`, `opacity.gaunt-thermal-average`,
//! `opacity.gaunt-ode` (derived here).
//!
//! The Sommerfeld-Biedenharn closed form (van Hoof 2014, their Eq. for
//! `g_ff`) needs up to 2^13-bit arithmetic when summed as a hypergeometric
//! series. We use an equivalent real two-point problem instead. With
//! `eta_i > eta_f > 0` (absorption) and `L* = ln[(eta_i+eta_f)/(eta_i-eta_f)]`,
//!
//! ```text
//! W'' = [2 eta_i eta_f coth L - eta_i^2 - eta_f^2] W,  W(0) = 0, W'(0) = 1
//! g_ff = (sqrt3/pi) * 2 pi eta_i/(1-e^{-2 pi eta_i}) * 2 pi eta_f/(e^{2 pi eta_f}-1)
//!        * W(L*) W'(L*)
//! ```
//!
//! `(1-e^{2L}) 2F1(1-i eta_f, 1-i eta_i; 2; 1-e^{2L}) = -2 e^{i(eta_i+eta_f)L} W(L)`
//! turns the hypergeometric equation into this one. `L*` is exactly the
//! turning point, so the whole interval is classically forbidden, `W` is
//! positive, convex and growing, and forward integration loses no digits:
//! 53 bits are enough on the whole plane.

use crate::special::{bessel_k01_scaled, gauss_legendre};
use std::f64::consts::PI;
use std::sync::OnceLock;

const SQRT3: f64 = 1.732_050_807_568_877_2;
/// Taylor order of one step.
const ORDER: usize = 24;

/// Exact non-relativistic free-free Gaunt factor for absorption of a photon
/// `w = h nu / (Z^2 Ry)` by an electron of energy `eps_i = E_i / (Z^2 Ry)`.
pub fn gaunt_ff(eps_i: f64, w: f64) -> f64 {
    assert!(
        eps_i > 0.0 && w > 0.0 && eps_i.is_finite() && w.is_finite(),
        "gaunt_ff: need eps_i > 0 and w > 0, got {eps_i}, {w}"
    );
    let ei = 1.0 / eps_i.sqrt();
    let ef = 1.0 / (eps_i + w).sqrt();
    // (k_f - k_i) = w / (k_f + k_i), free of cancellation for soft photons.
    let (ki, kf) = (eps_i.sqrt(), (eps_i + w).sqrt());
    let dk = w / (kf + ki);
    let lstar = (2.0 * ki / dk).ln_1p(); // ln((kf+ki)/(kf-ki))
    let p = 2.0 * ei * ef;
    let d2 = (dk / (ki * kf)).powi(2); // (eta_i - eta_f)^2
    // Q = p (coth L - 1) - d2 = 2p/(e^{2L}-1) - d2
    let (lnw, r) = forbidden_growth(p, d2, lstar);
    // Prefactors: 2 pi eta/(1-e^{-2 pi eta}) and 2 pi eta/(e^{2 pi eta}-1).
    let a = 2.0 * PI * ei / -(-2.0 * PI * ei).exp_m1();
    let lnb = (2.0 * PI * ef).ln() - 2.0 * PI * ef - (-(-2.0 * PI * ef).exp()).ln_1p();
    let g = SQRT3 / PI * a * (lnb + 2.0 * lnw).exp() * r;
    assert!(g.is_finite() && g > 0.0, "gaunt_ff({eps_i}, {w}) = {g}");
    g
}

/// Integrate `W'' = [2p/(e^{2L}-1) - d2] W` from 0 to `lstar`.
/// Returns `(ln W, W'/W)` at the end point.
fn forbidden_growth(p: f64, d2: f64, lstar: f64) -> (f64, f64) {
    // Start: Frobenius series W = sum a_k L^{k+1}, a_0 = 1, with
    // 2p/(e^{2L}-1) = p (1/L - 1 + L/3 - L^3/45 + 2 L^5/945 - ...).
    const COTH: [f64; 8] = [
        1.0,
        1.0 / 3.0,
        -1.0 / 45.0,
        2.0 / 945.0,
        -1.0 / 4725.0,
        2.0 / 93555.0,
        -1382.0 / 638_512_875.0,
        4.0 / 18_243_225.0,
    ]; // coefficients of L^{-1}, L, L^3, ...
    let scale = p.max(d2.sqrt()).max(1.0);
    let l0 = (0.25 / scale).min(0.1).min(lstar);
    // All series are kept in units of the step, a_k -> a_k l0^k, so nothing overflows.
    let mut a = [0.0f64; 40];
    a[0] = 1.0;
    let pl = p * l0;
    for k in 1..40 {
        // (k+1) k a_k = [Q W] coefficient of L^{k-1}
        let mut s = pl * COTH[0] * a[k - 1];
        if k >= 2 {
            s -= (p + d2) * l0 * l0 * a[k - 2];
        }
        let mut lp = pl;
        for (j, &c) in COTH.iter().enumerate().skip(1) {
            lp *= l0 * l0; // L^{2j-1} feeds a[k-1-2j]
            if k > 2 * j {
                s += lp * c * a[k - 1 - 2 * j];
            }
        }
        a[k] = s / ((k + 1) as f64 * k as f64);
    }
    let w: f64 = a.iter().rev().sum::<f64>() * l0;
    let dw: f64 = a.iter().enumerate().rev().map(|(k, a)| (k + 1) as f64 * a).sum();
    let mut lnw = w.ln();
    let mut r = dw / w;
    let mut l = l0;
    // Many e-folds ahead: the slope r = W'/W is smooth even though W is not,
    // so a stiffly stable collocation of r' = Q - r^2 replaces Taylor steps.
    if p > 60.0 {
        return riccati(p, d2, l, lstar, lnw, r);
    }
    // Taylor steps. q(L) = 2p/(e^{2L}-1) =: p v, v' = -2 v - v^2.
    while l < lstar {
        let v = 2.0 / (2.0 * l).exp_m1();
        let q = (p * v - d2).abs();
        let mut h = (0.3 * l).min(0.5).min(1.0 / (q.sqrt() + r.abs()).max(1.0));
        if l + h > lstar || lstar - l - h < 0.05 * h {
            h = lstar - l;
        }
        // vc[k] = v_k h^{k+1}, wc[k] = w_k h^k.
        let mut vc = [0.0; ORDER];
        let mut wc = [0.0; ORDER + 2];
        vc[0] = v * h;
        for k in 0..ORDER - 1 {
            let mut s = 2.0 * h * vc[k];
            for i in 0..=k {
                s += vc[i] * vc[k - i];
            }
            vc[k + 1] = -s / (k + 1) as f64;
        }
        wc[0] = 1.0;
        wc[1] = r * h;
        for k in 0..ORDER {
            let mut s = -d2 * h * h * wc[k];
            for i in 0..=k {
                s += p * h * vc[i] * wc[k - i];
            }
            wc[k + 2] = s / ((k + 2) * (k + 1)) as f64;
        }
        let w: f64 = wc.iter().rev().sum();
        let dw: f64 = wc.iter().enumerate().rev().map(|(k, c)| k as f64 * c).sum();
        lnw += w.ln();
        r = dw / (w * h);
        l = if h == lstar - l { lstar } else { l + h };
    }
    (lnw, r)
}

/// Gauss-Legendre collocation (12 stages) for `r' = Q - r^2`, `(ln W)' = r`.
/// The total exponent is about `pi eta_f`, so the result carries a relative
/// rounding error of about `1e-15 eta_f`.
fn riccati(p: f64, d2: f64, mut l: f64, lstar: f64, mut lnw: f64, mut r: f64) -> (f64, f64) {
    const N: usize = 12;
    type Tableau = ([f64; N], [f64; N], [[f64; N]; N]);
    static TAB: OnceLock<Tableau> = OnceLock::new();
    let (c, b, a) = TAB.get_or_init(|| {
        let (x, w) = gauss_legendre(N);
        let mut c = [0.0; N];
        let mut b = [0.0; N];
        let mut a = [[0.0; N]; N];
        for i in 0..N {
            c[i] = 0.5 * (1.0 + x[i]);
            b[i] = 0.5 * w[i];
        }
        // a_ij = int_0^{c_i} l_j, exact with the same N-point rule.
        for i in 0..N {
            for j in 0..N {
                a[i][j] = (0..N)
                    .map(|m| {
                        let t = c[i] * c[m];
                        let lj: f64 = (0..N).filter(|&k| k != j).map(|k| (t - c[k]) / (c[j] - c[k])).product();
                        c[i] * b[m] * lj
                    })
                    .sum();
            }
        }
        (c, b, a)
    });
    let q = |l: f64| 2.0 * p / (2.0 * l).exp_m1() - d2;
    while l < lstar {
        let mut h = (0.4 * l).min(0.4 * (lstar - l) + 0.7 / r);
        if l + h > lstar || lstar - l - h < 0.05 * h {
            h = lstar - l;
        }
        let qn: [f64; N] = std::array::from_fn(|i| q(l + c[i] * h));
        let mut y: [f64; N] = std::array::from_fn(|i| if qn[i] > r * r * 0.05 { qn[i].sqrt() } else { r });
        let mut done = false;
        for _ in 0..60 {
            // Newton on y_i = r + h sum_j a_ij (q_j - y_j^2).
            let mut m = [[0.0; N + 1]; N];
            for i in 0..N {
                let mut res = r - y[i];
                for j in 0..N {
                    res += h * a[i][j] * (qn[j] - y[j] * y[j]);
                    m[i][j] = 2.0 * h * a[i][j] * y[j] + if i == j { 1.0 } else { 0.0 };
                }
                m[i][N] = res;
            }
            solve_in_place(&mut m);
            let mut big = 0.0f64;
            for i in 0..N {
                y[i] += m[i][N];
                big = big.max((m[i][N] / y[i]).abs());
            }
            if big < 1e-13 {
                done = true;
                break;
            }
        }
        assert!(done, "riccati: Newton failed at L = {l}, p = {p}, d2 = {d2}");
        let mut dr = 0.0;
        for j in 0..N {
            dr += h * b[j] * (qn[j] - y[j] * y[j]);
            lnw += h * b[j] * y[j];
        }
        r += dr;
        l = if h == lstar - l { lstar } else { l + h };
    }
    (lnw, r)
}

/// Gaussian elimination with partial pivoting on an augmented matrix.
fn solve_in_place<const N: usize, const M: usize>(m: &mut [[f64; M]; N]) {
    for k in 0..N {
        let piv = (k..N).max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs())).unwrap();
        m.swap(k, piv);
        let row = m[k];
        for i in 0..N {
            if i != k {
                let f = m[i][k] / row[k];
                for j in k..M {
                    m[i][j] -= f * row[j];
                }
            }
        }
    }
    for (k, row) in m.iter_mut().enumerate() {
        row[M - 1] /= row[k];
    }
}

/// Thermally averaged Gaunt factor `gbar(u, gamma^2)`, `u = h nu / kT`,
/// `gamma^2 = Z^2 Ry / kT`: `int_0^inf e^{-t} g_ff(t/gamma^2, u/gamma^2) dt`.
pub fn gaunt_thermal(u: f64, gamma2: f64) -> f64 {
    assert!(u > 0.0 && gamma2 > 0.0, "gaunt_thermal: u = {u}, gamma2 = {gamma2}");
    // t = exp(x - e^{-x}): t e^{-t} falls below 1e-15 at both ends of the range.
    let f = |x: f64| -> f64 {
        let em = (-x).exp();
        let t = (x - em).exp();
        (-t).exp() * t * (1.0 + em) * gaunt_ff(t / gamma2, u / gamma2)
    };
    trapezoid_line(f, -3.4, 3.75, 1e-10)
}

/// Trapezoidal rule on `[a, b]` for an integrand negligible at both ends,
/// halving the step until two successive values agree to `tol`.
pub fn trapezoid_line(f: impl Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    let mut n = 20usize;
    let mut h = (b - a) / n as f64;
    let mut s: f64 = (0..=n).map(|k| f(a + k as f64 * h)).sum();
    let mut prev = s * h;
    for _ in 0..9 {
        s += (0..n).map(|k| f(a + (k as f64 + 0.5) * h)).sum::<f64>();
        n *= 2;
        h *= 0.5;
        let cur = s * h;
        // Exponential convergence: the last difference bounds the error well.
        if (cur - prev).abs() <= tol.sqrt() * 1e-2 * cur.abs() {
            return cur;
        }
        prev = cur;
    }
    panic!("trapezoid_line: no convergence on [{a}, {b}], last value {prev}");
}

/// Thermal Born limit `(sqrt3/pi) e^{u/2} K_0(u/2)` (`opacity.coulomb-log-classical`).
pub fn gaunt_thermal_born(u: f64) -> f64 {
    SQRT3 / PI * bessel_k01_scaled(0.5 * u).0
}

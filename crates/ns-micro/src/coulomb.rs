//! Coulomb free energy of the free electrons and protons.
//!
//! Truth: `eos.coulomb-linear-response`, `eos.hnc-functional`.
//!
//! Electrons respond linearly to the protons with the exact static polarisation of
//! a Maxwell gas (the same with and without a quantising field, as long as
//! `q a_m << 1`). Protons interact through the screened potential `4 pi/(q^2 eps)`
//! and electrons through `4 pi F(q)/q^2`, `F` their quantum form factor; both are
//! solved in the hypernetted-chain approximation. For weak coupling the sum is the
//! Debye-Hueckel free energy of the two-component plasma.
//!
//! Atomic units; free energies per particle and `kT`.

use crate::atoms::par;
use crate::linalg::{C64, c64};
use crate::special::{Cheb, gauss_legendre};
use std::f64::consts::PI;
use std::sync::OnceLock;

/// In-place radix-2 transform with kernel `e^{-2 pi i jk/n}`; `tw[k] = e^{-2 pi i k/n}`.
fn fft(x: &mut [C64], tw: &[C64]) {
    let n = x.len();
    assert!(n.is_power_of_two() && tw.len() == n / 2, "fft: length {n}, twiddles {}", tw.len());
    let bits = n.trailing_zeros();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if j > i {
            x.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let step = n / len;
        for c in x.chunks_exact_mut(len) {
            let (a, b) = c.split_at_mut(len / 2);
            for ((a, b), w) in a.iter_mut().zip(b).zip(tw.iter().step_by(step)) {
                let t = *b * *w;
                *b = *a - t;
                *a += t;
            }
        }
        len *= 2;
    }
}
/// `sum_{j=1}^{n-1} f_j sin(pi j k/n)` for `k = 1 .. n-1`; `f` holds `f_1 ..`.
fn dst(f: &[f64], tw: &[C64]) -> Vec<f64> {
    let n = f.len() + 1;
    let mut x = vec![C64::default(); 2 * n];
    for (j, v) in f.iter().enumerate() {
        x[j + 1] = c64(*v, 0.0);
        x[2 * n - 1 - j] = c64(-v, 0.0);
    }
    fft(&mut x, tw);
    (1..n).map(|k| -0.5 * x[k].im).collect()
}

/// Radial grid `r_i = i dr`, `q_j = j pi/(n dr)` and three-dimensional transforms.
struct Radial {
    dr: f64,
    dq: f64,
    r: Vec<f64>,
    q: Vec<f64>,
    tw: Vec<C64>,
}
impl Radial {
    fn new(n: usize, dr: f64) -> Radial {
        let dq = PI / (n as f64 * dr);
        Radial { dr, dq, r: (1..n).map(|i| i as f64 * dr).collect(), q: (1..n).map(|i| i as f64 * dq).collect(), tw: (0..n).map(|k| C64::expi(-PI * k as f64 / n as f64)).collect() }
    }
    fn to_q(&self, f: &[f64]) -> Vec<f64> {
        let g: Vec<f64> = f.iter().zip(&self.r).map(|(f, r)| f * r).collect();
        dst(&g, &self.tw).iter().zip(&self.q).map(|(s, q)| 4.0 * PI * self.dr * s / q).collect()
    }
    fn to_r(&self, f: &[f64]) -> Vec<f64> {
        let g: Vec<f64> = f.iter().zip(&self.q).map(|(f, q)| f * q).collect();
        dst(&g, &self.tw).iter().zip(&self.r).map(|(s, r)| self.dq * s / (2.0 * PI * PI * r)).collect()
    }
}

fn erfc(x: f64) -> f64 {
    if x < 0.0 { 2.0 - erfc(-x) } else { (-x * x).exp() * erfcx(x) }
}
/// `e^{x^2} erfc(x)` by its Laplace integral, `x >= 0`.
fn erfcx(x: f64) -> f64 {
    // 2/sqrt(pi) Int_0^oo e^{-t^2 - 2 x t} dt, trapezoid after t = exp(u - e^{-u})
    let h = 0.0625;
    let mut s = 0.0;
    for i in -64..=64 {
        let u = i as f64 * h;
        let em = (-u).exp();
        let t = (u - em).exp();
        s += (-t * t - 2.0 * x * t).exp() * t * (1.0 + em);
    }
    2.0 / PI.sqrt() * s * h
}

/// `Int_0^1 e^{-4 y^2 t (1-t)} dt = D(y)/y`: static form factor of a Maxwell gas.
fn form(y: f64) -> f64 {
    if y > 30.0 {
        let z = 1.0 / (2.0 * y * y);
        return z * (1.0 + z * (1.0 + 3.0 * z * (1.0 + 5.0 * z)));
    }
    // Symmetric halves; the integrand lives within 1/y^2 of the ends.
    let (x, w) = gl32();
    let cut = (40.0 / (4.0 * y * y)).min(0.5);
    let mut s = 0.0;
    for (x, w) in x.iter().zip(w) {
        let t = 0.5 * cut * (1.0 + x);
        s += w * cut * (-4.0 * y * y * t * (1.0 - t)).exp();
    }
    s
}
fn gl32() -> &'static (Vec<f64>, Vec<f64>) {
    static G: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    G.get_or_init(|| gauss_legendre(32))
}

/// Pair potential divided by kT: total in r space and the long-range part in both.
struct Pot {
    v: Vec<f64>,
    long_r: Vec<f64>,
    long_q: Vec<f64>,
}
/// Result of one hypernetted-chain solution.
#[derive(Clone, Debug)]
pub struct Hnc {
    /// Excess free energy per particle, kT, in a uniform neutralising background.
    pub f: f64,
    /// Potential energy per particle, `(n/2) Int h beta v`.
    pub u: f64,
    /// Compressibility relation `1 - n c(0)`.
    pub chi_inv: f64,
    pub residual: f64,
}

fn hnc(g: &Radial, p: &Pot, n: f64) -> Hnc {
    // Switch the interaction on in steps when it is strong well inside the mean spacing.
    let a = (3.0 / (4.0 * PI * n)).cbrt();
    let coupling = p.v[((0.3 * a / g.dr) as usize).min(g.r.len() - 1)];
    let steps: &[f64] = if coupling > 2.0 { &[0.05, 0.15, 0.35, 0.65, 1.0] } else { &[1.0] };
    let mut gam = vec![0.0; g.r.len()];
    for (i, l) in steps.iter().enumerate() {
        let mul = |v: &[f64]| v.iter().map(|x| x * l).collect::<Vec<_>>();
        let q = Pot { v: mul(&p.v), long_r: mul(&p.long_r), long_q: mul(&p.long_q) };
        let (h, g) = hnc_from(g, &q, n, gam);
        if i + 1 == steps.len() {
            return h;
        }
        // The next start has the short-range part of the stronger potential.
        gam = g.iter().map(|x| x * steps[i + 1] / l).collect();
    }
    unreachable!()
}
fn hnc_from(g: &Radial, p: &Pot, n: f64, mut gam: Vec<f64>) -> (Hnc, Vec<f64>) {
    let m = g.r.len();
    let short: Vec<f64> = p.v.iter().zip(&p.long_r).map(|(a, b)| a - b).collect();
    let (mut hq, mut cq) = (vec![0.0; m], vec![0.0; m]);
    let mut res = f64::INFINITY;
    let mut c = vec![0.0; m];
    // Anderson mixing over the last few iterates (inputs and residuals).
    let mut past: Vec<(Vec<f64>, Vec<f64>)> = vec![];
    let mut good = vec![0.0; m];
    // Plain damped iteration until this step.
    let mut calm = 0;
    for it in 0..4000 {
        for i in 0..m {
            c[i] = (gam[i] - short[i]).exp() - 1.0 - gam[i];
        }
        let cs = g.to_q(&c);
        for j in 0..m {
            cq[j] = cs[j] - p.long_q[j];
            hq[j] = cq[j] / (1.0 - n * cq[j]);
        }
        // The mixing overshot into a state with a negative structure factor: step back.
        if cq.iter().any(|c| n * c >= 1.0) {
            past.clear();
            gam.iter_mut().zip(&good).for_each(|(x, g)| *x = g + 0.4 * (*x - g));
            calm = it + 12;
            continue;
        }
        good.copy_from_slice(&gam);
        let gq: Vec<f64> = (0..m).map(|j| hq[j] - cs[j]).collect();
        let new = g.to_r(&gq);
        let f: Vec<f64> = new.iter().zip(&gam).map(|(a, b)| a - b).collect();
        let r = f.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if r > 4.0 * res || r > 0.3 || it < calm {
            past.clear();
        }
        res = r;
        if res < 1e-11 {
            break;
        }
        // Minimise |f - sum t_k (f - f_k)|^2 by elimination on the normal equations.
        let k = past.len();
        let df: Vec<Vec<f64>> = past.iter().map(|(_, g)| f.iter().zip(g).map(|(a, b)| a - b).collect()).collect();
        let inner = |a: &[f64], b: &[f64]| a.iter().zip(b).zip(&g.r).map(|((x, y), r)| x * y * r * r).sum::<f64>();
        let mut mat = vec![vec![0.0; k + 1]; k];
        for i in 0..k {
            for j in 0..k {
                mat[i][j] = inner(&df[i], &df[j]) * if i == j { 1.0 + 1e-10 } else { 1.0 };
            }
            mat[i][k] = inner(&df[i], &f);
        }
        for i in 0..k {
            for j in i + 1..k {
                let q = mat[j][i] / mat[i][i];
                for l in i..=k {
                    mat[j][l] -= q * mat[i][l];
                }
            }
        }
        let mut t = vec![0.0; k];
        for i in (0..k).rev() {
            t[i] = (mat[i][k] - (i + 1..k).map(|j| mat[i][j] * t[j]).sum::<f64>()) / mat[i][i];
        }
        let mix = if r > 0.3 || it < calm { 0.15 } else { 0.5 };
        let next: Vec<f64> = (0..m)
            .map(|i| {
                let mut x = gam[i] + mix * f[i];
                for l in 0..k {
                    x -= t[l] * (gam[i] - past[l].0[i] + mix * df[l][i]);
                }
                x
            })
            .collect();
        past.push((std::mem::replace(&mut gam, next), f));
        if past.len() > 6 {
            past.remove(0);
        }
    }
    assert!(res < 1e-8, "hnc: residual {res:.1e} at n = {n}");
    let (mut a, mut u) = (0.0, 0.0);
    for (name, v) in [("potential", &p.v), ("long r", &p.long_r), ("long q", &p.long_q), ("gamma", &gam), ("h", &hq)] {
        assert!(v.iter().all(|x| x.is_finite()), "hnc: {name} not finite at index {:?} of {m}, n = {n}", v.iter().position(|x| !x.is_finite()));
    }
    for i in 0..m {
        let lg = gam[i] - short[i];
        let gr = lg.exp();
        let h = gr - 1.0;
        let w = 4.0 * PI * g.r[i] * g.r[i] * g.dr;
        a += w * (gr * lg - h);
        u += w * h * p.v[i];
    }
    let low = hq.iter().map(|h| 1.0 + n * h).fold(f64::INFINITY, f64::min);
    assert!(low > 0.0, "hnc: structure factor falls to {low:.2e} at q = {:.3}, n = {n}, a = {a}, u = {u}", g.q[hq.iter().position(|h| 1.0 + n * h == low).unwrap()]);
    let mut ring = 0.0;
    for j in 0..m {
        let x = n * hq[j];
        ring += g.q[j] * g.q[j] * g.dq / (2.0 * PI * PI) * (x.ln_1p() - x + 0.5 * x * x);
    }
    let u = 0.5 * n * u;
    (Hnc { f: 0.5 * n * a + u - 0.5 * ring / n, u, chi_inv: 1.0 - n * cq[0], residual: res }, gam)
}

/// Grid that resolves the Landau length, the spacing and the screening length.
fn grid(n: f64, beta: f64, kappa: f64) -> Radial {
    let a = (3.0 / (4.0 * PI * n)).cbrt();
    let dr = 0.03 * a.min(beta.max(0.5 * a));
    let r_max = (14.0 * a).max(16.0 / kappa.max(1e-300));
    let m = ((r_max / dr) as usize).next_power_of_two().clamp(1024, 32768);
    Radial::new(m, r_max / m as f64)
}
/// `Int_0^1 dc f(c)` with the electron form factor's direction cosine.
fn angular(f: impl Fn(f64) -> f64) -> f64 {
    static G: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    let (x, w) = G.get_or_init(|| gauss_legendre(16));
    x.iter().zip(w).map(|(x, w)| 0.5 * w * f(0.5 * (1.0 + x))).sum()
}
/// Long-range Yukawa part, smeared with a Gaussian of width `1/alpha`.
fn long(g: &Radial, beta: f64, k: f64, alpha: f64) -> (Vec<f64>, Vec<f64>) {
    let q = g.q.iter().map(|q| 4.0 * PI * beta / (q * q + k * k) * (-(q * q + k * k) / (4.0 * alpha * alpha)).exp()).collect();
    let s = k / (2.0 * alpha);
    let r = g
        .r
        .iter()
        .map(|&r| {
            let x = s + alpha * r;
            let up = (k * r - x * x).exp() * erfcx(x);
            0.5 * beta / r * ((-k * r).exp() * erfc(s - alpha * r) - up)
        })
        .collect();
    (r, q)
}

/// Classical one-component plasma at coupling `gamma_i` (test entry point).
pub fn ocp(coupling: f64) -> Hnc {
    let n = 3.0 / (4.0 * PI);
    let g = grid(n, coupling, (3.0 * coupling).sqrt());
    let (long_r, long_q) = long(&g, coupling, 0.0, 1.1);
    hnc(&g, &Pot { v: g.r.iter().map(|r| coupling / r).collect(), long_r, long_q }, n)
}

/// The three parts of the excess free energy per electron-proton pair, in kT.
#[derive(Clone, Copy, Debug)]
pub struct Parts {
    /// Electron gas: static part in HNC, and the dynamic ring sum.
    pub ee: f64,
    pub ee_dyn: f64,
    /// Protons with their screened interaction.
    pub pp: f64,
    /// Energy of the electron cloud around each proton.
    pub cloud: f64,
}
impl Parts {
    pub fn sum(&self) -> f64 {
        self.ee + self.ee_dyn + self.pp + self.cloud
    }
}

/// Excess free energy at pair density `n` (a0^-3) and `kt` (Hartree).
/// Below [`G_RING`] the ring sums alone, which hypernetted chains approach there.
pub fn excess_exact(n: f64, kt: f64) -> Parts {
    let beta = 1.0 / kt;
    let k2 = 4.0 * PI * n * beta;
    let ke = k2.sqrt();
    let y = |q: f64| q / (8.0 * kt).sqrt();
    let (cloud, ee_dyn, ee_ring, pp_ring) = rings(n, kt);
    if coupling(n, kt) < G_RING {
        return Parts { ee: ee_ring, ee_dyn, pp: pp_ring, cloud };
    }
    let g = grid(n, beta, ke);
    let alpha = 1.1 * (4.0 * PI * n / 3.0).cbrt();
    // Electrons: classical particles with the potential whose ring sum is the exact static one.
    let (long_r, long_q) = long(&g, beta, 0.0, alpha);
    let rest: Vec<f64> = g.q.iter().zip(&long_q).map(|(&q, l)| 4.0 * PI * beta / (q * q) * angular(|c| form(y(q) * c)) - l).collect();
    let v = g.to_r(&rest).iter().zip(&long_r).map(|(a, b)| a + b).collect();
    let ee = hnc(&g, &Pot { v, long_r, long_q }, n).f;
    // Protons: Yukawa plus the quantum softening of the electron cloud.
    let (long_r, long_q) = long(&g, beta, ke, alpha);
    let soft: Vec<f64> = g
        .q
        .iter()
        .map(|&q| angular(|c| { let f = form(y(q) * c); 4.0 * PI * beta * k2 * (1.0 - f) / ((q * q + k2 * f) * (q * q + k2)) }))
        .collect();
    let v = g.to_r(&soft).iter().zip(&g.r).map(|(s, r)| s + beta * (-ke * r).exp() / r).collect();
    let pp = hnc(&g, &Pot { v, long_r, long_q }, n).f;
    Parts { ee, ee_dyn, pp, cloud }
}
/// `e^2/(a kT)` with the mean spacing `a` of one species.
pub fn coupling(n: f64, kt: f64) -> f64 {
    (4.0 * PI * n / 3.0).cbrt() / kt
}
/// Quadratures over the static and dynamic electron response: the energy of the
/// cloud around a proton, `(1/2) Int (4 pi beta/q^2)(1/eps - 1)`, the electron ring
/// sum over nonzero and zero Matsubara frequencies, and the proton ring sum.
fn rings(n: f64, kt: f64) -> (f64, f64, f64, f64) {
    let beta = 1.0 / kt;
    let k2 = 4.0 * PI * n * beta;
    let ke = k2.sqrt();
    let y = |q: f64| q / (8.0 * kt).sqrt();
    let mut o = [0.0; 4];
    let (gx, gw) = gl32();
    let (q0, q1) = (1e-4 * ke, 60.0 * (8.0 * kt).sqrt().max(ke));
    let panels = 14;
    let dl = (q1 / q0).ln() / panels as f64;
    let ring = |v: f64| v.ln_1p() - v;
    for p in 0..panels {
        for (x, w) in gx.iter().zip(gw) {
            let q = q0 * ((p as f64 + 0.5 * (1.0 + x)) * dl).exp();
            let m = 0.5 * w * dl * q * q * q / (2.0 * PI * PI);
            o[0] -= 0.5 * m * 4.0 * PI * beta / (q * q) * angular(|c| { let f = k2 * form(y(q) * c); f / (q * q + f) });
            // Pi_l/(beta n) = Int_0^1 cos(2 pi l t) e^{-q_z^2 t (1-t)/(2 kT)} dt
            o[1] += 0.5 * m / n * angular(|c| {
                let a = (q * c).powi(2) * 0.5 * beta;
                (1..=12).map(|l| 2.0 * ring(k2 / (q * q) * matsubara(a, l))).sum()
            });
            o[2] += 0.5 * m / n * angular(|c| ring(k2 / (q * q) * form(y(q) * c)));
            o[3] += 0.5 * m / n * angular(|c| ring(k2 / (q * q + k2 * form(y(q) * c))));
        }
    }
    // Missing interval [0, q0] of the cloud: integrand -> const.
    o[0] -= 0.5 * q0 * 4.0 * PI * beta / (2.0 * PI * PI);
    (o[0], o[1], o[2], o[3])
}
/// `Int_0^1 cos(2 pi l t) e^{-a t (1-t)} dt`.
fn matsubara(a: f64, l: usize) -> f64 {
    let (x, w) = gl32();
    // Two half intervals are equal by symmetry; resolve both the cosine and the ends.
    let parts = 1 + l / 4;
    let cut = if a > 80.0 { 40.0 / a } else { 0.5 };
    let mut s = 0.0;
    for p in 0..parts {
        for (x, w) in x.iter().zip(w) {
            let t = cut * (p as f64 + 0.5 * (1.0 + x)) / parts as f64;
            s += w * cut / parts as f64 * (2.0 * PI * l as f64 * t).cos() * (-a * t * (1.0 - t)).exp();
        }
    }
    s.max(0.0)
}

/// Coupling below which the ring sums stand alone.
const G_RING: f64 = 0.012;
/// Domain of the surrogate: coupling [`coupling`] and kT in Hartree. Above the
/// largest coupling the screened proton-proton potential turns attractive and the
/// linear-response picture breaks down.
pub const G_RANGE: [f64; 2] = [1e-4, 6.0];
pub const KT_RANGE: [f64; 2] = [0.45, 10.5];
pub const NG: usize = 26;
pub const NT: usize = 8;

/// Polynomial surrogate of `ln(f/f_DH)` in `(ln coupling, ln kT)`. The coefficients
/// are written by `cargo run --release --example gen_excess` from [`excess_exact`]
/// and tested against it.
pub struct Excess {
    /// Powers of the scaled `ln kT`, each a Chebyshev series in `ln coupling`.
    c: Vec<Cheb>,
}
/// Value and derivatives of the excess free energy per pair, `f(ln n, ln T)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Fx {
    pub f: f64,
    pub n: f64,
    pub t: f64,
    pub nn: f64,
    pub nt: f64,
    pub tt: f64,
}
/// Debye-Hueckel: `-(2/3) (kappa beta)`, per pair, `kappa^2 = 8 pi n beta`.
fn debye(n: f64, kt: f64) -> f64 {
    -(8.0 * PI * n / kt).sqrt() * 2.0 / (3.0 * kt)
}
impl Excess {
    pub fn get() -> &'static Excess {
        static T: OnceLock<Excess> = OnceLock::new();
        T.get_or_init(|| Excess {
            c: crate::excess_table::C.iter().map(|c| Cheb { a: G_RANGE[0].ln(), b: G_RANGE[1].ln(), c: c.to_vec() }).collect(),
        })
    }
    /// Coefficients from the exact path; minutes of work.
    pub fn build() -> Vec<Vec<f64>> {
        let (a, b) = (G_RANGE[0].ln(), G_RANGE[1].ln());
        let (ta, tb) = (KT_RANGE[0].ln(), KT_RANGE[1].ln());
        let (xg, xt) = (Cheb::nodes(a, b, NG), Cheb::nodes(ta, tb, NT));
        let y = par(NG * NT, |i| {
            let (g, t) = (xg[i / NT].exp(), xt[i % NT].exp());
            let n = 3.0 / (4.0 * PI) * (g * t).powi(3);
            (excess_exact(n, t).sum() / debye(n, t)).ln()
        });
        let c: Vec<Vec<f64>> = (0..NG).map(|i| Cheb::from_nodes(ta, tb, &y[i * NT..(i + 1) * NT]).to_monomial()).collect();
        (0..NT).map(|k| Cheb::from_nodes(a, b, &c.iter().map(|c| c[k]).collect::<Vec<_>>()).c).collect()
    }
    /// In `(ln coupling, ln T)`.
    fn ln_ratio(&self, ln_g: f64, ln_t: f64) -> Fx {
        let (ta, tb) = (KT_RANGE[0].ln(), KT_RANGE[1].ln());
        let s = 2.0 / (tb - ta);
        let x = s * (ln_t - ta) - 1.0;
        let mut o = Fx::default();
        for c in self.c.iter().rev() {
            let (v, d, dd) = c.eval2(ln_g);
            // Horner with first and second derivatives in x.
            o.tt = o.tt * x + 2.0 * o.t;
            o.t = o.t * x + o.f;
            o.nt = o.nt * x + o.n;
            o.f = o.f * x + v;
            o.n = o.n * x + d;
            o.nn = o.nn * x + dd;
        }
        o.t *= s;
        o.nt *= s;
        o.tt *= s * s;
        o
    }
    /// Excess free energy per pair in kT with derivatives in `ln n` and `ln T`.
    pub fn eval(&self, n: f64, kt: f64) -> Fx {
        let g = coupling(n, kt);
        assert!((G_RANGE[0]..=G_RANGE[1]).contains(&g) && (KT_RANGE[0]..=KT_RANGE[1]).contains(&kt), "Excess::eval: coupling {g}, kT = {kt} Ha outside the table");
        let q = self.ln_ratio(g.ln(), kt.ln());
        // ln g = ln n/3 - ln T + const
        let l = Fx { f: q.f, n: q.n / 3.0, t: q.t - q.n, nn: q.nn / 9.0, nt: (q.nt - q.nn) / 3.0, tt: q.tt - 2.0 * q.nt + q.nn };
        let f = debye(n, kt) * l.f.exp();
        // ln f = ln ratio + ln n/2 - 3/2 ln T + const
        let (n1, t1) = (l.n + 0.5, l.t - 1.5);
        Fx { f, n: f * n1, t: f * t1, nn: f * (l.nn + n1 * n1), nt: f * (l.nt + n1 * t1), tt: f * (l.tt + t1 * t1) }
    }
}

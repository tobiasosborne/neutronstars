//! Rosseland means against published ones: verification targets, never inputs.
//! PC03 = `potekhin_chabrier_2003_ff_opacity`, PY01 = `potekhin_yakovlev_2001_cooling`.
use ns_micro::constants::*;
use ns_micro::special::gauss_legendre;
use ns_micro::*;
use std::path::Path;

/// Lines at quadrature nodes in `u = h nu/kT`, with the Rosseland weight.
struct Mean {
    lines: Vec<(Line, f64)>,
    t: f64,
}
impl Mean {
    fn new(m: &Micro, t: f64, u_max: f64) -> Mean {
        let edges = [0.02, 0.3, 1.0, 2.5, 5.0, 9.0, 13.0, u_max];
        let (x, w) = gauss_legendre(9);
        let nodes: Vec<(f64, f64)> = edges
            .windows(2)
            .flat_map(|e| x.iter().zip(&w).map(move |(x, w)| (0.5 * (e[0] + e[1]) + 0.5 * (e[1] - e[0]) * x, 0.5 * (e[1] - e[0]) * w)))
            .collect();
        let lines = std::thread::scope(|s| {
            let jobs: Vec<_> = nodes
                .chunks(nodes.len().div_ceil(ns_micro::atoms::threads().min(4)))
                .map(|c| s.spawn(move || c.iter().map(|&(u, w)| (m.line(u * KB * t / H).unwrap(), w * u.powi(4) * (-u).exp() / (-u).exp_m1().powi(2))).collect::<Vec<_>>()))
                .collect();
            jobs.into_iter().flat_map(|j| j.join().unwrap()).collect()
        });
        Mean { lines, t }
    }
    /// Diffusion along and across the field, unpolarised light, then the Rosseland mean:
    /// `1/kappa^par = <3 cos^2/kappa_j>`, `1/kappa^perp = <3/2 sin^2/kappa_j>` over the
    /// sphere. PC03 eq. (kappa-eff) prints the prefactors 3/4 and 3/2 of the integrals over
    /// theta the wrong way round: constant opacity would give 1/2 and 2 instead of 1 and 1.
    fn eval(&self, m: &Micro, rho: f64, bound: bool) -> [f64; 2] {
        let p = m.point(rho, self.t).unwrap();
        // theta = pi/2 (1 - s^3) resolves the forward direction and the vacuum resonance.
        let (x, w) = gauss_legendre(48);
        let (mut num, mut den) = ([0.0; 2], 0.0);
        for (l, g) in &self.lines {
            let free;
            let l = if bound { l } else { free = l.free_only(); &free };
            den += g;
            for (x, w) in x.iter().zip(&w) {
                let th = std::f64::consts::FRAC_PI_4 * (1.0 + x);
                let o = l.eval(&p, th.cos());
                let dw = std::f64::consts::FRAC_PI_4 * w * 2.0 * th.sin();
                for j in 0..2 {
                    let k = o.kappa_abs[j] + o.kappa_sca[j];
                    num[0] += g * dw * 0.5 * 1.5 * th.cos().powi(2) / k;
                    num[1] += g * dw * 0.5 * 0.75 * th.sin().powi(2) / k;
                }
            }
        }
        num.map(|n| den / n)
    }
}

/// `A_n = a_n - b_n f^c_n` and the two ratios of PY01 eqs. (KRmag-l), (KRmag-t);
/// "an average fit error of 5.5\% with the maximum error of 11\%".
fn py01(rho: f64, t: f64, b: f64) -> [f64; 2] {
    let tr = t / 1e6 / 0.15789;
    let c7 = (108.8 + 77.6 * tr.powf(0.834)) / (1.0 + 0.502 * tr.powf(0.355) + 0.245 * tr.powf(0.834));
    let kt = 8.0 * std::f64::consts::PI / 3.0 * (E * E / (ME * C * C)).powi(2) / MP;
    let kff = kt * 2e4 / c7 * rho / (t / 1e6).powf(3.5);
    let f = kff / (kff + kt);
    let a = 1.0 + (1.097 + 0.777 * tr) / (1.0 + 0.536 * tr) * f.powf(0.617) * (1.0 - f).powf(0.77);
    let k0 = (kff + kt) * a;
    let u = HBAR * omega_ce(b) / (2.0 * KB * t);
    let c = |a: f64, b: f64, c: f64| a - b * f.powf(c);
    let (a1, a2, a3) = (c(0.0949, 0.0610, 0.090), c(0.1619, 0.1400, 0.0993), c(0.2587, 0.1941, 0.0533));
    let (a4, a5, a6) = (c(0.3418, 0.0415, 2.15), c(0.4760, 0.3115, 0.2377), c(0.2533, 0.1547, 0.231));
    let par = 1.0 + (a1 * u + (a2 * u).powi(2)) / (1.0 + a3 * u * u) * u * u;
    let perp = (1.0 + (a4 * u).powf(3.5) + (a5 * u).powi(4)) / (1.0 + a6 * u * u);
    [k0 / par, k0 / perp]
}

#[test]
fn ionised_against_the_fit() {
    let m = Micro::new(Config { b: 1e12, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap();
    let l = Mean::new(&m, 1e6, 25.0);
    for rho in [1e-6, 1e-3, 0.1, 1.0, 10.0] {
        let (k, f) = (l.eval(&m, rho, false), py01(rho, 1e6, 1e12));
        println!("rho {rho:e}: par {:.4e} fit {:.4e} ({:+.1} %), perp {:.4e} fit {:.4e} ({:+.1} %)", k[0], f[0], 100.0 * (k[0] / f[0] - 1.0), k[1], f[1], 100.0 * (k[1] / f[1] - 1.0));
        // At 1e-6 g/cm^3 the vacuum rules the modes; the fit leaves it out.
        if rho > 1e-5 {
            assert!((k[0] / f[0] - 1.0).abs() < 0.11 && (k[1] / f[1] - 1.0).abs() < 0.11);
        }
    }
}

#[test]
#[ignore = "needs the full atomic table"]
fn partial_against_pc03() {
    let m = Micro::cached(Config { b: 1e13, matter: Matter::Partial, non_born: NonBorn::default() }, Path::new(env!("CARGO_TARGET_TMPDIR"))).unwrap();
    let l = Mean::new(&m, 1e6, 18.9);
    // PC03 Table 1, log R, log kappa_par, log kappa_perp at 1e6 K, 1e13 G.
    let t = [(-7.4, -4.896, -4.896), (-7.2, -4.872, -4.872), (-0.2, -1.242, -1.447), (0.0, -1.091, -1.295), (0.2, -0.954, -1.158), (0.4, -0.835, -1.039), (0.6, -0.738, -0.941), (0.8, -0.662, -0.866), (3.0, 2.207, 2.039)];
    for (r, par, perp) in t {
        let rho = 10f64.powf(r);
        let (k, k0) = (l.eval(&m, rho, true).map(f64::log10), l.eval(&m, rho, false).map(f64::log10));
        println!("log R {r:+.1}: par {:+.3} PC03 {par:+.3} ({:+.3}) without atoms {:+.3}; perp {:+.3} PC03 {perp:+.3} ({:+.3}) without atoms {:+.3}", k[0], k[0] - par, k0[0], k[1], k[1] - perp, k0[1]);
    }
}

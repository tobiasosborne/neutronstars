//! The assembled opacities: fast path against exact path, derivatives, limits,
//! sum rules, dispersion relation, vacuum resonance.
use ns_micro::constants::*;
use ns_micro::gaunt::gaunt_thermal;
use ns_micro::modes::*;
use ns_micro::*;
use std::f64::consts::PI;

fn micro(b: f64) -> Micro {
    Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap()
}
/// Deterministic low-discrepancy points in (0,1)^4.
fn halton(i: usize) -> [f64; 4] {
    [2, 3, 5, 7].map(|b| {
        let (mut f, mut r, mut k) = (1.0, 0.0, i + 1);
        while k > 0 {
            f /= b as f64;
            r += f * (k % b) as f64;
            k /= b;
        }
        r
    })
}

/// Same physics through the exact kernels, without any polynomial.
fn exact(m: &Micro, nu: f64, p: &Point, mu_b: f64) -> ([f64; 2], [f64; 2]) {
    let r = m.collision_rate_exact(nu, p.t, p.t);
    let w = 2.0 * PI * nu;
    let (we, wp) = (omega_ce(m.b), omega_cp(m.b));
    let g = |ms: f64| 2.0 / 3.0 * E * E * w * w / (ms * C.powi(3));
    let n = p.rho / MH;
    let wpe2 = 4.0 * PI * E * E * n / ME;
    let ch: [_; 3] = std::array::from_fn(|i| {
        let a = i as f64 - 1.0;
        channel(w, w + a * we, w - a * wp, g(ME), g(MP), ME / MP, n * r[usize::from(i != 1)])
    });
    let md = modes(std::array::from_fn(|i| -wpe2 * ch[i].h), &m.vac, mu_b);
    let k = wpe2 / (p.rho * C);
    let f = |j: usize, h: &dyn Fn(&Channel<f64>) -> f64| (0..3).map(|a| md.e2[j][a] * k * h(&ch[a])).sum::<f64>();
    ([f(0, &|c| c.ff), f(1, &|c| c.ff)], [f(0, &|c| c.se + c.sp), f(1, &|c| c.se + c.sp)])
}

fn certify(b: f64, n: usize) -> f64 {
    let m = micro(b);
    let (mut worst, mut at) = (0.0f64, [0.0; 4]);
    for i in 0..n {
        let h = halton(i);
        let nu = 10f64.powf(14.0 + 4.3 * h[0]);
        let l = m.line(nu).unwrap();
        for j in 0..6 {
            let g = halton(101 * i + j);
            let (rho, t, mu) = (10f64.powf(-4.0 + 7.0 * g[1]), 2e5 * 5f64.powf(g[2]), 2.0 * g[3] - 1.0);
            let p = m.point(rho, t).unwrap();
            let o = l.eval(&p, mu);
            let (ka, ks) = exact(&m, nu, &p, mu);
            for q in 0..2 {
                let e = (o.kappa_abs[q] / ka[q] - 1.0).abs().max((o.kappa_sca[q] / ks[q] - 1.0).abs());
                if e > worst {
                    worst = e;
                    at = [nu, rho, t, mu];
                }
            }
        }
    }
    println!("B = {b:.1e}: {} evaluations, worst fast/exact relative error {worst:.1e} at [nu, rho, T, mu] = {at:.4?}, tolerance 1e-8", 6 * n);
    worst
}

#[test]
fn fast_path_equals_exact_path_1e12() {
    assert!(certify(1.3e12, 24) < 1e-8);
}
#[test]
fn fast_path_equals_exact_path_1e13() {
    assert!(certify(1e13, 24) < 1e-8);
}
#[test]
fn fast_path_equals_exact_path_1e14() {
    assert!(certify(1e14, 24) < 1e-8);
}

#[test]
fn derivatives_match_differences() {
    let m = micro(4e12);
    let mut worst = 0.0f64;
    for nu in [3e14, 1.7e16, 2.5e17] {
        let l = m.line(nu).unwrap();
        for (rho, t, mu) in [(1e-3, 3e5, 0.4), (0.3, 5e5, -0.8), (20.0, 9e5, 0.05)] {
            let d = l.eval_d(&m.point(rho, t).unwrap(), mu);
            let v = l.eval(&m.point(rho, t).unwrap(), mu);
            let h = 1e-5f64;
            let at = |a: f64, b: f64| l.eval(&m.point(rho * a.exp(), t * b.exp()).unwrap(), mu);
            let (rp, rm, tp, tm) = (at(h, 0.0), at(-h, 0.0), at(0.0, h), at(0.0, -h));
            for q in 0..2 {
                for f in [|o: &ModeOpacity, q: usize| o.kappa_abs[q], |o: &ModeOpacity, q: usize| o.kappa_sca[q], |o: &ModeOpacity, q: usize| o.n2[q]] {
                    let g = |o: &ModeOpacityD| -> D2 { [o.kappa_abs[q], o.kappa_sca[q], o.n2[q]].into_iter().find(|x| x.v == f(&v, q)).unwrap() };
                    let x = g(&d);
                    let s = x.v.abs();
                    worst = worst.max((x.r - (f(&rp, q) - f(&rm, q)) / (2.0 * h)).abs() / s);
                    worst = worst.max((x.t - (f(&tp, q) - f(&tm, q)) / (2.0 * h)).abs() / s);
                }
            }
        }
    }
    println!("forward-mode vs central differences: worst {worst:.1e} of the value, tolerance 1e-6 (step 1e-5)");
    assert!(worst < 1e-6);
}

#[test]
fn thomson_and_kramers_far_above_the_cyclotron_line() {
    let m = micro(1e11);
    let kt = sigma_t() / MH;
    let w = 1e6 * omega_ce(1e11);
    let g = |ms: f64| 2.0 / 3.0 * E * E / (ms * C.powi(3)) * 1e10; // width at w = 1e5 rad/s: any small number
    let s: [f64; 3] = [-1.0, 0.0, 1.0].map(|a| {
        let c = channel(w, w + a * omega_ce(1e11), w - a * omega_cp(1e11), g(ME), g(MP), ME / MP, 0.0);
        (c.se + c.sp) * 4.0 * PI * E * E / (ME * MH * C) * (2.0 / 3.0 * E * E * w * w / (ME * C.powi(3)) / g(ME))
    });
    println!("scattering per polarisation {s:.9?} vs sigma_T/m_H = {kt:.9}, tolerance 1e-5 (2 w_ce/w = 2e-6, (m_e/m_p)^2 = 3e-7)");
    assert!(s.iter().all(|x| (x / kt - 1.0).abs() < 1e-5));
    // Free-free at B -> 0: McPHAC eq. 12 with our own Gaunt factor. alpha = 0 has no
    // cyclotron factor, and at u >> zeta_e its logarithm forgets the field.
    let (nu, t) = (4e18, 1e6);
    let l = m.line(nu).unwrap();
    let p = m.point(0.7, t).unwrap();
    let u = H * nu / (KB * t);
    let kr = 4.0 * E.powi(6) / (3.0 * ME * H * C) * (2.0 * PI / (3.0 * KB * ME)).sqrt() / t.sqrt() * 0.7 / MH.powi(2)
        * nu.powi(-3) * -(-u).exp_m1() * gaunt_thermal(u, RY / (KB * t));
    let k = l.slab(&p).kappa_abs_a[1];
    println!("free-free alpha = 0: Kramers-Gaunt {kr:.6e}, computed {k:.6e}, ratio {:.6}, tolerance 1e-2 (u/zeta_e = {:.1})", k / kr, u / 13.43);
    assert!((k / kr - 1.0).abs() < 1e-2);
}

#[test]
fn sum_rule_and_kramers_kronig() {
    // Constant damping makes the two-fluid response a rational function analytic in the
    // upper half plane, so both must hold to quadrature accuracy.
    // A light ion (mu = 0.1) keeps every line resolved by the grid; mu is an argument.
    let (we, mu) = (1.0, 0.1);
    let wp = mu * we;
    let (ne, np, nei) = (2e-3, 1e-3, 5e-3);
    for al in [-1.0, 0.0, 1.0] {
        let im = |w: f64| {
            let c = channel(w, w + al * we, w - al * wp, ne, np, mu, nei);
            c.ff + c.se + c.sp // = -Im[(a_p+mu a_e)/D] = w Im(eps)/w_pe^2
        };
        // The response at -w is that of the opposite helicity: integrate over the whole line.
        let both = |w: f64| (im(w), im(-w));
        let n = 400_000;
        let (lo, hi) = (1e-13f64.ln(), 1e6f64.ln());
        let h = (hi - lo) / n as f64;
        let mut s = 0.0;
        for i in 0..=n {
            let w = (lo + i as f64 * h).exp();
            let (a, b) = both(w);
            s += (a + b) * w * h;
        }
        let expect = PI * (1.0 + mu);
        println!("f-sum alpha {al}: int Im(eps) w dw = {s:.7} w_pe^2, expected pi (1 + m_e/m_p) = {expect:.7}, tolerance 1e-5");
        assert!((s / expect - 1.0).abs() < 1e-5);
        // Re chi(w0) = P int Im chi(w)/(w - w0) dw / pi, chi = (eps-1)/w_pe^2, by subtraction on
        // symmetric log panels around w0.
        for w0 in [0.1 * wp, 0.01, 0.5, 3.0] {
            let chi_im = |w: f64| im(w) / w;
            let mut s = 0.0;
            for i in 0..=n {
                // Half-step offset: symmetric about the conductivity pole at w = 0 too.
                let d = w0 * (-23.0 + 40.0 * (i as f64 + 0.5) / n as f64).exp();
                s += (chi_im(w0 + d) - chi_im(w0 - d)) * 40.0 / n as f64;
            }
            let re = -channel(w0, w0 + al * we, w0 - al * wp, ne, np, mu, nei).h;
            // chi has a pole R/w at w = 0 (static Hall conductivity): it adds Re R/w0.
            let kk = s / PI - channel(1e-14, 1e-14 + al * we, 1e-14 - al * wp, ne, np, mu, nei).h * 1e-14 / w0;
            println!("  KK at w = {w0:.3e}: from absorption {kk:.7e}, direct {re:.7e}, tolerance 1e-5 relative");
            assert!((kk / re - 1.0).abs() < 1e-5);
        }
    }
}

#[test]
fn vacuum_resonance_against_published_forms() {
    // Ho & Lai 2003: rho_V = 0.964 Y_e^-1 (B14 E1)^2 f_B^-2, and E_ad = 2.52 keV [...]
    let b = 1e13;
    let m = micro(b);
    let e1 = 1.0; // keV
    let nu = e1 * 1e3 * EV / H;
    let mu_b = 45f64.to_radians().cos();
    let l = m.line(nu).unwrap();
    let r = l.vacuum_resonance(&m, mu_b, 4e5).unwrap().unwrap();
    let d = ALPHA_F / (45.0 * PI) * (b / b_qed()).powi(2);
    let fb2 = 3.0 * d / (m.vac.q + m.vac.m);
    let hl = 0.964 * (0.1 * e1).powi(2) / fb2;
    println!("rho_V: Ho & Lai {hl:.6e}, computed {:.6e}, ratio {:.6}, tolerance 2e-3 (their m_p, not m_p + m_e, and 3 digits)", r.rho_v, r.rho_v / hl);
    assert!((r.rho_v / hl - 1.0).abs() < 2e-3);
    // gamma = (E/E_ad)^3 for H_rho = 1 cm
    let ui = (HBAR * omega_cp(b) / (e1 * 1e3 * EV)).powi(2);
    let ead = |c: f64| c * (fb2.sqrt() * 1.0 * (1.0 - ui).abs()).powf(2.0 / 3.0);
    let mine = e1 / r.gamma_h.cbrt();
    println!("E_ad (H_rho = 1 cm, 45 deg): computed {mine:.5} keV; with coefficient 2.5528 {:.5}; published 2.52 gives {:.5}", ead(2.552_842_946_7), ead(2.52));
    println!("disagreement with the published 2.52: {:+.2} % in E_ad, {:+.2} % in gamma", 100.0 * (mine / ead(2.52) - 1.0), 100.0 * ((ead(2.52) / mine).powi(3) - 1.0));
    assert!((mine / ead(2.552_842_946_7) - 1.0).abs() < 1e-3);
}

#[test]
fn domain_errors_name_the_values() {
    let m = micro(1e13);
    for e in [
        Micro::new(Config { b: 1e9, matter: Matter::Ionised, non_born: NonBorn::None }).err().unwrap(),
        m.line(f64::NAN).err().unwrap(),
        m.point(1.0, 3e4).err().unwrap(),
        m.point(-1.0, 3e5).err().unwrap(),
    ] {
        println!("{e}");
        assert!(e.0.contains("outside"));
    }
}

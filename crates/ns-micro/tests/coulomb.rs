//! Coulomb free energy: known plasmas, internal consistency, surrogate.
use ns_micro::coulomb::*;
use std::f64::consts::PI;

/// Pair density (a0^-3) at `rho` g/cm^3.
fn density(rho: f64) -> f64 {
    use ns_micro::constants::*;
    rho / MH * A0.powi(3)
}

#[test]
fn one_component_plasma() {
    // refs/slattery_doolen_dewitt_1982_ocp.txt: "a =-0.897744, b = 0.95043, c =0.18956",
    // "d =-0.81487"; Monte Carlo fit of U/NkT, stated for the liquid, Gamma >= 1.
    let mc = |g: f64| -0.897_744 * g + 0.950_43 * g.powf(0.25) + 0.189_56 * g.powf(-0.25) - 0.814_87;
    // Hypernetted chains leave out the bridge functions: the tolerances are the size of
    // that known defect, not of the numerics.
    for (g, tol) in [(1.0, 0.005), (2.0, 0.008), (4.0, 0.01), (10.0, 0.015)] {
        let h = ocp(g);
        let e = h.u / mc(g) - 1.0;
        println!("OCP Gamma {g}: u HNC {:.5}, Monte Carlo {:.5}, error {e:+.2e} (tol {tol}), residual {:.0e}", h.u, mc(g), h.residual);
        assert!(e.abs() < tol && h.residual < 1e-8);
    }
    // refs/potekhin_chabrier_2000_eos.tex: "$f_{ii}(\Gamma = 1) = -0.4368$"
    let f = ocp(1.0).f;
    println!("OCP f(1) = {f:.5}, published -0.4368, error {:+.1e}", f + 0.4368);
    assert!((f + 0.4368).abs() < 5e-4);
    // Weak coupling: f -> -Gamma^{3/2}/sqrt 3, u -> -(sqrt 3/2) Gamma^{3/2}.
    let g: f64 = 1e-3;
    let h = ocp(g);
    let e = [h.f / (-g.powf(1.5) / 3f64.sqrt()) - 1.0, h.u / (-g.powf(1.5) * 3f64.sqrt() / 2.0) - 1.0];
    println!("OCP Gamma 1e-3 against Debye-Hueckel: f {:+.1e}, u {:+.1e} (tol 1e-2)", e[0], e[1]);
    assert!(e.iter().all(|e| e.abs() < 1e-2));
}

#[test]
fn hnc_functional_is_the_coupling_integral() {
    // f(Gamma) - f(0.5) = Int u dGamma/Gamma, Simpson in ln Gamma.
    let (a, b, n) = (0.5f64, 4.0f64, 16);
    let h = (b / a).ln() / n as f64;
    let s: f64 = (0..=n).map(|i| ocp(a * (h * i as f64).exp()).u * h / 3.0 * if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 }).sum();
    let d = ocp(b).f - ocp(a).f;
    println!("f(4) - f(0.5): functional {d:.7}, coupling integral {s:.7}, difference {:.1e} (tol 2e-4)", d - s);
    assert!((d - s).abs() < 2e-4);
}

/// refs/potekhin_chabrier_2000_eos.tex eq. fitionu and the integral below it, Caillol
/// parameters of its Table tab-ii; eq. fitscr with Z = 1, non-relativistic (h = 1).
fn pc2000(n: f64, kt: f64) -> f64 {
    let a = (3.0 / (4.0 * PI * n)).cbrt();
    let (g, rs) = (1.0 / (a * kt), a);
    let (a1, a2, b1, b2, b3, b4) = (-0.907_347f64, 0.628_49f64, 4.5e-3, 170.0, -8.4e-5, 3.7e-3);
    let a3 = -(3f64.sqrt()) / 2.0 - a1 / a2.sqrt();
    let fii = a1 * ((g * (a2 + g)).sqrt() - a2 * ((g / a2).sqrt() + (1.0 + g / a2).sqrt()).ln())
        + 2.0 * a3 * (g.sqrt() - g.sqrt().atan())
        + b1 * (g - b2 * (1.0 + g / b2).ln())
        + 0.5 * b3 * (1.0 + g * g / b4).ln();
    let cdh = (2f64.powf(1.5) - 2.0) / 3f64.sqrt();
    let ctf = 18.0 / 175.0 * (12.0 / PI).powf(2.0 / 3.0) * 0.2;
    let g1 = 1.0 + 0.78 * g.sqrt() / (21.0 + g * rs.powi(-3));
    let fie = -g * (cdh * g.sqrt() + ctf * 1.11 * g.powf(1.16) * g1) / (1.0 + 0.2 * g.sqrt() + 1.11 * g.powf(1.16) / rs);
    fii + fie
}

#[test]
fn two_component_plasma() {
    // Debye-Hueckel limit of the pair: -(2/3) kappa/kT, kappa^2 = 8 pi n/kT.
    let kt = 1.267;
    let n = density(1e-6);
    let dh = -2.0 / 3.0 * (8.0 * PI * n / kt).sqrt() / kt;
    let f = excess_exact(n, kt).sum();
    println!("rho 1e-6: f {f:.6e}, Debye-Hueckel {dh:.6e}, ratio - 1 = {:+.1e} (tol 1e-2)", f / dh - 1.0);
    assert!((f / dh - 1.0).abs() < 1e-2);
    // Proton part against the published zero-field fit f_ii + f_ie, where the zero-field
    // electrons are not degenerate (a quantising field lifts the degeneracy).
    for (rho, kt, tol) in [(0.03, 3.167, 0.02), (0.1, 3.167, 0.03), (0.3, 3.167, 0.04), (1.0, 10.0, 0.03), (3.0, 10.0, 0.04)] {
        let p = excess_exact(density(rho), kt);
        let (ours, fit) = (p.pp + p.cloud, pc2000(density(rho), kt));
        println!("rho {rho} kT {kt}: protons {ours:.4}, PC2000 f_ii + f_ie {fit:.4}, {:+.1} %; all {:.4}", 100.0 * (ours / fit - 1.0), p.sum());
        assert!((ours / fit - 1.0).abs() < tol);
    }
}

#[test]
fn surrogate_against_exact() {
    let (mut rel, mut abs) = (0.0f64, 0.0f64);
    for (g, kt) in [(2e-4f64, 0.6f64), (3e-3, 2.0), (0.02, 8.0), (0.05, 1.1), (0.2, 0.5), (0.7, 3.0), (1.7, 1.27), (3.1, 0.7), (5.5, 3.2)] {
        let n = 3.0 / (4.0 * PI) * (g * kt).powi(3);
        let (e, s) = (excess_exact(n, kt).sum(), Excess::get().eval(n, kt));
        let r = s.f / e - 1.0;
        println!("Gamma {g} kT {kt}: exact {e:.6e}, surrogate {:.6e}, {r:+.1e}", s.f);
        rel = rel.max(r.abs());
        abs = abs.max((s.f - e).abs());
        // Derivatives of the surrogate itself.
        let ev = |a: f64, b: f64| Excess::get().eval(n * (1e-5 * a).exp(), kt * (1e-5 * b).exp());
        let d = |f: &dyn Fn(Fx) -> f64, a: f64, b: f64| (f(ev(a, b)) - f(ev(-a, -b))) / 2e-5;
        for (x, y) in [(s.n, d(&|f| f.f, 1.0, 0.0)), (s.t, d(&|f| f.f, 0.0, 1.0)), (s.nn, d(&|f| f.n, 1.0, 0.0)), (s.nt, d(&|f| f.n, 0.0, 1.0)), (s.tt, d(&|f| f.t, 0.0, 1.0))] {
            assert!((x - y).abs() < 1e-7 * s.f.abs().max(x.abs()), "derivative {x} against {y}");
        }
    }
    println!("surrogate against exact: worst relative {rel:.1e} (tol 1e-3), worst absolute {abs:.1e} (tol 5e-4)");
    assert!(rel < 1e-3 && abs < 5e-4);
}

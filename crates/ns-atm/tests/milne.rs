//! Grey atmosphere against the exact Milne solution (oracle/milne.py, mpmath).
use ns_atm::consts::{MP, KB};
use ns_atm::medium::{Grey, Medium};
use ns_atm::solver::*;
use ns_atm::transfer::Conversion;

fn grey(elements: usize, rings: usize, dg: bool, order: usize, m_top: f64) -> (Atmosphere, Grey) {
    let g = Grey { kappa: 1.0 };
    let cfg = SolverConfig { m_top, m_bot: 3e2, elements, rings, tol: 1e-8, conversion: Conversion::None, nu_order: order, double_gauss: dg, ..Default::default() };
    let spec = ModelSpec { teff: 1e6, gravity: 1e14, theta_bn: 0.0, column: Extent::SemiInfinite };
    let a = solve(&g, None, &spec, &cfg).unwrap();
    (a, g)
}
/// (tau, relative error of T^4) against the mpmath solution
fn errors(a: &Atmosphere) -> Vec<(f64, f64, f64)> {
    include!("data/hopf.in")
        .iter()
        .map(|&(tau, q)| {
            let x = f64::max(tau, a.m[0]).ln();
            let got = 4.0 / 3.0 * (a.mesh.interp(&a.theta, x).exp() / a.spec.teff).powi(4) - x.exp();
            (tau, got, (got - q) / (x.exp() + q))
        })
        .collect()
}

#[test]
#[ignore = "resolution study"]
fn milne_resolution() {
    for (ne, nr, dg, order, mt) in [(26, 16, false, 6, 1e-6), (40, 16, false, 6, 1e-6), (26, 24, false, 6, 1e-6), (26, 24, true, 6, 1e-6), (26, 40, true, 6, 1e-6), (26, 24, true, 10, 1e-6), (26, 24, true, 6, 1e-8), (40, 40, true, 8, 1e-8), (44, 32, false, 6, 1e-8), (44, 36, false, 6, 1e-8), (52, 48, false, 6, 1e-8)] {
        let (a, _) = grey(ne, nr, dg, order, mt);
        let e: Vec<String> = errors(&a).iter().map(|e| format!("{:.0e}:{:+.1e}", e.0, e.2)).collect();
        println!("study elements {ne} angles {nr} double-gauss {dg} nu-order {order} m_top {mt:.0e} t {:.2} s: {}", a.report.seconds, e.join(" "));
    }
}

#[test]
fn grey_atmosphere_reproduces_the_milne_problem() {
    let (a, g) = grey(44, 36, false, 6, 1e-8);
    println!("history (flux err, RE err, step): {:?}", a.report.history);
    assert!((g.density(1.0, 1.0) - MP / (2.0 * KB)).abs() < 1e-20);
    let mut worst = 0.0f64;
    // q(tau) from oracle/milne.py
    for (tau, got, rel) in errors(&a) {
        println!("tau={tau:7.3} computed q {got:.10} rel err in T^4 {rel:+.2e} against the exact solution, tol 1e-6");
        worst = worst.max(rel.abs());
    }
    assert!(worst < 1e-6, "worst relative error {worst:e}");
}

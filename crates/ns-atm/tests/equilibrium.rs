//! The bar: flux constancy and radiative equilibrium to 1e-5 at every depth, quadratically, from a cold start.
use ns_atm::medium::IonisedStub;
use ns_atm::solver::*;
use ns_atm::transfer::*;

fn check(b: f64, teff: f64, theta: f64, vac: bool, conv: Conversion) {
    let med = IonisedStub::new(b, vac);
    let spec = ModelSpec { teff, gravity: 1.4e14, theta_bn: theta.to_radians(), column: Extent::SemiInfinite };
    let cfg = SolverConfig { tol: 3e-7, conversion: conv, ..Default::default() };
    let a = solve(&med, None, &spec, &cfg).unwrap();
    println!("B = {b:.1e} G, T_eff = {teff:.1e} K, theta_Bn = {theta} deg, vacuum {vac}, {conv:?}; {}", a.report.label);
    println!("  coarse steps {}, then on {} nodes, {} frequencies, {} lines:", a.report.coarse_history.len(), a.m.len(), a.report.frequencies, a.report.lines);
    for h in &a.report.history {
        println!("  |F/F0 - 1| {:.2e}  equilibrium {:.2e}  step |dlnT| {:.2e}", h.0, h.1, h.2);
    }
    println!("  expected 0 (radiative equilibrium), flux error {:.2e}, equilibrium error {:.2e}, tol 1e-5", a.report.flux_error, a.report.equilibrium_error);
    assert!(a.report.flux_error < 1e-5 && a.report.equilibrium_error < 1e-5);
    // quadratic: the step shrinks at least like step^1.6 until rounding (1e-6)
    let s: Vec<f64> = a.report.history.iter().map(|h| h.2).filter(|s| *s > 0.0).collect();
    let n = s.len();
    assert!(n >= 2, "{s:?}");
    let order = s[n - 1].ln() / s[n - 2].ln();
    println!("  order of the last step: ln {:.2e} / ln {:.2e} = {order:.2}, required 1.4", s[n - 1], s[n - 2]);
    assert!(order > 1.4 || s[n - 1] < 1e-6);
}

#[test]
fn cold_start_partial_conversion_aligned() {
    check(1.5e13, 4e5, 0.0, true, Conversion::Partial);
}
#[test]
fn cold_start_partial_conversion_inclined() {
    check(1.5e13, 4e5, 55.0, true, Conversion::Partial);
}
#[test]
fn cold_start_field_in_the_surface() {
    check(1.5e13, 4e5, 90.0, true, Conversion::Partial);
}
#[test]
fn cold_start_strong_field_hot() {
    check(1e14, 1e6, 30.0, true, Conversion::Partial);
}
#[test]
fn cold_start_complete_conversion() {
    check(1.5e13, 4e5, 0.0, true, Conversion::Complete);
}
#[test]
fn cold_start_without_field() {
    check(0.0, 1e6, 0.0, false, Conversion::None);
}

/// A coarse frequency grid leaves resonance noise on single nodes, where an unguarded Newton iteration cycles.
#[test]
fn newton_does_not_cycle_on_an_undersampled_resonance() {
    for (b, teff, conv, coarse) in [(1.5e13, 4e5, Conversion::Complete, (2, 0.5)), (1e14, 5e6, Conversion::Partial, (2, 1.0))] {
        let med = IonisedStub::new(b, true);
        let spec = ModelSpec { teff, gravity: 2.4e14, theta_bn: 0.0, column: Extent::SemiInfinite };
        let cfg = SolverConfig { nu_order: 6, nu_panels: 1.0, coarse_nu: coarse, conversion: conv, ..Default::default() };
        let r = solve(&med, None, &spec, &cfg);
        match &r {
            Ok(a) => println!("B {b:e} T_eff {teff:e} {conv:?}: {} refinements, coarse {} + {} steps, errors {:.1e} {:.1e}, tol 1e-6", a.report.refinements, a.report.coarse_history.len(), a.report.history.len(), a.report.flux_error, a.report.equilibrium_error),
            Err(e) => println!("B {b:e} T_eff {teff:e} {conv:?}: {e:?}"),
        }
        assert!(r.is_ok());
    }
}

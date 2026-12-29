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

/// The default angular quadrature against one with twice the rings and azimuths: close to alignment, where the
/// horizon cuts a thin panel of rings, and far from it, where the flux depends on the azimuth.
#[test]
fn default_rays_resolve_any_inclination() {
    let med = IonisedStub::new(1.5e13, true);
    for theta in [0.1, 0.8] {
        let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: theta, column: Extent::SemiInfinite };
        let run = |rings: usize, azimuths: usize| solve(&med, None, &spec, &SolverConfig { rings, azimuths, elements: 18, tol: 1e-5, ..Default::default() }).unwrap();
        let d = SolverConfig::default();
        let (a, b) = (run(d.rings, d.azimuths), run(16, 16));
        let dt = a.theta.iter().zip(&b.theta).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        let nu = 1.0 * ns_atm::consts::KEV / ns_atm::consts::H;
        let df = a.flux(&med, None, nu) / b.flux(&med, None, nu) - 1.0;
        println!("theta_Bn {theta}: {} against {} rays: largest |d ln T| {dt:.1e} (tol 6e-3), flux at 1 keV {df:+.1e} (tol 1e-2)", a.report.lines, b.report.lines);
        assert!(dt < 6e-3 && df.abs() < 1e-2);
    }
}

/// Between 0.05 and 1 g/cm^2 the net heating of this atmosphere has a flat stretch below the equilibrium temperature
/// where it rises with T. Newton's method, thrown into it by the long first steps, used to stay there.
#[test]
fn cold_start_beside_a_layer_that_heats_the_more_the_hotter_it_is() {
    let med = ns_atm::ionised::IonisedMicro::new(9.669e13, true);
    let spec = ModelSpec { teff: 3.464e5, gravity: 1.897e14, theta_bn: std::f64::consts::FRAC_PI_4, column: Extent::SemiInfinite };
    let atm = solve(&med, None, &spec, &SolverConfig { tol: 1e-5, ..Default::default() }).unwrap();
    let r = &atm.report;
    println!("flux error {:.1e}, equilibrium error {:.1e} (tol 1e-5), {} steps, {} refinements (0 allowed)", r.flux_error, r.equilibrium_error, r.history.len(), r.refinements);
    assert!(r.flux_error < 1e-5 && r.equilibrium_error < 1e-5 && r.refinements == 0 && r.history.len() <= 12);
}

/// The start of a magnetised model follows the power law of the solutions: the coarse stage needs a few steps, where
/// from a grey start it needs seven or eight to cool the surface, half an e-fold at a time.
#[test]
fn cold_start_takes_few_steps() {
    for (b, teff, theta) in [(1.5e13, 4e5, 0.8), (3e12, 1.5e5, 1.2), (3e13, 1e6, 0.4)] {
        let spec = ModelSpec { teff, gravity: 1.4e14, theta_bn: theta, column: Extent::SemiInfinite };
        let atm = solve(&IonisedStub::new(b, true), None, &spec, &SolverConfig::default()).unwrap();
        let r = &atm.report;
        println!("B {b:e} T_eff {teff:e}: {} coarse rows (tol 5), {} fine rows (tol 5), {} refinements, flux error {:.1e} (tol 1e-6)", r.coarse_history.len(), r.history.len(), r.refinements, r.flux_error);
        assert!(r.coarse_history.len() <= 5 && r.history.len() <= 5 && r.refinements == 0 && r.flux_error < 1e-6);
    }
}

/// An unreachable tolerance: the balance stalls at rounding. That is an error, unless the caller names a larger error
/// that will do; the report then says what was reached.
#[test]
fn a_stalled_balance_is_accepted_only_on_request() {
    let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: 0.0, column: Extent::SemiInfinite };
    let cfg = SolverConfig { elements: 8, rings: 4, nu_panels: 0.5, coarse_nu: (2, 0.5), tol: 1e-17, max_newton: 6, ..SolverConfig::default() };
    let med = IonisedStub::new(1.5e13, true);
    let run = |accept: f64| solve(&med, None, &spec, &SolverConfig { accept, ..cfg.clone() });
    assert!(matches!(run(0.0), Err(AtmError::NotConverged { .. })));
    let r = run(1e-6).unwrap().report;
    println!("tolerance 1e-17, accepted up to 1e-6: flux error {:.1e}, equilibrium error {:.1e}", r.flux_error, r.equilibrium_error);
    let e = r.flux_error.max(r.equilibrium_error);
    assert!(e > 1e-17 && e < 1e-6);
}

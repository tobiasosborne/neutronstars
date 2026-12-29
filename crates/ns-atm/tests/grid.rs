//! Interpolation between models: axes, parity in the inclination, reduced basis, file format, a small real grid.
use ns_atm::consts::*;
use ns_atm::grid::*;
use ns_atm::medium::*;
use ns_atm::patch::*;
use ns_atm::solver::*;
use proptest::prelude::*;
use std::f64::consts::FRAC_PI_2;

#[test]
fn an_axis_of_one_node_admits_only_that_value() {
    let a = Axis::log(1.6e14, 1.6e14, 1);
    assert_eq!((a.nodes.clone(), a.weights(1.6e14).unwrap()), (vec![1.6e14], vec![1.0]));
    assert!(a.weights(1.601e14).is_err() && a.weights(1.599e14).is_err());
    assert!(std::panic::catch_unwind(|| Axis::log(1.0, 2.0, 1)).is_err());
}

proptest! {
    #[test]
    fn chebyshev_axis_reproduces_polynomials_of_the_logarithm(n in 2usize..9, f in 0.0f64..1.0, c in proptest::collection::vec(-1.0f64..1.0, 9)) {
        let a = Axis::log(1e5, 1.2e6, n);
        prop_assert_eq!(a.nodes.len(), n);
        let p = |x: f64| { let z = (x / 3e5).ln(); (0..n).rev().fold(0.0, |s, k| s * z + c[k]) };
        let x = 1e5 * 12f64.powf(f);
        let w = a.weights(x).unwrap();
        let got: f64 = w.iter().zip(&a.nodes).map(|(w, x)| w * p(*x)).sum();
        prop_assert!((got - p(x)).abs() < 1e-10, "{got} {}", p(x));
        prop_assert!(a.weights(0.99e5).is_err() && a.weights(1.21e6).is_err() && a.weights(f64::NAN).is_err());
    }
    #[test]
    fn inclination_axis_reproduces_even_and_odd_harmonics(n in 3usize..8, f in 0.0f64..1.0, c in proptest::collection::vec(-1.0f64..1.0, 16)) {
        let t = f * FRAC_PI_2;
        let (e, o) = inclination_weights(n, t);
        let even = |t: f64| (0..n).map(|k| c[k] * (2.0 * k as f64 * t).cos()).sum::<f64>();
        let odd = |t: f64| (1..n - 1).map(|k| c[8 + k] * (2.0 * k as f64 * t).sin()).sum::<f64>();
        let node = |j: usize| FRAC_PI_2 * j as f64 / (n - 1) as f64;
        let (a, b): (f64, f64) = ((0..n).map(|j| e[j] * even(node(j))).sum(), (0..n).map(|j| o[j] * odd(node(j))).sum());
        prop_assert!((a - even(t)).abs() < 1e-10 && (b - odd(t)).abs() < 1e-10, "{a} {} {b} {}", even(t), odd(t));
    }
}

#[test]
fn a_small_grid_reproduces_models_between_its_nodes() {
    let axes = Axes { teff: Axis::log(4e5, 5.5e5, 3), b: Axis::log(1.35e13, 1.5e13, 2), theta: 3, gravity: Axis::log(1.4e14, 1.8e14, 2), column: None };
    let layout = Layout { below: 36, above: 40, angles: 16, mus: 6, ..Layout::default() };
    // a coarse model: the grid must reproduce it, right or wrong
    let cfg = SolverConfig { elements: 12, rings: 6, nu_panels: 1.5, coarse_nu: (2, 1.0), ..SolverConfig::default() };
    let medium = |b: f64| -> Box<dyn ns_atm::medium::Medium> { Box::new(IonisedStub::new(b, true)) };
    let build = Build { axes, layout: layout.clone(), config: cfg.clone(), label: "test".into() };
    let raw = build.compute(&medium, None, None).unwrap();
    let models = raw.len();
    let grid = AtmGrid::compress(&build, raw, 1e-2);
    println!("{} models, {} basis tables, residual {:.1e} (tol 1e-2)", models, grid.rank(), grid.truncation());
    assert!(grid.truncation() <= 1e-2 && grid.rank() < models);

    // the file format is exact, and notices damage
    let file = std::env::temp_dir().join(format!("ns-atm-grid-test-{}", std::process::id()));
    grid.save(&file).unwrap();
    let copy = AtmGrid::load(&file).unwrap();
    let mut bytes = std::fs::read(&file).unwrap();
    let k = bytes.len() * 2 / 3;
    bytes[k] ^= 4;
    std::fs::write(&file, &bytes).unwrap();
    assert!(AtmGrid::load(&file).is_err(), "damaged file accepted");
    std::fs::remove_file(&file).unwrap();

    let mut worst = 0.0f64;
    for (teff, b, th, g) in [(4.7e5, 1.42e13, 0.6, 1.6e14), (4e5, 1.5e13, FRAC_PI_2, 1.4e14), (5.3e5, 1.38e13, 0.0, 1.7e14)] {
        let p = ModelPoint { teff, b, theta_bn: th, gravity: g, column: Extent::SemiInfinite };
        let patch = grid.bind(&p).unwrap();
        let again = copy.bind(&p).unwrap();
        let band = grid.bind_band(&p, (0.1 * KEV / H, 0.9 * KEV / H)).unwrap();
        let med = IonisedStub::new(b, true);
        let spec = ModelSpec { teff, gravity: g, theta_bn: th, column: Extent::SemiInfinite };
        let atm = solve(&med, None, &spec, &cfg).unwrap();
        let direct = atm.patch(&med, None, &layout).unwrap();
        // the temperature profile comes with the same tables
        let profile = grid.profile(&p).unwrap();
        assert!((profile[0].0 / cfg.m_top - 1.0).abs() < 1e-12 && (profile.last().unwrap().0 / cfg.m_bot - 1.0).abs() < 1e-12);
        let dt = profile.iter().map(|(m, t)| (t / atm.mesh.interp(&atm.theta, m.ln()).exp() - 1.0).abs()).fold(0.0, f64::max);
        println!("T_eff {teff:e} B {b:e} theta_Bn {th:.2} g {g:e}: largest relative error of T(m) at {} depths {dt:.1e} (tol 2e-2)", profile.len());
        assert!(dt < 2e-2);
        for (k, e) in [0.004, 0.03, 0.11, 0.25, 0.6, 0.88, 2.0].into_iter().enumerate() {
            let nu = e * KEV / H;
            let (mu, phi) = (0.15 + 0.12 * k as f64, 0.9 * k as f64);
            let want = direct.intensity(nu, mu, phi).unwrap();
            let got = patch.intensity(nu, mu, phi).unwrap();
            assert_eq!(got, again.intensity(nu, mu, phi).unwrap());
            if (0.1..0.9).contains(&e) {
                assert_eq!(got, band.intensity(nu, mu, phi).unwrap());
            } else {
                assert!(band.intensity(nu, mu, phi).is_err());
            }
            let err = (0..2).map(|j| (got[j] - want[j]).abs()).fold(0.0, f64::max) / (want[0] + want[1]);
            worst = worst.max(err);
            println!("T_eff {teff:e} B {b:e} theta_Bn {th:.2} g {g:e} E {e} keV: expected {want:?} computed {got:?} error/total {err:.1e} (tol 3e-2)");
        }
    }
    assert!(worst < 3e-2);
    for bad in [(3e5, 1.4e13, 0.1, 1.5e14), (4.5e5, 1.6e13, 0.1, 1.5e14), (4.5e5, 1.4e13, 1.6, 1.5e14), (4.5e5, 1.4e13, 0.1, 2e14), (f64::NAN, 1.4e13, 0.1, 1.5e14)] {
        assert!(grid.bind(&ModelPoint { teff: bad.0, b: bad.1, theta_bn: bad.2, gravity: bad.3, column: Extent::SemiInfinite }).is_err(), "{bad:?}");
    }
    assert!(grid.bind(&ModelPoint { teff: 4.5e5, b: 1.4e13, theta_bn: 0.1, gravity: 1.5e14, column: Extent::Finite(1.0) }).is_err());
}

/// Tables kept on disk are found again by what they contain, never by their place in the grid.
#[test]
fn an_interrupted_build_continues_and_a_changed_build_starts_afresh() {
    let layout = Layout { below: 36, above: 40, angles: 16, mus: 4, ..Layout::default() };
    let cfg = SolverConfig { elements: 10, rings: 4, azimuths: 4, nu_panels: 1.0, coarse_nu: (2, 1.0), tol: 1e-3, ..SolverConfig::default() };
    let axes = |t: f64| Axes { teff: Axis::log(4e5, t, 2), b: Axis::log(1.5e13, 1.5e13, 1), theta: 2, gravity: Axis::log(1.6e14, 1.6e14, 1), column: None };
    let medium = |b: f64| -> Box<dyn ns_atm::medium::Medium> { Box::new(IonisedStub::new(b, true)) };
    let build = |t: f64, c: &SolverConfig| Build { axes: axes(t), layout: layout.clone(), config: c.clone(), label: "test".into() };
    let dir = std::env::temp_dir().join(format!("ns-atm-store-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let files = || std::fs::read_dir(&dir).unwrap().count();
    let same = |a: &[Raw], b: &[Raw]| a.len() == b.len() && a.iter().zip(b).all(|(a, b)| a.up == b.up && a.profile == b.profile);
    let first = build(5e5, &cfg).compute(&medium, None, Some(&dir)).unwrap();
    assert_eq!(files(), 4);
    let again = build(5e5, &cfg).compute(&medium, None, Some(&dir)).unwrap();
    assert!(same(&first, &again) && files() == 4, "continued build differs");
    // half of the models are shared, the other half have another T_eff
    let other = build(4.5e5, &cfg).compute(&medium, None, Some(&dir)).unwrap();
    let fresh = build(4.5e5, &cfg).compute(&medium, None, None).unwrap();
    println!("4 models, then 2 more: {} files (expected 6)", files());
    assert!(same(&other, &fresh) && files() == 6, "tables of another grid were taken over");
    // another resolution shares nothing
    build(5e5, &SolverConfig { elements: 11, ..cfg.clone() }).compute(&medium, None, Some(&dir)).unwrap();
    assert_eq!(files(), 10);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A plasma that cannot be computed above some temperature.
struct Fragile(IonisedStub);
impl Medium for Fragile {
    fn field(&self) -> f64 {
        self.0.field()
    }
    fn vacuum(&self) -> Vacuum {
        self.0.vacuum()
    }
    fn density(&self, p: f64, t: f64) -> f64 {
        self.0.density(p, t)
    }
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response {
        assert!(t < 4e6, "Fragile: T = {t:e}");
        self.0.response(nu, rho, t)
    }
    fn label(&self) -> String {
        "fragile".into()
    }
}

#[test]
fn a_failing_model_is_reported_after_all_others_are_stored() {
    let layout = Layout { below: 36, above: 40, angles: 16, mus: 4, ..Layout::default() };
    let config = SolverConfig { elements: 10, rings: 4, azimuths: 4, nu_panels: 1.0, coarse_nu: (2, 1.0), tol: 1e-3, ..SolverConfig::default() };
    let axes = Axes { teff: Axis::log(4e5, 8e5, 2), b: Axis::log(1.5e13, 1.8e13, 2), theta: 2, gravity: Axis::log(1.6e14, 1.6e14, 1), column: None };
    let build = Build { axes, layout, config, label: "test".into() };
    let medium = |b: f64| -> Box<dyn Medium> { Box::new(Fragile(IonisedStub::new(b, true))) };
    let dir = std::env::temp_dir().join(format!("ns-atm-failing-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let e = format!("{:?}", build.compute(&medium, None, Some(&dir)).err().expect("the hot models cannot be computed"));
    let files = std::fs::read_dir(&dir).unwrap().count();
    println!("{files} tables stored (expected 4), {e}");
    assert_eq!(files, 4);
    assert!(e.contains("4 of 8 models failed") && e.matches("Fragile: T").count() == 4, "{e}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Models accepted short of the tolerance keep their error in the store, and the grid names them.
#[test]
fn accepted_errors_are_stored_and_listed() {
    let layout = Layout { below: 36, above: 40, angles: 16, mus: 4, ..Layout::default() };
    let config = SolverConfig { elements: 10, rings: 4, nu_panels: 1.0, coarse_nu: (2, 1.0), tol: 1e-17, accept: 1e-4, max_newton: 6, ..SolverConfig::default() };
    let axes = Axes { teff: Axis::log(4e5, 4e5, 1), b: Axis::log(1.5e13, 1.5e13, 1), theta: 2, gravity: Axis::log(1.6e14, 1.6e14, 1), column: None };
    let build = Build { axes, layout, config, label: "test".into() };
    let medium = |b: f64| -> Box<dyn Medium> { Box::new(IonisedStub::new(b, true)) };
    let dir = std::env::temp_dir().join(format!("ns-atm-accepted-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let first = build.compute(&medium, None, Some(&dir)).unwrap();
    let again = build.compute(&medium, None, Some(&dir)).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    println!("errors {:?}", first.iter().map(|r| r.error).collect::<Vec<_>>());
    assert!(first.iter().all(|r| r.error > 1e-17 && r.error < 1e-4) && first == again);
    let mut grid = AtmGrid::compress(&build, first, 1e-2);
    grid.certify("measured errors".into());
    println!("{}", grid.certificate());
    assert!(grid.certificate().contains("2 of 2 models") && grid.certificate().contains("measured errors"));
}

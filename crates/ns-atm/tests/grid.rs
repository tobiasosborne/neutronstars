//! Interpolation between models: axes, parity in the inclination, reduced basis, file format, a small real grid.
use ns_atm::consts::*;
use ns_atm::grid::*;
use ns_atm::medium::IonisedStub;
use ns_atm::patch::*;
use ns_atm::solver::*;
use proptest::prelude::*;
use std::f64::consts::FRAC_PI_2;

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
    let grid = AtmGrid::compress(&build, &raw, 1e-2);
    println!("{} models, {} basis tables, residual {:.1e} (tol 1e-2)", raw.len(), grid.rank(), grid.truncation());
    assert!(grid.truncation() <= 1e-2 && grid.rank() < raw.len());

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

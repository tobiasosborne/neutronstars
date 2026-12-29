//! This lane's lensing and disc integral against lane gr's independent ones.
use ns_surf::Stokes;
use ns_surf::condensed::Ions;
use ns_surf::consts::*;
use ns_surf::ensemble::*;
use ns_surf::lens::Lens;
use ns_surf::tmap::MapKind;

#[test]
fn deflection_equals_the_exact_kernel_of_ns_gr() {
    let mut worst = 0.0f64;
    for x in [0.05, 0.2, 0.32, 0.45, 0.58, 0.65] {
        let lens = Lens::new(x);
        for mu in [0.0, 1e-3, 0.02, 0.1, 0.35, 0.7, 0.95, 0.9999] {
            // sight line of an observer on the surface: angle from the inward radial
            let want = ns_gr::exact::sweep_to_infinity(x, 1.0, std::f64::consts::PI - f64::acos(mu));
            worst = worst.max((lens.psi(mu) - want).abs());
        }
    }
    println!("deflection angle: worst difference to ns-gr over 48 rays {worst:.1e} rad, tolerance 1e-12");
    assert!(worst < 1e-12);
}

/// The whole chain from a surface point to F_nu at Earth, with every ray, every
/// redshift and every emission angle taken from lane gr.
#[test]
fn flux_at_earth_through_the_disc_of_ns_gr() {
    let p = StarParams {
        label: "cross-check".into(), weight: 1.0,
        mass_g: 1.4 * GM_SUN / G_NEWTON, radius_cm: 1.25e6, distance_cm: 123.0 * PARSEC,
        b_pole: 2e13, t_pole: 7e5, map: MapKind::FluxTube { depth: 0.004, chi: 0.01 },
        obliquity: 0.5, inclination: 0.9, model: ModelKind::Condensed { ions: Ions::Free, eta_rho: 1.0 },
        n_h: 0.0, a_v: 0.0, chi2: 0.0, chi2_hst: 0.0,
    };
    let star = Star::new(&p);
    let gr = ns_gr::star::Star::new(GM_SUN * 1.4, p.radius_cm).with_spin([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.0);
    let obs = [p.inclination.sin(), 0.0, p.inclination.cos()];
    let nu: Vec<f64> = [0.003, 0.15, 0.4].iter().map(|e| kev_to_hz(*e)).collect();
    let mut worst = 0.0f64;
    for phase in [0.4, 2.2] {
        let mut want = vec![0.0; 3];
        for n in ns_gr::disc::disc_at_infinity(&gr, obs, 0.0, 12, 36) {
            let loc: Vec<f64> = nu.iter().map(|v| v / n.g).collect();
            let mut s = [Stokes::default(); 3];
            star.radiance_spectrum(n.n_body, n.k_body, phase, &loc, &mut s);
            want.iter_mut().zip(&s).for_each(|(w, s)| *w += n.weight * n.g.powi(3) * s.i / p.distance_cm.powi(2));
        }
        let mut got = vec![0.0; 3];
        star.earth_spectrum(phase, &nu, &mut got, 12);
        for i in 0..3 {
            println!("phase {phase}, {:.3} keV: expected {:.8e} [ns-gr disc], computed {:.8e}, error {:+.1e}, tolerance 1e-9", hz_to_kev(nu[i]), want[i], got[i], got[i] / want[i] - 1.0);
            worst = worst.max((got[i] / want[i] - 1.0).abs());
        }
    }
    assert!(worst < 1e-9, "worst {worst}");
}

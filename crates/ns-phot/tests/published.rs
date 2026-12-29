//! Published synthetic photometry as verification targets. Residuals are printed.
mod common;
use common::{kelvin, refs, xray_blackbody};
use ns_phot::*;

/// Kaplan et al. (2011) Tables 3 and 4: band, row of RX J1856.5-3754, the 10^6 K blackbody
/// scaled to F450W = 25, effective wavelength, A_lambda/A_V.
const KAPLAN: [(BandId, f64, f64, f64, f64); 12] = [
    (BandId::StisFuv, 21.88, 19.81, 1355.0, 3.11),
    (BandId::StisFuvF25Srf2, 22.13, 20.08, 1442.0, 2.84),
    (BandId::AcsSbcF140lp, 22.34, 20.29, 1517.0, 2.71),
    (BandId::Wfpc2F170w, 23.00, 20.96, 1769.0, 2.65),
    (BandId::StisNuvF25Qtz, 24.09, 22.05, 2283.0, 2.58),
    (BandId::Wfpc2F300w, 25.16, 23.16, 2955.0, 1.93),
    (BandId::Wfpc2F450w, 26.96, 25.00, 4520.0, 1.30),
    (BandId::AcsWfcF475w, 27.13, 25.18, 4709.0, 1.24),
    (BandId::Stis50Ccd, 27.48, 25.50, 5066.0, 1.58),
    (BandId::AcsWfcF606w, 28.05, 26.11, 5844.0, 0.97),
    (BandId::Wfpc2F606w, 28.12, 26.18, 5932.0, 0.95),
    (BandId::StisF28x50lp, 28.84, 26.91, 7025.0, 0.79),
];

#[test]
fn kaplan_2011_extrapolated_blackbody() {
    let (vega, ext) = (Vega::load(&refs()).unwrap(), Extinction::ccm89(3.1).unwrap());
    let hot = |nu: f64| blackbody_f_nu(1e6, 1e-13, nu);
    let load = |id| Passband::load(&refs(), id).unwrap();
    let st = |b: &Passband, f: &dyn Fn(f64) -> f64, a| b.magnitude(f, &ext, a, MagSystem::St, &vega).unwrap().value;
    let shift = 25.0 - st(&load(BandId::Wfpc2F450w), &hot, 0.0);
    println!("band               RXJ1856: printed computed residual | 1e6 K: printed computed residual | lam_eff printed computed | A/A_V printed computed");
    let mut worst = (0.0f64, 0.0f64);
    for (id, m, m6, l_eff, k) in KAPLAN {
        let b = load(id);
        let c = st(&b, &xray_blackbody, 0.05);
        let c6 = st(&b, &hot, 0.0) + shift;
        // vKK 2001 eq. A1 with F_lambda ~ lambda^-4: <F> = lambda_eff^-4.
        let c_a = ns_core::cgs::C * 1e8;
        let l = b.mean_f_lambda(&|nu| (c_a / nu).powi(-4) * c_a / (nu * nu), &ext, 0.0).unwrap().value.powf(-0.25);
        let a = (st(&b, &hot, 0.05) - st(&b, &hot, 0.0)) / 0.05;
        println!("{:<18} {m:>16.2} {c:>8.3} {:>+8.3} | {m6:>14.2} {c6:>8.3} {:>+8.3} | {l_eff:>14.0} {l:>8.1} | {k:>10.2} {a:>8.3}", id.name(), c - m, c6 - m6);
        worst = (worst.0.max((c - m).abs()), worst.1.max((c6 - m6).abs()));
    }
    println!("largest residuals: {:.3} mag, {:.3} mag", worst.0, worst.1);
    // WFPC2 decides R5: the four voting bands must agree to the printed rounding.
    for (id, m, ..) in KAPLAN.iter().filter(|r| r.0.name().starts_with("WFPC2")) {
        let r = st(&load(*id), &xray_blackbody, 0.05) - m;
        assert!(r.abs() <= 0.0101, "{}: residual {r}", id.name());
    }
    // Everywhere else fifteen years of recalibration separate the tables.
    assert!(worst.0 < 0.06 && worst.1 < 0.06, "{worst:?}");
}

#[test]
fn vkk_2001_table_notes() {
    // <lambda>, <A/A_V> at A_V = 0.12 for lambda^-4, and ST - Vega, from the photometry table.
    let (vega, ext) = (Vega::load(&refs()).unwrap(), Extinction::ccm89(3.1).unwrap());
    let c_a = ns_core::cgs::C * 1e8;
    let rj = |nu: f64| (c_a / nu).powi(-4) * c_a / (nu * nu);
    for (id, l0, k0, d0) in [
        (BandId::Wfpc2F170w, 1760.0, 2.648, -0.412),
        (BandId::Wfpc2F300w, 2955.0, 1.931, -0.024),
        (BandId::Wfpc2F450w, 4520.0, 1.297, -0.475),
        (BandId::Wfpc2F606w, 5933.0, 0.949, 0.316),
    ] {
        let b = Passband::load(&refs(), id).unwrap();
        let f = |a| b.mean_f_lambda(&rj, &ext, a).unwrap().value;
        let (l, k) = (f(0.0).powf(-0.25), -2.5 / 0.12 * (f(0.12) / f(0.0)).log10());
        let d = b.zero_point(MagSystem::St, &vega).value - b.zero_point(MagSystem::Vega, &vega).value;
        println!(
            "{:<12} <lambda> {l0:.0} / {l:.1} ({:+.1} A)   A/A_V {k0:.3} / {k:.3} ({:+.3})   ST-Vega {d0:+.3} / {d:+.3} ({:+.3})",
            id.name(), l - l0, k - k0, d - d0
        );
        // F170W was revised between 2001 (1760 A) and Kaplan 2011 (1769 A): 0.5 percent.
        assert!((l / l0 - 1.0).abs() < 1e-2);
        // O'Donnell's optical correction, which vKK apply and CCM89 lacks, is a few 0.01.
        assert!((k - k0).abs() < 0.03);
        // Vega's absolute calibration and the throughputs moved since 1997.
        assert!((d - d0).abs() < 0.13);
    }
}

#[test]
fn blackbody_fails_r5_by_the_published_optical_excess() {
    let h = R5Harness::load(&refs()).unwrap();
    let r = h.evaluate(&xray_blackbody, 0.05).unwrap();
    println!("{r}");
    assert_eq!(r.verdict, R5Verdict::Fail);
    for (l, want, sigma) in [(1500.0, 7.1, 0.4), (2500.0, 7.1, 0.3), (4700.0, 7.3, 0.3)] {
        let x = h.excess_at(&xray_blackbody, 0.05, l).unwrap();
        println!("excess at {l} A: expected {want} +- {sigma} (obs.rxj1856-optical-excess-*), computed {x:.3}");
        assert!((x - want).abs() < sigma);
    }
    println!("Burwitz 2003: about 7; Ho 2007: 6 to 7; grey factor computed {:.3}", r.excess_factor);
    let p = h.fit_power_law(0.05, 2500.0).unwrap();
    println!("power law {p:?}; Kaplan 4.25e-18 +- 0.07e-18, 3.94 +- 0.06, chi^2 2.6");
    assert!((p.f_ref / 4.25e-18 - 1.0).abs() < 0.03 && (p.alpha - 3.94).abs() < 0.03);
}

#[test]
fn a_model_that_matches_the_data_passes() {
    // vKK 2001's own fit: a Rayleigh-Jeans tail at A_V = 0.12.
    let h = R5Harness::load(&refs()).unwrap();
    let base = |nu: f64| blackbody_f_nu(kelvin(63.5), km_per_kpc(36.7), nu);
    let k = h.evaluate(&base, 0.12).unwrap().excess_factor;
    let r = h.evaluate(&|nu| k * base(nu), 0.12).unwrap();
    println!("{r}");
    assert!((r.excess_factor - 1.0).abs() < 1e-9);
    assert_eq!(r.verdict, R5Verdict::Pass);
    // Dimmer by 0.2 mag: beyond two sigma in F606W, so it must fail.
    assert_eq!(h.evaluate(&|nu| 0.83 * k * base(nu), 0.12).unwrap().verdict, R5Verdict::Fail);
}

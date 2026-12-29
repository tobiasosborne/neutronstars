//! Colour of light before any display enters: closed forms and an independent oracle.

use std::path::PathBuf;

use ns_display::observer::{K_CD, Observer, chromaticity, planck_over_t};
use ns_display::projector::{NODES_NM, Projector, T_MIN};
use proptest::prelude::*;

fn refs() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../refs")
}

fn check(what: &str, got: f64, want: f64, tol: f64) {
    let err = got - want;
    println!("{what}: computed {got:.10e} expected {want:.10e} error {err:+.2e} tolerance {tol:.1e}");
    assert!(err.abs() <= tol, "{what}: {got:e} vs {want:e}");
}

/// I_nu = c0 nu^-2 is flat in wavelength, so XYZ = 683 * I_lambda * area of the straight-line
/// table = trapezoid sum.
#[test]
fn flat_spectrum_is_the_trapezoid_sum() {
    let o = Observer::load(&refs()).unwrap();
    let c = ns_core::cgs::C;
    let i_lambda = 2.5; // erg/s/cm^2/cm/sr
    let xyz = o.xyz(|nu| i_lambda * c / (nu * nu));
    for k in 0..3 {
        let t = o.table();
        let sum: f64 = t.windows(2).map(|w| 0.5 * (w[0][k] + w[1][k])).sum();
        check("flat I_lambda", xyz[k], K_CD * 1e-3 * i_lambda * 1e-7 * sum, 1e-12 * xyz[k]);
    }
}

/// `colour.k-cd-luminous-efficacy`: 1 W/m^2/sr in a narrow line at 540e12 Hz is 683 cd/m^2. The
/// table puts that frequency at 555.17 nm where ybar is 1 to 1e-3.
#[test]
fn narrow_line_at_540_thz_has_683_lm_per_w() {
    let o = Observer::load(&refs()).unwrap();
    let nu0 = 540e12;
    let s = nu0 * 0.004;
    let i = |nu: f64| 1e3 * (-0.5 * ((nu - nu0) / s).powi(2)).exp() / (s * (2.0 * std::f64::consts::PI).sqrt());
    check("Y of 1 W/m^2/sr at 540 THz", o.xyz(i)[1], K_CD, 0.002 * K_CD);
}

/// Values from tests/oracle.py (scipy adaptive quadrature on the same table).
#[test]
fn planckian_locus_matches_the_oracle_up_to_infinite_temperature() {
    let o = Observer::load(&refs()).unwrap();
    let text = include_str!("oracle.txt");
    let mut n = 0;
    for line in text.lines().filter(|l| l.starts_with("planck ")) {
        let v: Vec<f64> = line.split_whitespace().skip(1).map(|s| s.parse().unwrap()).collect();
        let xyz = o.xyz(|nu| planck_over_t(nu, v[0]));
        let xy = chromaticity(xyz);
        check(&format!("x at 1/T = {:e}", v[0]), xy[0], v[1], 1e-10);
        check(&format!("y at 1/T = {:e}", v[0]), xy[1], v[2], 1e-10);
        check(&format!("Y/T at 1/T = {:e}", v[0]), xyz[1] / v[3], 1.0, 1e-10);
        n += 1;
    }
    assert_eq!(n, 6);
}

/// D65 daylight sits near the 6500 K Planckian; the locus is monotone in x and
/// ends at a finite blue point: nothing hotter gets bluer.
#[test]
fn locus_ends_at_a_finite_blue() {
    let o = Observer::load(&refs()).unwrap();
    let mut last = 1.0;
    for t in [2000.0, 3000.0, 5000.0, 6500.0, 1e4, 3e4, 1e5, 5e5, 1e7] {
        let xy = o.planck_xy(1.0 / t);
        println!("T = {t:9.0} K  x = {:.5}  y = {:.5}", xy[0], xy[1]);
        assert!(xy[0] < last);
        last = xy[0];
    }
    let end = o.planck_xy(0.0);
    let hot = o.planck_xy(1.0 / 5e5);
    println!("T = infinity  x = {:.5}  y = {:.5}", end[0], end[1]);
    assert!(end[0] < last);
    let d = (end[0] - hot[0]).hypot(end[1] - hot[1]);
    println!("distance 500 000 K to infinity in (x, y): {d:.2e}");
    // To first order the shift is linear in 1/T, so it halves from 5e5 K to 1e6 K.
    let mid = o.planck_xy(1e-6);
    let half = (end[0] - mid[0]).hypot(end[1] - mid[1]);
    println!("ratio of the shifts at 5e5 K and 1e6 K: {:.4} (2 to first order)", d / half);
    assert!((d / half - 2.0).abs() < 0.02 && d < 2e-3);
}

#[test]
fn quadrature_error_is_far_below_the_projector_error() {
    let o = Observer::load(&refs()).unwrap();
    for u in [0.0, 1e-4, 1.0 / T_MIN] {
        let f = |nu: f64| planck_over_t(nu, u);
        let (v, e) = (o.xyz(f), o.quadrature_error(f));
        for c in 0..3 {
            println!("1/T = {u:e}: component {c}: relative quadrature error {:.1e}", e[c] / v[c]);
            assert!(e[c] / v[c] < 1e-9);
        }
    }
}

#[test]
fn projector_certificate() {
    let p = Projector::standard(&refs()).unwrap();
    println!("nodes {NODES_NM:?} nm, certified relative error {:.2e} for T >= {T_MIN} K", p.certified_error());
    for c in 0..3 {
        println!("row {c}: {:?}", p.row(c));
    }
    assert!(p.certified_error() < 1.2e-4);
    // An independent grid in ln T, off the certificate's grid.
    let mut worst = 0.0f64;
    for i in 0..500 {
        let t = T_MIN * (1.0137f64).powi(i);
        let want = p.observer().xyz(|nu| ns_core::spectral::planck_nu(nu, t));
        let i_nu: Vec<f64> = p.nodes_hz().iter().map(|&n| ns_core::spectral::planck_nu(n, t)).collect();
        let got = p.xyz(&i_nu);
        for c in 0..3 {
            worst = worst.max((got[c] / want[c] - 1.0).abs());
        }
    }
    println!("worst on 500 other temperatures: {worst:.2e}");
    assert!(worst <= p.certified_error() && worst > 0.3 * p.certified_error());
}

#[test]
fn represent_carries_a_line_spectrum() {
    let p = Projector::standard(&refs()).unwrap();
    // A 10 000 K continuum with a deep broad line on the 491 nm node.
    let line = |nu: f64| {
        let l = 2.99792458e17 / nu;
        ns_core::spectral::planck_nu(nu, 1e4) * (1.0 - 0.6 * (-((l - 490.0) / 6.0).powi(2)).exp())
    };
    let want = p.observer().xyz(line);
    let naive: Vec<f64> = p.nodes_hz().iter().map(|&n| line(n)).collect();
    let bad = p.xyz(&naive)[1] / want[1] - 1.0;
    let got = p.xyz(&p.represent(line).unwrap());
    println!("Y from naive node samples is off by {bad:+.3}");
    assert!(bad.abs() > 0.05);
    for c in 0..3 {
        check("represent", got[c] / want[c], 1.0, 1e-12);
    }
}

#[test]
fn ideal_image_is_the_projector_pixel_by_pixel() {
    let p = Projector::standard(&refs()).unwrap();
    let t = [3000.0, 1e4, 7e5];
    let mut f = ns_display::SpectralFrame::new(3, 1, p.nodes_hz()).unwrap();
    for (x, t) in t.iter().enumerate() {
        for k in 0..4 {
            f.plane_mut(k)[x] = ns_core::spectral::planck_nu(p.nodes_hz()[k], *t) as f32;
        }
    }
    let out = p.image(&f).unwrap();
    for (x, t) in t.iter().enumerate() {
        let want = p.observer().xyz(|nu| ns_core::spectral::planck_nu(nu, *t));
        for c in 0..3 {
            check(&format!("{t} K, component {c}"), out.at(x, 0)[c] as f64 / want[c], 1.0, 1e-4);
        }
    }
    f.plane_mut(1)[2] = f32::INFINITY;
    assert!(p.image(&f).unwrap_err().to_string().contains("(2, 0)"));
}

/// Point sources keep flux and centroid; light that misses the frame is lost, not folded back.
#[test]
fn deposited_points_keep_flux_and_centroid() {
    let mut f = ns_display::SpectralFrame::new(8, 6, &[1e14, 2e14]).unwrap();
    f.deposit_point(3.2, 2.9, &[2e-20, 5e-21], 1e-7).unwrap();
    let p = f.plane(0);
    let sum: f64 = p.iter().map(|v| *v as f64).sum();
    check("flux", sum * 1e-7 / 2e-20, 1.0, 1e-6);
    let cx: f64 = (0..48).map(|i| p[i] as f64 * (i % 8) as f64).sum::<f64>() / sum + 0.5;
    let cy: f64 = (0..48).map(|i| p[i] as f64 * (i / 8) as f64).sum::<f64>() / sum + 0.5;
    check("x", cx, 3.2, 1e-6);
    check("y", cy, 2.9, 1e-6);
    check("second plane", f.plane(1).iter().map(|v| *v as f64).sum::<f64>() * 1e-7 / 5e-21, 1.0, 1e-6);
    let mut g = ns_display::SpectralFrame::new(8, 6, &[1e14]).unwrap();
    g.deposit_point(0.0, 0.0, &[4.0], 1.0).unwrap();
    assert_eq!((g.plane(0)[0], g.plane(0).iter().sum::<f32>()), (1.0, 1.0));
    g.deposit_point(-7.0, 90.0, &[4.0], 1.0).unwrap();
    assert_eq!(g.plane(0).iter().sum::<f32>(), 1.0);
    assert!(g.deposit_point(1.0, 1.0, &[-1.0], 1.0).is_err() && g.deposit_point(1.0, 1.0, &[1.0], 0.0).is_err());
    assert!(g.deposit_point(f64::NAN, 1.0, &[1.0], 1.0).is_err() && g.deposit_point(1.0, 1.0, &[1.0, 2.0], 1.0).is_err());
    let i: Vec<f32> = (0..24).map(|v| v as f32).collect();
    let h = ns_display::SpectralFrame::from_interleaved(4, 3, &[1e14, 2e14], &i).unwrap();
    assert_eq!((h.plane(0)[5], h.plane(1)[5]), (10.0, 11.0));
}

#[test]
fn bad_tables_are_refused() {
    let good = std::fs::read_to_string(refs().join("data/cie1931_2deg_cvrl.csv")).unwrap();
    assert!(Observer::parse(&good).is_ok());
    assert!(Observer::parse(good.trim_end().rsplit_once('\n').unwrap().0).is_err());
    assert!(Observer::parse(&good.replacen("0.000129900000", "-0.0001299", 1)).is_err());
    assert!(Observer::parse(&good.replacen("0.000129900000", "NaN", 1)).is_err());
    assert!(Observer::parse(&good.replacen("\n361,", "\n363,", 1)).is_err());
}

proptest! {
    /// Positive mixtures inherit the certificate.
    #[test]
    fn mixtures_stay_inside_the_certificate(parts in prop::collection::vec((0.0f64..1.0, 0.0f64..5e-4), 1..6)) {
        thread_local!(static P: Projector = Projector::standard(&refs()).unwrap());
        P.with(|p| {
            let f = |nu: f64| parts.iter().map(|(a, u)| (a + 1e-3) * planck_over_t(nu, *u)).sum::<f64>();
            let want = p.observer().xyz(f);
            let got = p.xyz(&p.nodes_hz().iter().map(|&n| f(n)).collect::<Vec<_>>());
            for c in 0..3 {
                assert!((got[c] / want[c] - 1.0).abs() <= p.certified_error());
            }
        });
    }
}

/// The error estimate is neither zero nor below the true error, on spectra too sharp for the rule.
#[test]
fn quadrature_error_covers_the_true_error() {
    let o = Observer::load(&refs()).unwrap();
    let table = o.table();
    for width in [0.25, 0.4, 0.7] {
        // A line at 555.3 nm, in I_nu, `width` nm wide.
        let line = |nm: f64| (-0.5 * ((nm - 555.3) / width).powi(2)).exp();
        let f = |nu: f64| line(ns_core::cgs::C / nu * 1e7);
        let (v, e) = (o.xyz(f), o.quadrature_error(f));
        let by_points = o.points().iter().fold([0.0; 3], |s, (nu, w)| std::array::from_fn(|c| s[c] + w[c] * f(*nu)));
        // Midpoint sum with 1000 steps per nm: X = 683e-3 int I_nu c/lambda^2 cmf dlambda.
        let mut truth = [0.0; 3];
        for k in 0..20_000 {
            let nm = 545.3 + (k as f64 + 0.5) * 1e-3;
            let (i, t) = ((nm - 360.0) as usize, (nm - 360.0).fract());
            let lambda = nm * 1e-7;
            let s = ns_display::observer::K_CD * 1e-3 * line(nm) * ns_core::cgs::C / lambda.powi(2) * 1e-10;
            (0..3).for_each(|c| truth[c] += s * (table[i][c] * (1.0 - t) + table[i + 1][c] * t));
        }
        for c in 0..3 {
            let real = (v[c] - truth[c]).abs();
            println!("width {width} nm, component {c}: true error {:.1e}, estimate {:.1e} of the value", real / v[c], e[c] / v[c]);
            assert!((by_points[c] / v[c] - 1.0).abs() < 1e-14);
            assert!(real <= e[c] + 1e-11 * v[c] && e[c] < 0.05 * v[c]);
        }
    }
}

#[test]
fn colours_the_planes_cannot_carry_are_refused() {
    let p = Projector::standard(&refs()).unwrap();
    // Nearly monochromatic green lies outside every positive mixture of the planes.
    let line = |nm: f64| move |nu: f64| if (ns_core::cgs::C / nu * 1e7 - nm).abs() < 2.0 { 1e-4 } else { 0.0 };
    let e = p.represent(line(515.0)).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("negative node intensities"));
    // At 800 nm the table has no zbar at all.
    let e = p.represent(line(800.0)).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("cannot carry"));
    assert_eq!(p.represent(|_| 0.0).unwrap(), vec![0.0; 4]);
}

#[test]
fn nodes_are_checked_and_rows_are_the_matrix() {
    let p = Projector::standard(&refs()).unwrap();
    let i = [1.0, 2.0, 5.0, 11.0];
    for c in 0..3 {
        let by_row: f64 = p.row(c).iter().zip(i).map(|(m, i)| m * i).sum();
        assert_eq!(p.row(c).len(), 4);
        assert!((by_row / p.xyz(&i)[c] - 1.0).abs() < 1e-15);
    }
    let good = p.nodes_hz().to_vec();
    for bad in [vec![5e14], vec![5e14; 17], vec![0.0, 5e14], vec![5e14, -5e14], vec![f64::NAN, 5e14], vec![5e14, f64::INFINITY]] {
        let e = Projector::on_nodes(p.observer().clone(), &bad).unwrap_err().to_string();
        assert!(e.contains("want 2 to 16 positive frequencies"), "{bad:?}: {e}");
    }
    Projector::on_nodes(p.observer().clone(), &good[..2]).unwrap();
}

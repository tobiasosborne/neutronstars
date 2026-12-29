//! The slow path against closed forms and an independent oracle (tests/oracle.py).
mod common;
use common::{check, kelvin, refs, xray_blackbody};
use ns_phot::extinction::ccm89_ab;
use ns_phot::fits::Table;
use ns_phot::passband::Linear;
use ns_phot::*;

const C_A: f64 = ns_core::cgs::C * 1e8;

fn no_ext() -> Extinction {
    Extinction::ccm89(3.1).unwrap()
}

#[test]
fn vega_is_zero_in_its_own_system_and_not_in_the_others() {
    let vega = Vega::load(&refs()).unwrap();
    for id in BandId::ALL {
        let b = Passband::load(&refs(), id).unwrap();
        // Vega as an external spectrum, integrated over its own table points.
        let m = b.mean_f_lambda_with_knots(&|nu| vega.f_nu(nu), &no_ext(), 0.0, vega.knots()).unwrap();
        let mag = -2.5 * m.value.log10() + b.zero_point(MagSystem::Vega, &vega).value;
        check(&format!("Vega in VEGAMAG, {}", id.name()), 0.0, mag, 1e-11);
        assert!(b.zero_point(MagSystem::St, &vega).value != b.zero_point(MagSystem::Vega, &vega).value);
    }
}

#[test]
fn flat_spectra_define_st_and_ab() {
    let vega = Vega::load(&refs()).unwrap();
    for id in [BandId::Wfpc2F170w, BandId::Wfpc2F606w, BandId::StisF28x50lp] {
        let b = Passband::load(&refs(), id).unwrap();
        // F_lambda = 1e-18 erg/s/cm^2/A: STMAG = 45 - 21.1.
        let st = b.magnitude(&|nu| 1e-18 * C_A / (nu * nu), &no_ext(), 0.0, MagSystem::St, &vega).unwrap();
        check(&format!("flat F_lambda, {}", id.name()), 23.9, st.value, 1e-12);
        // F_nu = 1e-28 erg/s/cm^2/Hz = 1e-31 W/m^2/Hz: ABMAG = 77.5 - 56.10.
        let ab = b.magnitude(&|_| 1e-28, &no_ext(), 0.0, MagSystem::Ab, &vega).unwrap();
        check(&format!("flat F_nu, {}", id.name()), 21.4, ab.value, 1e-12);
    }
}

#[test]
fn triangle_band_has_a_closed_form() {
    // T rises linearly from 0 at 4000 A to 1 at 5000 A and falls to 0 at 6500 A.
    let tri = Linear::new(vec![4000.0, 5000.0, 6500.0], vec![0.0, 1.0, 0.0], "triangle").unwrap();
    let b = Passband::from_parts(BandId::Wfpc2F606w, vec![tri]).unwrap();
    // int T lambda^n dlambda = sum over the two sides of the exact antiderivatives.
    let side = |n: i32, a: f64, c: f64, l: f64| {
        let p = |k: i32, x: f64| if k == -1 { x.ln() } else { x.powi(k + 1) / (k + 1) as f64 };
        let q = |x: f64| (p(n + 1, x) - a * p(n, x)) / (c - a);
        (q(c) - q(l)).abs()
    };
    let mom = |n: i32| side(n, 4000.0, 5000.0, 4000.0) + side(n, 6500.0, 5000.0, 6500.0);
    let rel = (b.norm().value / mom(1) - 1.0).abs();
    println!("int T lambda: expected {:.12e}, computed {:.12e}, relative error {rel:.1e}, tolerance 1e-13", mom(1), b.norm().value);
    assert!(rel < 1e-13);
    check("pivot of the triangle", (mom(1) / mom(-1)).sqrt(), b.pivot(), 1e-8);
    // F_lambda = lambda^-4: mean = int T lambda^-3 / int T lambda.
    let m = b.mean_f_lambda(&|nu| (C_A / nu).powi(-4) * C_A / (nu * nu), &no_ext(), 0.0).unwrap();
    let want = mom(-3) / mom(1);
    println!("lambda^-4: expected {want:e}, computed {:e}, bound {:e}", m.value, m.error);
    // The closed form itself loses digits by cancellation, hence 1e-10.
    assert!((m.value / want - 1.0).abs() < 1e-10);
}

#[test]
fn matches_the_independent_oracle() {
    // Tolerance: the 0.02 A trapezoid rule of the oracle, steps in the tables included.
    let vega = Vega::load(&refs()).unwrap();
    for line in include_str!("oracle.txt").lines() {
        let f: Vec<&str> = line.split('|').collect();
        let id = *BandId::ALL.iter().find(|b| b.name() == f[0]).unwrap();
        let v: Vec<f64> = f[1..].iter().map(|x| x.parse().unwrap()).collect();
        let b = Passband::load(&refs(), id).unwrap();
        let mag = |s| b.magnitude(&xray_blackbody, &no_ext(), 0.12, s, &vega).unwrap().value;
        check(&format!("{} ST, A_V = 0.12", f[0]), v[0], mag(MagSystem::St), 1e-5);
        check(&format!("{} Vega, A_V = 0.12", f[0]), v[1], mag(MagSystem::Vega), 1e-4);
        check(&format!("{} pivot", f[0]), v[2], b.pivot(), 1e-2);
    }
}

#[test]
fn ccm89_reproduces_its_own_table_3() {
    // refs/cardelli_1989_extinction.txt, Table 3: filter, x, a, b, A/A_V at R_V = 3.1.
    let t = [
        ("U", 2.78, 0.9530, 1.9090, 1.569),
        // Printed as x = 2.27, but a and b both match the printed polynomial at 2.29 to four
        // digits and miss it at 2.27 by 0.0018 and 0.05: a misprint of the source.
        ("B", 2.29, 0.9982, 1.0495, 1.337),
        ("V", 1.82, 1.0000, 0.0000, 1.000),
        ("R", 1.43, 0.8686, -0.3660, 0.751),
        ("I", 1.11, 0.6800, -0.6239, 0.479),
        ("J", 0.80, 0.4008, -0.3679, 0.282),
        ("H", 0.63, 0.2693, -0.2473, 0.190),
        ("K", 0.46, 0.1615, -0.1483, 0.114),
        ("L", 0.29, 0.0800, -0.0734, 0.056),
    ];
    for (f, x, a, b, k) in t {
        if x < 0.3 {
            assert!(ccm89_ab(x).is_err(), "L at x = {x} is outside the printed domain");
            continue;
        }
        // Tolerance: x is printed to two decimals, a and b to four, A/A_V to three.
        let (ca, cb) = ccm89_ab(x).unwrap();
        let (da, db) = [x - 0.005, x + 0.005]
            .map(|x| ccm89_ab(x).unwrap())
            .iter()
            .fold((0.0f64, 0.0f64), |s, v| (s.0.max((v.0 - ca).abs()), s.1.max((v.1 - cb).abs())));
        check(&format!("a({f})"), a, ca, da + 5e-5);
        check(&format!("b({f})"), b, cb, db + 5e-5);
        check(&format!("A/A_V({f})"), k, no_ext().a_lambda_over_a_v(1e4 / x).unwrap(), da + db / 3.1 + 5e-4);
    }
    // Table 2, far-UV end: x = 8.00, a = -1.0705 (the polynomial prints -1.073), b = 13.670.
    let (a, b) = ccm89_ab(8.0 + 1e-12).unwrap();
    check("a(8+)", -1.0705, a, 3e-3);
    check("b(8+)", 13.670, b, 1e-9);
}

#[test]
fn ccm89_joins_its_segments() {
    // Size of the printed law's own steps at the joints; a wrong coefficient breaks them.
    for (x, tol) in [(1.1, 2e-3), (3.3, 2e-2), (5.9, 1e-9), (8.0, 1e-2)] {
        let k = |x: f64| no_ext().a_lambda_over_a_v(1e4 / x).unwrap();
        check(&format!("A/A_V across x = {x}"), k(x - 1e-10), k(x + 1e-10), tol);
    }
}

/// The far-UV branch against the lines of the paper itself (refs/cardelli_1989_extinction.txt, eqs. 5a, 5b).
/// The scan drops an exponent of 5b; the powers are 0, 1, 2, 3 in order.
#[test]
fn far_uv_branch_matches_the_printed_lines() {
    let text = std::fs::read_to_string(refs().join("cardelli_1989_extinction.txt")).unwrap();
    for quote in ["a(x) = -1.073 - 0.628(x - 8) + 0.137(x - 8)2", "- 0.070(x - 8)3 ;", "b(x) = 13.670 + 4.257(x - 8) - 0.420(x - 8)", "+ 0.374(x - 8)3"] {
        assert!(text.contains(quote), "{quote}");
    }
    for (x, a, b) in [
        (9.0, -1.073 - 0.628 + 0.137 - 0.070, 13.670 + 4.257 - 0.420 + 0.374),
        (10.0, -1.073 - 2.0 * 0.628 + 4.0 * 0.137 - 8.0 * 0.070, 13.670 + 2.0 * 4.257 - 4.0 * 0.420 + 8.0 * 0.374),
    ] {
        let got = ns_phot::extinction::ccm89_ab(x).unwrap();
        check(&format!("a({x})"), a, got.0, 1e-12);
        check(&format!("b({x})"), b, got.1, 1e-12);
    }
    assert_eq!(Extinction::ccm89(4.2).unwrap().r_v(), 4.2);
}

#[test]
fn extinction_dims_and_reddens() {
    let v = Vega::load(&refs()).unwrap();
    let b = Passband::load(&refs(), BandId::Wfpc2F606w).unwrap();
    let m = |a| b.magnitude(&xray_blackbody, &no_ext(), a, MagSystem::St, &v).unwrap().value;
    // truth/analysis/extinction_own_route.md: "approximately 0.0665 mag in WFPC2/F606W".
    check("F606W, A_V 0.05 -> 0.12", 0.0665, m(0.12) - m(0.05), 5e-4);
}

#[test]
fn fits_reader_rejects_damage() {
    let bytes = std::fs::read(refs().join("data/hst/wfpc2_f606w_006_syn.fits")).unwrap();
    assert!(Table::parse(&bytes, "whole").is_ok());
    for cut in [0, 100, 2880, 5760, bytes.len() / 2] {
        let e = Table::parse(&bytes[..cut], "cut").unwrap_err();
        println!("{cut} bytes: {e}");
    }
    let mut b = bytes.clone();
    b[0] = b'X';
    assert!(Table::parse(&b, "bad magic").is_err());
}

#[test]
fn bad_arguments_are_errors_with_the_value() {
    let v = Vega::load(&refs()).unwrap();
    let b = Passband::load(&refs(), BandId::Wfpc2F606w).unwrap();
    let e = b.magnitude(&|_| f64::NAN, &no_ext(), 0.0, MagSystem::St, &v).unwrap_err().to_string();
    assert!(e.contains("NaN"), "{e}");
    let e = b.mean_f_lambda(&|_| -1.0, &no_ext(), 0.0).unwrap_err().to_string();
    assert!(e.contains("-1e0"), "{e}");
    assert!(b.mean_f_lambda(&|_| 1.0, &no_ext(), -0.1).unwrap_err().to_string().contains("-0.1"));
    assert!(b.magnitude(&|_| 0.0, &no_ext(), 0.0, MagSystem::St, &v).is_err());
    assert!(Extinction::ccm89(1.0).is_err());
    let _ = kelvin(1.0);
}

#[test]
fn tables_are_linear_between_rows_and_zero_outside() {
    let t = Linear::new(vec![4000.0, 5000.0, 6500.0], vec![0.2, 1.0, 0.4], "table").unwrap();
    for (x, want) in [(3999.9, 0.0), (4000.0, 0.2), (4250.0, 0.4), (4500.0, 0.6), (5000.0, 1.0), (5500.0, 0.8), (6250.0, 0.5), (6500.0, 0.4), (6500.1, 0.0)] {
        check(&format!("table at {x} A"), want, t.at(x), 1e-15);
    }
}

/// The support of a band leaves out the zeros around a table, except the row next to the light.
#[test]
fn support_ends_at_the_last_zero() {
    let x: Vec<f64> = (0..8).map(|i| 4000.0 + 100.0 * i as f64).collect();
    let band = |y: Vec<f64>, other: Vec<f64>| {
        let parts = vec![Linear::new(x.clone(), y, "a").unwrap(), Linear::new(x.clone(), other, "b").unwrap()];
        Passband::from_parts(BandId::Wfpc2F606w, parts)
    };
    let full = vec![1.0; 8];
    let inner = vec![0.0, 0.0, 0.0, 0.5, 0.7, 0.0, 0.0, 0.0];
    assert_eq!(band(inner.clone(), full.clone()).unwrap().support(), (4200.0, 4500.0));
    assert_eq!(band(full.clone(), inner).unwrap().support(), (4200.0, 4500.0));
    assert_eq!(band(full.clone(), full.clone()).unwrap().support(), (4000.0, 4700.0));
    // Two tables without common light.
    let e = band(vec![1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 1.0]).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("do not overlap"));
}

/// A spectrum with the noise of f32 cannot meet the tolerance by bisection. It must still come back
/// soon, with a bound that covers its error and is no larger than the noise explains.
#[test]
fn noisy_spectra_end_with_an_honest_bound() {
    let vega = Vega::load(&refs()).unwrap();
    let start = std::time::Instant::now();
    for id in [BandId::Wfpc2F606w, BandId::StisF28x50lp] {
        let b = Passband::load(&refs(), id).unwrap();
        let mag = |f: &dyn Fn(f64) -> f64| b.magnitude(f, &no_ext(), 0.05, MagSystem::St, &vega).unwrap();
        let smooth = mag(&xray_blackbody);
        let noisy = mag(&|nu| (xray_blackbody(nu) * 1e30) as f32 as f64 * 1e-30);
        let shift = (noisy.value - smooth.value).abs();
        println!("{}: f32 noise moves the magnitude by {shift:.1e}, bound {:.1e}, {:.1} s", id.name(), noisy.error, start.elapsed().as_secs_f64());
        assert!(shift <= noisy.error + smooth.error && noisy.error < 1e-6);
    }
    assert!(start.elapsed().as_secs() < 20, "took {:?}", start.elapsed());
}

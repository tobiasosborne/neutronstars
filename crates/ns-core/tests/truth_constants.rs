//! Every constant against its `truth/entries/const*.toml` row, parsed at test
//! time: the oracle is the printed CODATA/IAU digits, never a second typing.
use ns_core::{cgs, si, spectral};

struct Row {
    value: f64,
    /// Half-width the comparison may use: printed uncertainty, or one unit in
    /// the last printed digit for truncated exact quantities, or 0.
    tol: f64,
}

/// "6.674 30 × 10^-11" with "(15)" -> (value, tolerance).
fn parse(value: &str, unc: &str) -> Row {
    // Decimal powers printed plainly ("1e-7") are exact.
    if let Ok(value) = value.parse::<f64>() {
        return Row { value, tol: 0.0 };
    }
    let v = value.replace(" x ", " × ");
    let (mant, exp) = match v.split_once('×') {
        Some((m, e)) => (m.to_string(), e.trim().strip_prefix("10^").expect("10^").parse::<i32>().unwrap()),
        None => (v.clone(), 0),
    };
    let truncated = mant.contains('…');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit() || *c == '.').collect();
    let decimals = digits.split_once('.').map_or(0, |(_, d)| d.len() as i32);
    let value: f64 = format!("{digits}e{exp}").parse().unwrap();
    let ulp: f64 = format!("1e{}", exp - decimals).parse().unwrap();
    let tol = if let Some(u) = unc.strip_prefix('(') {
        u.trim_end_matches(')').parse::<f64>().unwrap() * ulp
    } else if truncated {
        ulp
    } else {
        0.0
    };
    Row { value, tol }
}

fn truth(id: &str) -> Row {
    for f in ["const.toml", "const_iau.toml"] {
        let p = format!("{}/../../truth/entries/{f}", env!("CARGO_MANIFEST_DIR"));
        let t: toml::Table = std::fs::read_to_string(&p).unwrap().parse().unwrap();
        for e in t["entry"].as_array().unwrap() {
            if e["id"].as_str() == Some(id) {
                return parse(e["value"].as_str().unwrap(), e["uncertainty"].as_str().unwrap());
            }
        }
    }
    panic!("no truth entry {id}");
}

/// Compare a code value (converted to the source's SI unit) with its entry.
/// `extra` is a relative allowance for rounding and must be justified.
fn check(id: &str, code_si: f64, extra: f64) {
    let r = truth(id);
    let tol = r.tol + extra * r.value.abs();
    let err = code_si - r.value;
    println!("{id:36} expected {:.15e} (truth/ entry)  computed {code_si:.15e}  err {err:+.2e}  tol {tol:.2e}", r.value);
    assert!(err.abs() <= tol, "{id}: {code_si:e} vs {:e}, err {err:e} > tol {tol:e}", r.value);
}

const EPS: f64 = 4.0 * f64::EPSILON;

#[test]
fn typed_si_values_are_the_printed_digits() {
    check("const.speed-of-light", si::C, 0.0);
    check("const.newtonian-gravitation", si::G, 0.0);
    check("const.planck", si::H, 0.0);
    check("const.elementary-charge", si::E, 0.0);
    check("const.boltzmann", si::K_B, 0.0);
    check("const.electron-mass", si::M_E, 0.0);
    check("const.proton-mass", si::M_P, 0.0);
    check("const.atomic-mass-constant", si::M_U, 0.0);
    check("const.unified-atomic-mass-unit", si::M_U, 0.0);
    check("const.fine-structure", si::ALPHA_F, 0.0);
    check("const.vacuum-permeability", si::MU_0, 0.0);
    check("const.vacuum-permittivity", si::EPSILON_0, 0.0);
    check("const.au", si::AU, 0.0);
    check("const.gm-sun-nominal", si::GM_SUN_N, 0.0);
}

/// The measured rows must be typed exactly, not merely inside their error bar.
#[test]
fn typed_measured_values_have_no_transcription_error() {
    for (id, v) in [
        ("const.newtonian-gravitation", si::G),
        ("const.electron-mass", si::M_E),
        ("const.proton-mass", si::M_P),
        ("const.atomic-mass-constant", si::M_U),
        ("const.fine-structure", si::ALPHA_F),
        ("const.vacuum-permeability", si::MU_0),
        ("const.vacuum-permittivity", si::EPSILON_0),
    ] {
        assert_eq!(v, truth(id).value, "{id}");
    }
}

/// CGS values derived by formula, taken back to SI with the powers of ten in
/// truth/NOTATION_DECISIONS.md and compared with the printed derived rows.
#[test]
fn derived_values_reproduce_the_printed_rows() {
    check("const.speed-of-light", cgs::C / 1e2, EPS);
    check("const.newtonian-gravitation", cgs::G / 1e3, EPS);
    check("const.planck", cgs::H / 1e7, EPS);
    check("const.hbar", cgs::HBAR / 1e7, EPS);
    check("const.boltzmann", cgs::K_B / 1e7, EPS);
    check("const.electron-volt", cgs::EV / 1e7, EPS);
    check("const.electron-mass", cgs::M_E / 1e3, EPS);
    check("const.proton-mass", cgs::M_P / 1e3, EPS);
    check("const.atomic-mass-constant", cgs::M_U / 1e3, EPS);
    check("const.electron-mass-energy-mev", cgs::ME_C2 / cgs::EV / 1e6, EPS);
    check("const.proton-electron-mass-ratio", cgs::M_P / cgs::M_E, EPS);
    check("const.stefan-boltzmann", cgs::SIGMA_SB / 1e3, EPS);
    check("const.first-radiation-constant", cgs::C_1 / 1e11, EPS);
    check("const.second-radiation-constant", cgs::C_2 / 1e2, EPS);
    check("const.classical-electron-radius", cgs::R_E / 1e2, EPS);
    check("const.thomson-cross-section", cgs::SIGMA_T / 1e4, EPS);
    check("const.bohr-radius", cgs::A_0 / 1e2, EPS);
    // m_e, alpha and R_Ry are correlated in the CODATA adjustment: recomputing
    // R_Ry from printed m_e and alpha carries u_r(m_e) = 3.0e-10 and
    // 2 u_r(alpha) = 3.0e-10, far above the printed u_r(R_Ry) = 1.9e-12.
    let ry = 6.0e-10;
    check("const.rydberg-constant", cgs::R_RY * 1e2, ry);
    check("const.rydberg-frequency", cgs::R_RY * cgs::C, ry);
    check("const.rydberg-energy-joule", cgs::RY / 1e7, ry);
    check("const.rydberg-energy-ev", cgs::RY / cgs::EV, ry);
    check("const.hartree-energy", cgs::E_H / 1e7, ry);
    check("const.bohr-magneton", cgs::MU_B / 1e3, 1e-9);
    check("const.gm-sun-nominal", cgs::GM_SUN_N / 1e6, EPS);
    check("const.gm-sun-nominal-cgs", cgs::GM_SUN_N, EPS);
    check("const.erg-joule", 1.0 / 1e7, EPS);
    check("const.gauss-tesla", 1.0 / cgs::GAUSS_PER_TESLA, EPS);
}

#[test]
fn iau_lengths_and_mass() {
    // const.parsec prints 3.085 677 581 491 ... x 10^16 m for 648000/pi au.
    let (exp, got) = (3.085_677_581_491e16, cgs::PC / 1e2);
    println!("const.parsec expected {exp:e} (truncated print) computed {got:.15e} err {:+.1e} tol 1e4 m", got - exp);
    assert!((got - exp).abs() <= 1e4);
    let (exp, got) = (1.988410e33, cgs::M_SUN_N);
    println!("const.m-sun-nominal-cgs expected {exp:e} computed {got:.7e} err {:+.1e} tol 5e27", got - exp);
    assert!((got - exp).abs() <= 5e27);
}

/// NOTATION_DECISIONS.md: e[esu] = sqrt(alpha hbar c) = 4.803204713885e-10 and
/// the SI bridge 10 c e_SI = 4.803204712570e-10, a relative gap of 2.74e-10.
#[test]
fn gaussian_charge_and_its_si_bridge() {
    println!("e_esu expected 4.803204713885e-10 (40-digit) computed {:.13e}", cgs::E_ESU);
    assert!((cgs::E_ESU - 4.803204713885e-10).abs() < 1e-22);
    let bridge = 10.0 * si::C * si::E;
    let gap = cgs::E_ESU / bridge - 1.0;
    println!("bridge 10 c e_SI expected 4.803204712570e-10 computed {bridge:.13e}; gap expected 2.74e-10 computed {gap:.3e} tol 1e-12");
    assert!((bridge - 4.803204712570e-10).abs() < 1e-22);
    assert!((gap - 2.74e-10).abs() < 1e-12);
}

/// Closure of sigma_SB: the integral of pi B_nu dnu = sigma_SB T^4.
/// Trapezium in ln x is spectrally accurate for this integrand.
#[test]
fn planck_function_integrates_to_stefan_boltzmann() {
    for t in [2.7, 5.0e3, 4.34e5, 7.0e6] {
        let n = 4000;
        let (lo, hi) = (-30.0_f64, 5.7_f64);
        let h = (hi - lo) / n as f64;
        let mut s = 0.0;
        for i in 0..=n {
            let nu = (lo + h * i as f64).exp() * cgs::K_B * t / cgs::H;
            s += spectral::planck_nu(nu, t) * nu;
        }
        let got = std::f64::consts::PI * s * h;
        let exp = cgs::SIGMA_SB * t.powi(4);
        let e = got / exp - 1.0;
        println!("T={t:e}: pi int B dnu expected {exp:.12e} computed {got:.12e} rel err {e:+.1e} tol 1e-12");
        assert!(e.abs() < 1e-12);
    }
}

#[test]
fn planck_function_limits() {
    // Rayleigh-Jeans: B = 2 nu^2 k T/c^2 (1 - x/2 + x^2/12 ...). Wien far tail.
    let (nu, t) = (1.0e9, 1.0e6);
    let x = cgs::H * nu / (cgs::K_B * t);
    let rj = 2.0 * nu * nu * cgs::K_B * t / (cgs::C * cgs::C) * (1.0 - x / 2.0 + x * x / 12.0);
    let e = spectral::planck_nu(nu, t) / rj - 1.0;
    println!("RJ x={x:e}: rel err {e:+.1e} tol 1e-15");
    assert!(e.abs() < 1e-15);
    // Beyond x ~ 745 the physical value underflows f64: exactly 0, finite, no NaN.
    assert_eq!(spectral::planck_nu(1e20, 1e4), 0.0);
}

#[test]
fn spectral_jacobians() {
    // Flat I_nu = 1 at 500 nm: I_lambda per cm = c/lambda^2.
    let lam = 5.0e-5;
    let nu = spectral::nu_from_lambda_cm(lam);
    assert!((spectral::lambda_cm_from_nu(nu) / lam - 1.0).abs() < 1e-15);
    let il = spectral::i_lambda_from_i_nu(1.0, nu);
    let exp = 2.997_924_58e10 / 2.5e-9;
    println!("I_lambda expected {exp:e} computed {il:e}");
    assert!((il / exp - 1.0).abs() < 1e-14);
    assert!((spectral::i_nu_from_i_lambda(il, nu) - 1.0).abs() < 1e-15);
    // 1 keV: nu = 1.602176634e-9 / 6.62607015e-27 = 2.417989242e17 Hz (SI, exact ratio).
    let nk = spectral::nu_from_kev(1.0);
    println!("nu(1 keV) expected 2.4179892420849e17 computed {nk:.13e}");
    assert!((nk / 2.417_989_242_084_9e17 - 1.0).abs() < 1e-13);
    assert!((spectral::kev_from_nu(nk) - 1.0).abs() < 1e-15);
    // Values away from 1, so that a product cannot pass for a sum.
    let n25 = spectral::nu_from_kev(2.5);
    assert!((n25 / (2.5 * 2.417_989_242_084_9e17) - 1.0).abs() < 1e-13);
    assert!((spectral::kev_from_nu(n25) - 2.5).abs() < 1e-14);
    let il3 = spectral::i_lambda_from_i_nu(3.0, nu);
    assert!((il3 / (3.0 * exp) - 1.0).abs() < 1e-14);
    assert!((spectral::i_nu_from_i_lambda(il3, nu) - 3.0).abs() < 1e-14);
    assert_eq!(spectral::jy(1.0), 1e-23);
}

#[test]
fn entry_domains_raise_with_values() {
    for f in [
        (|| spectral::planck_nu(-1.0, 1.0)) as fn() -> f64,
        || spectral::planck_nu(1.0, 0.0),
        || spectral::planck_nu(f64::NAN, 1.0),
        || spectral::planck_nu(1.0, f64::INFINITY),
        || spectral::nu_from_lambda_cm(0.0),
        || spectral::nu_from_kev(-2.0),
        || spectral::lambda_cm_from_nu(f64::NAN),
        || spectral::i_lambda_from_i_nu(f64::NAN, 1e14),
    ] {
        assert!(std::panic::catch_unwind(f).is_err());
    }
}

//! Spectral variables and the Planck function, CGS.
//!
//! Every function asserts a finite, positive domain and raises with the value.

use crate::cgs;

#[track_caller]
fn positive(name: &str, x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite(), "{name} must be finite and > 0, got {x:e}");
    x
}

/// Planck specific intensity B_nu(T) = (2 h nu^3/c^2)/(e^{h nu/kT} - 1),
/// erg s^-1 cm^-2 Hz^-1 sr^-1, for nu in Hz and T in K (`rt.planck-function-bnu`).
/// Underflows to exactly 0 far in the Wien tail.
#[track_caller]
pub fn planck_nu(nu: f64, t: f64) -> f64 {
    positive("nu [Hz]", nu);
    positive("T [K]", t);
    let x = cgs::H * nu / (cgs::K_B * t);
    2.0 * cgs::H * nu * (nu / cgs::C) * (nu / cgs::C) / x.exp_m1()
}

/// nu = c/lambda, Hz, for lambda in cm.
#[track_caller]
pub fn nu_from_lambda_cm(lambda: f64) -> f64 {
    cgs::C / positive("lambda [cm]", lambda)
}

/// lambda = c/nu, cm, for nu in Hz.
#[track_caller]
pub fn lambda_cm_from_nu(nu: f64) -> f64 {
    cgs::C / positive("nu [Hz]", nu)
}

/// Photon frequency in Hz for an energy in keV.
#[track_caller]
pub fn nu_from_kev(e_kev: f64) -> f64 {
    positive("E [keV]", e_kev) * (cgs::KEV / cgs::H)
}

/// Photon energy in keV for a frequency in Hz.
#[track_caller]
pub fn kev_from_nu(nu: f64) -> f64 {
    positive("nu [Hz]", nu) * (cgs::H / cgs::KEV)
}

/// I_lambda = I_nu c/lambda^2 = I_nu nu^2/c, per cm of wavelength.
/// Multiply by 1e-7 for per nm and by 1e-8 for per angstrom.
#[track_caller]
pub fn i_lambda_from_i_nu(i_nu: f64, nu: f64) -> f64 {
    assert!(i_nu.is_finite(), "I_nu must be finite, got {i_nu}");
    let nu = positive("nu [Hz]", nu);
    i_nu * nu * (nu / cgs::C)
}

/// I_nu from I_lambda per cm of wavelength.
#[track_caller]
pub fn i_nu_from_i_lambda(i_lambda: f64, nu: f64) -> f64 {
    assert!(i_lambda.is_finite(), "I_lambda must be finite, got {i_lambda}");
    let nu = positive("nu [Hz]", nu);
    i_lambda / (nu * (nu / cgs::C))
}

/// Flux density in jansky to erg s^-1 cm^-2 Hz^-1 (1 Jy = 1e-26 W m^-2 Hz^-1).
pub fn jy(f: f64) -> f64 {
    f * 1e-23
}

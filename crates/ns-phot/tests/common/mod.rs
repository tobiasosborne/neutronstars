#![allow(dead_code)]
use ns_phot::{blackbody_f_nu, km_per_kpc};
use std::path::PathBuf;

pub fn refs() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../refs")
}

/// kT_inf in eV to kelvin.
pub fn kelvin(ev: f64) -> f64 {
    ev * ns_core::cgs::EV / ns_core::cgs::K_B
}

/// The X-ray blackbody of obs.rxj1856-xray-kt-chandra and obs.rxj1856-xray-bb-r-over-d.
pub fn xray_blackbody(nu: f64) -> f64 {
    blackbody_f_nu(kelvin(63.5), km_per_kpc(36.7), nu)
}

/// Print one verification line and fail when it is out of tolerance.
#[track_caller]
pub fn check(what: &str, expected: f64, computed: f64, tol: f64) {
    let err = computed - expected;
    println!("{what:<46} expected {expected:>12.6}  computed {computed:>12.6}  error {err:>+9.1e}  tol {tol:.0e}");
    assert!(err.abs() <= tol, "{what}: expected {expected}, computed {computed}, error {err:e} > {tol:e}");
}

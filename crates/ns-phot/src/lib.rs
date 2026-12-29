//! The instrument between a model spectrum at Earth and a measured magnitude.
//!
//! See `API.md`. The slow path ([`Passband`]) integrates measured throughput
//! tables with a reported error bound; the fast path ([`FastPhot`]) compiles the
//! same functionals once into a small matrix for use inside a likelihood.

#![allow(clippy::chunks_exact_to_as_chunks)]

mod error;
pub mod extinction;
pub mod fast;
pub mod fits;
pub mod harness;
pub mod passband;
pub mod quad;
pub mod stats;

pub use error::{PhotError, Result};
pub use extinction::Extinction;
pub use fast::{Certificate, FastPhot, Moments, MAX_BANDS};
pub use harness::{Observation, R5Harness, R5Report, R5Verdict};
pub use passband::{BandId, MagSystem, Passband, Vega};

use ns_core::cgs;

/// A value with an absolute error bound on the numerics (not on the inputs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounded {
    pub value: f64,
    pub error: f64,
}

/// Flux density at Earth of a uniform blackbody sphere, `pi B_nu(T_inf) (R_inf/D)^2`,
/// erg s^-1 cm^-2 Hz^-1. `t_inf` in K, `r_over_d` dimensionless.
/// Truth: `rt.planck-function-bnu`, `obs.rxj1856-xray-bb-r-over-d`.
pub fn blackbody_f_nu(t_inf: f64, r_over_d: f64, nu: f64) -> f64 {
    assert!(r_over_d > 0.0 && r_over_d < 1.0, "R/D must be in (0, 1), got {r_over_d:e}");
    std::f64::consts::PI * ns_core::spectral::planck_nu(nu, t_inf) * r_over_d * r_over_d
}

/// Kaplan's normalisation unit: `R/d` in km per kpc to a pure number.
pub fn km_per_kpc(x: f64) -> f64 {
    x * 1e5 / (1e3 * cgs::PC)
}

/// Frequency (Hz) of a vacuum wavelength in angstrom.
pub fn nu_from_angstrom(lambda_a: f64) -> f64 {
    ns_core::spectral::nu_from_lambda_cm(lambda_a * 1e-8)
}

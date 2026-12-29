//! `pipeline.constant-set`: the one module of physical constants and unit
//! conversions used by every computation. See `API.md`.
//!
//! [`si`] holds the values typed from the sources, in SI as printed. [`cgs`]
//! holds what the pipeline uses, in CGS-Gaussian, derived from `si` by formula.
//! Nothing in `cgs` is a typed physical value.

pub mod cgs;
pub mod si;
pub mod spectral;

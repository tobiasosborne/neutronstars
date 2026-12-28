//! The interface to diffuse sky light.

use crate::math::V3;
use crate::optics::Provenance;
use crate::spectra::SpectralLibrary;

/// I_nu(dir, nu) = sum_c w_c(dir) S_c(nu), at infinity, in the star's rest
/// frame, erg s^-1 cm^-2 Hz^-1 sr^-1. Unpolarised.
pub trait DiffuseSky: Sync {
    fn source(&self) -> Provenance;
    fn components(&self) -> &SpectralLibrary;
    /// Weights of every component towards `dir` (unit, ICRS), averaged over a
    /// region about `width_rad` across. A weight may be negative, the sum not.
    fn weights(&self, dir: V3, width_rad: f64, out: &mut [f32]);
}

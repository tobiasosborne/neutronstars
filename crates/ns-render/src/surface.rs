//! The interface to surface physics, and the black body.

use crate::math::V3;
use crate::optics::Provenance;
use ns_core::spectral::planck_nu;

/// Radiance leaving the surface, in the static surface rest frame.
pub trait SurfaceRadiance: Sync {
    fn source(&self) -> Provenance;
    /// `n_hat`: outward normal at the surface point, `k_hat`: photon direction,
    /// both in star axes, n.k = mu in [0, 1]. Stokes (I, Q, U, V) on the basis
    /// s = n x k/|n x k| (Q > 0: E along s), p = s x k.
    fn radiance(&self, n_hat: V3, k_hat: V3, phi_rot: f64, nu: &[f64], out: &mut [[f64; 4]]);
    /// The surface temperature, if the radiance is a smooth emissivity times
    /// `B_nu(T)` of a map with sharp features. The renderer then interpolates
    /// the emissivity and evaluates the temperature for each pixel.
    fn heat(&self, _phi_rot: f64) -> Option<HeatMap<'_>> {
        None
    }
}

/// A temperature map symmetric about an axis.
pub struct HeatMap<'a> {
    /// Unit vector in star axes.
    pub axis: V3,
    /// T in K at n.axis = c. May have a cusp at c = 0, nowhere else.
    pub t: Box<dyn Fn(f64) -> f64 + Sync + 'a>,
}

/// Isotropic, unpolarised black body at one temperature
/// (`pipeline.surface-radiance`, model a; `rt.planck-function-bnu`).
pub struct BlackBody {
    pub t_k: f64,
}

impl SurfaceRadiance for BlackBody {
    fn source(&self) -> Provenance {
        Provenance::new(
            &format!("black body, uniform T = {} K, isotropic, unpolarised", self.t_k),
            &["rt.planck-function-bnu", "surface.gh83-approx-blackbody-emission"],
        )
    }
    fn radiance(&self, _n: V3, _k: V3, _phi: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        for (n, o) in nu.iter().zip(out) {
            *o = [planck_nu(*n, self.t_k), 0.0, 0.0, 0.0];
        }
    }
}

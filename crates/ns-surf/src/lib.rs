//! `ns-surf`: the neutron star RX J1856.5-3754 as an object. See `API.md`.

pub mod atmos;
pub mod condensed;
pub mod consts;
pub mod cplx;
pub mod engine;
pub mod ensemble;
pub mod fits;
pub mod infer;
pub mod ism;
pub mod joint;
pub mod kernel;
pub mod layer;
pub mod lens;
pub mod model;
pub mod partial;
pub mod quad;
pub mod star;
pub mod surfaces;
pub mod tmap;
pub mod xray;

/// Stokes radiance. Basis: s = n x k / |n x k|, p = s x k; Q > 0 along s.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stokes {
    pub i: f64,
    pub q: f64,
    pub u: f64,
    pub v: f64,
}

impl Stokes {
    pub fn unpolarised(i: f64) -> Stokes {
        Stokes { i, q: 0.0, u: 0.0, v: 0.0 }
    }
    pub fn scale(self, f: f64) -> Stokes {
        Stokes { i: self.i * f, q: self.q * f, u: self.u * f, v: self.v * f }
    }
}

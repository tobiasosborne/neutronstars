//! The star: mass through GM, radius (above gr.photon-sphere), rigid rotation.
use crate::exact::C_CGS;
use crate::vec3::*;

#[derive(Clone, Copy, Debug)]
pub struct Star {
    pub(crate) rg: f64,
    pub(crate) radius: f64,
    pub(crate) axis: V3,
    pub(crate) meridian: V3,
    pub(crate) omega: f64,
}

impl Star {
    /// `gm` in cm^3 s^-2, `radius` in cm. `r_g = 2GM/c^2` (gr.schwarzschild-radius).
    pub fn new(gm: f64, radius: f64) -> Star {
        assert!(gm > 0.0 && gm.is_finite() && radius.is_finite(), "gm = {gm}, radius = {radius}");
        let rg = 2.0 * gm / (C_CGS * C_CGS);
        assert!(radius > 1.5 * rg, "radius {radius} cm is inside the photon sphere {} cm", 1.5 * rg);
        Star { rg, radius, axis: [0.0, 0.0, 1.0], meridian: [1.0, 0.0, 0.0], omega: 0.0 }
    }
    /// Spin `omega` (rad/s of coordinate time) about `axis`; `meridian` marks
    /// body longitude 0 at `t = 0`.
    pub fn with_spin(mut self, axis: V3, meridian: V3, omega: f64) -> Star {
        self.axis = unit(axis, "spin axis");
        self.meridian = unit_orthogonal(meridian, self.axis, "meridian");
        let beta = omega.abs() * self.radius / C_CGS * self.one_plus_z();
        assert!(beta < 1.0, "surface speed {beta} c at the equator");
        self.omega = omega;
        self
    }
    /// Unit spin axis in W.
    pub fn axis(&self) -> V3 {
        self.axis
    }
    pub fn omega(&self) -> f64 {
        self.omega
    }
    pub fn r_g(&self) -> f64 {
        self.rg
    }
    pub fn radius(&self) -> f64 {
        self.radius
    }
    pub fn compactness(&self) -> f64 {
        self.rg / self.radius
    }
    /// `(1 - r_g/R)^(-1/2)` (gr.frequency-redshift).
    pub fn one_plus_z(&self) -> f64 {
        1.0 / (1.0 - self.compactness()).sqrt()
    }
    /// Largest impact parameter of the surface (gr.impact-parameter-max).
    pub fn b_max(&self) -> f64 {
        self.radius * self.one_plus_z()
    }
    /// Swept angle of the grazing ray to infinity (gr.max-deflection-integral).
    pub fn psi_max(&self) -> f64 {
        crate::exact::deflection(self.rg, self.radius, std::f64::consts::FRAC_PI_2, f64::INFINITY)
    }
}

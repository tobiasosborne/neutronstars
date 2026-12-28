//! The stated camera.

use std::f64::consts::PI;

use ns_core::cgs;

use crate::error::{Result, domain};

/// Every number that turns a scene into light on a sensor. All of them are choices
/// and all of them go into the manifest of a frame.
#[derive(Clone, Debug, PartialEq)]
pub struct Camera {
    /// Diameter of the circular aperture, cm.
    pub aperture_cm: f64,
    pub focal_cm: f64,
    /// Pixel pitch, cm.
    pub pixel_cm: f64,
    pub exposure_s: f64,
    /// Root-mean-square optical path error of the scattering surfaces, cm.
    pub roughness_cm: f64,
    /// Correlation length of that error across the aperture, cm.
    pub correlation_cm: f64,
    /// Sensor: electrons per photon at the peak of the luminous response.
    pub quantum_efficiency: f64,
    /// Electrons a pixel holds.
    pub full_well: f64,
}

impl Camera {
    /// A 35 mm-equivalent f/2.8 lens on a sensor 3.6 cm wide.
    ///
    /// The path error of 14 nm scatters 2.5 % of the light at 550 nm over a halo whose
    /// scale is `lambda/(2 pi 20 um)` = 0.25 degrees: a clean, uncontaminated lens.
    pub fn standard(width: usize) -> Self {
        assert!(width > 0, "zero width");
        Camera {
            aperture_cm: 1.25,
            focal_cm: 3.5,
            pixel_cm: 3.6 / width as f64,
            exposure_s: 1.0 / 50.0,
            roughness_cm: 1.4e-6,
            correlation_cm: 2.0e-3,
            quantum_efficiency: 0.6,
            full_well: 5.0e4,
        }
    }

    pub fn check(&self) -> Result<()> {
        for (n, v) in [
            ("aperture_cm", self.aperture_cm),
            ("focal_cm", self.focal_cm),
            ("pixel_cm", self.pixel_cm),
            ("exposure_s", self.exposure_s),
            ("correlation_cm", self.correlation_cm),
            ("quantum_efficiency", self.quantum_efficiency),
            ("full_well", self.full_well),
        ] {
            if !(v > 0.0 && v.is_finite()) {
                return domain(format!("camera {n} = {v} must be finite and > 0"));
            }
        }
        if !(self.roughness_cm >= 0.0 && self.roughness_cm.is_finite()) {
            return domain(format!("camera roughness_cm = {} must be finite and >= 0", self.roughness_cm));
        }
        if self.correlation_cm > 0.05 * self.aperture_cm {
            return domain(format!(
                "correlation length {} cm is not small against the aperture {} cm; the scattering expansion fails",
                self.correlation_cm, self.aperture_cm
            ));
        }
        Ok(())
    }

    /// Angle of one pixel at the frame centre, rad.
    pub fn pixel_rad(&self) -> f64 {
        self.pixel_cm / self.focal_cm
    }

    /// `f / D`.
    pub fn f_number(&self) -> f64 {
        self.focal_cm / self.aperture_cm
    }

    /// Luminous exposure of the sensor, lux s, for luminance `y` in cd m^-2:
    /// `H = (pi/4) y t / N^2` on axis (`colour.focal-plane-exposure`).
    pub fn lux_seconds(&self, y: f64) -> f64 {
        0.25 * PI * y * self.exposure_s / self.f_number().powi(2)
    }

    /// Electrons in one pixel for luminance `y`, for a sensor whose spectral response is
    /// the observer's `ybar`, counting photons at 540e12 Hz. Linear, without a clamp: compare with
    /// `full_well` to see how many stacked exposures the frame stands for.
    pub fn electrons(&self, y: f64) -> f64 {
        // lux s -> J m^-2 -> erg cm^-2 -> photons -> electrons
        let erg_cm2 = self.lux_seconds(y) / crate::observer::K_CD * 1e3;
        erg_cm2 * self.pixel_cm * self.pixel_cm / (cgs::H * 540e12) * self.quantum_efficiency
    }
}

//! The interface between the renderer and general relativity.

use crate::math::V3;
use serde::{Deserialize, Serialize};

/// Who supplied an ingredient and which `truth/` entries it rests on.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct Provenance {
    /// Printable name. Mocks contain the word `MOCK`.
    pub label: String,
    /// `truth/` entry ids of the equations used.
    pub truth: Vec<String>,
    /// (path, sha256) of every data file read.
    pub data: Vec<(String, String)>,
}

impl Provenance {
    pub fn new(label: &str, truth: &[&str]) -> Self {
        Provenance { label: label.into(), truth: truth.iter().map(|s| s.to_string()).collect(), data: vec![] }
    }
    pub fn is_mock(&self) -> bool {
        self.label.contains("MOCK")
    }
}

/// The camera at one proper time. Vectors are components on ICRS axes; spatial
/// vectors at the camera refer to the local static orthonormal frame, whose
/// legs are identified with the ICRS axes through spherical symmetry.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CameraEvent {
    pub tau_s: f64,
    pub t_s: f64,
    pub r_cm: f64,
    pub phi_rad: f64,
    /// Unit vector from the star's centre to the camera.
    pub r_hat: V3,
    /// Unit normal of the orbit, along +L.
    pub orbit_normal: V3,
    /// Velocity / c relative to the local static observer.
    pub beta: V3,
    /// sqrt(1 - r_g/r).
    pub lapse: f64,
    /// Rows: a parallel-transported spatial triad, as components on the static
    /// legs boosted to the camera. The identity at tau = 0.
    pub gyro: [V3; 3],
}

/// Exact Schwarzschild optics (`pipeline.camera-worldline`,
/// `pipeline.null-geodesic-trace`).
pub trait Optics: Sync {
    fn source(&self) -> Provenance;
    fn star_radius_cm(&self) -> f64;
    fn r_g_cm(&self) -> f64;
    fn tau_range_s(&self) -> (f64, f64);
    fn event(&self, tau_s: f64) -> CameraEvent;
    fn lens(&self, r_cam_cm: f64) -> Box<dyn RadialLens + '_>;
}

/// The lens map at one camera radius. Angles are measured in the local static
/// frame from the direction to the star's centre.
pub trait RadialLens: Sync {
    fn theta_limb(&self) -> f64;
    /// Signed asymptotic angle of the ray seen at `theta` in [theta_limb, pi].
    fn sky_angle(&self, theta: f64) -> f64;
    /// Swept angle from the sub-camera point to the surface point seen at
    /// `theta` in [0, theta_limb].
    fn swept_angle(&self, theta: f64) -> f64;
}

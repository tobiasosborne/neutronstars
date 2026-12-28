#![allow(dead_code)]
//! Shared scene builders. Everything here is a labelled mock.
use ns_render::disc::{DiscGrid, StarPose};
use ns_render::math::*;
use ns_render::mock::*;
use ns_render::surface::BlackBody;
use ns_render::*;

pub const NU8: [f64; 8] = [3.7e14, 4.2e14, 4.7e14, 5.2e14, 5.8e14, 6.4e14, 7.2e14, 8.0e14];
pub const LIB_RANGE: (f64, f64) = (1.0e14, 3.0e15);
pub const POSE: StarPose = StarPose { axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], phi_rot: 0.0 };

/// Straight-line optics at distance r (cm) with speed beta, at tau = 0.
pub fn flat(r: f64, beta: f64) -> FlatOptics {
    FlatOptics { star_radius_cm: 1.2e6, r_peri_cm: r, beta, peri: unit([0.3, -0.5, 0.8]), normal: unit(cross([0.3, -0.5, 0.8], [0.2, 0.9, 0.1])), tau_end_s: 1.0 }
}

pub fn scene<'a>(o: &'a dyn Optics, s: &'a dyn SurfaceRadiance, stars: Option<&'a PointCatalogue>, diffuse: Option<&'a dyn DiffuseSky>) -> Scene<'a> {
    Scene { optics: o, surface: s, stars, diffuse, pose: POSE, disc_grid: DiscGrid::default(), lod_px: 0.0 }
}

pub fn cam(w: usize, h: usize, hfov_deg: f64) -> Camera {
    Camera::with_hfov(w, h, hfov_deg.to_radians(), Projection::Pinhole, Pointing::Track)
}

pub fn bb() -> BlackBody {
    BlackBody { t_k: 4.3e5 }
}

/// Curved toy optics: the flat worldline with a weak-field-shaped lens.
pub struct ToyOptics {
    pub flat: FlatOptics,
    pub rg_over_r: f64,
    pub r_g: f64,
}
impl Optics for ToyOptics {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK toy lens", &[])
    }
    fn star_radius_cm(&self) -> f64 {
        self.flat.star_radius_cm
    }
    fn r_g_cm(&self) -> f64 {
        self.r_g
    }
    fn tau_range_s(&self) -> (f64, f64) {
        self.flat.tau_range_s()
    }
    fn event(&self, tau: f64) -> CameraEvent {
        let mut e = self.flat.event(tau);
        e.lapse = (1.0 - self.r_g / e.r_cm).sqrt();
        e
    }
    fn lens(&self, r: f64) -> Box<dyn RadialLens + '_> {
        Box::new(ToyLens { theta_limb: (self.flat.star_radius_cm / r).asin() * 1.15, rg_over_r: self.rg_over_r })
    }
}

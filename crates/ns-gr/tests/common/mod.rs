//! Shared by the integration tests: a small generator and the test scenes.
#![allow(dead_code)]
use ns_gr::{camera::*, orbit::*, star::Star, vec3::*};

pub struct Rng(pub u64);
impl Rng {
    pub fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.u()
    }
    /// Uniform on the sphere.
    pub fn direction(&mut self) -> V3 {
        let (z, p) = (self.range(-1.0, 1.0), self.range(0.0, std::f64::consts::TAU));
        let s = (1.0 - z * z).sqrt();
        [s * p.cos(), s * p.sin(), z]
    }
}

pub const GM_SUN: f64 = 1.3271244e26; // const.gm-sun-nominal-cgs

pub fn scenes() -> Vec<(&'static str, Star, Camera)> {
    let ax = [0.3, 0.2, 1.0];
    let mut v = vec![];
    let rx = Star::new(GM_SUN * 1.33, 1.2e6).with_spin(ax, [1.0, 0.0, 0.0], 0.8905747);
    let fast = Star::new(GM_SUN * 1.4, 1.1e6).with_spin([1.0, 0.1, 0.4], [0.0, 0.0, 1.0], 4000.0);
    let tight = Star::new(GM_SUN * 1.4, 1.6 * 2.95325e5 * 1.4).with_spin(ax, [1.0, 0.0, 0.0], 0.9);
    let pin = |f_px| Projection::Pinhole { f_px };
    let o = Orbit::new(&rx, 0.01, 1e7, [1.0, 0.2, 0.0], [0.1, 0.0, 1.0]);
    v.push(("hero 100 km", rx, Camera::new(&rx, &o, 1e-4, Pointing::TrackStar { roll: 0.3 }, pin(3000.0), 1920, 1080)));
    v.push(("inertial", rx, Camera::new(&rx, &o, 2e-4, Pointing::Inertial { tau_ref: 0.0, roll: 0.0 }, pin(1500.0), 1920, 1080)));
    v.push(("far 1e4 km", rx, Camera::new(&rx, &o, 1.0, Pointing::TrackStar { roll: 0.0 }, pin(4e5), 1920, 1080)));
    let o = Orbit::new(&rx, 0.4, 2.5e6, [1.0, 0.2, 0.0], [0.1, 0.0, 1.0]);
    v.push(("close, 0.4 c", rx, Camera::new(&rx, &o, -2e-5, Pointing::TrackStar { roll: 1.0 }, Projection::Equidistant { f_px: 400.0 }, 1920, 1080)));
    let o = Orbit::new(&fast, 0.1, 3e6, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    v.push(("millisecond pulsar", fast, Camera::new(&fast, &o, 5e-5, Pointing::TrackStar { roll: 0.0 }, pin(700.0), 1920, 1080)));
    let o = Orbit::new(&fast, 0.01, 1e10, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    v.push(("millisecond pulsar, 1e5 km", fast, Camera::new(&fast, &o, 5.0, Pointing::TrackStar { roll: 0.0 }, pin(4e6), 1920, 1080)));
    let o = Orbit::new(&tight, 0.02, 8e6, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    v.push(("R = 1.6 r_g", tight, Camera::new(&tight, &o, 1e-5, Pointing::TrackStar { roll: 0.0 }, pin(3000.0), 1920, 1080)));
    let ev = CameraEvent::static_at(&rx, 1.2e6 * (1.0 + 1e-6), [0.0, 0.6, 0.8]);
    v.push(("1.2 cm above the surface", rx, Camera::from_event(&rx, ev, [1.0, 0.0, 0.0], [0.0, 0.8, -0.6], Projection::Equidistant { f_px: 351.0 }, 1920, 1080)));
    v
}

pub fn angle(a: V3, b: V3) -> f64 {
    norm(cross(a, b)).atan2(dot(a, b))
}

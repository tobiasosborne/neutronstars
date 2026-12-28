#![allow(dead_code)]
use flyby::*;
use ns_render::math::*;
use ns_render::*;

/// The first-light shot, small, without a catalogue.
pub fn shot(width: usize, height: usize) -> Shot {
    let mut s = Shot::read(&manifest::repo().join("shots/first_light.toml")).unwrap();
    s.sky = None;
    s.camera.width = width;
    s.camera.height = height;
    s
}

/// Smooth, direction-dependent and fully polarised.
pub struct Patterned;
impl SurfaceRadiance for Patterned {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK patterned surface", &[])
    }
    fn radiance(&self, n: V3, k: V3, phi: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        let mu = dot(n, k).clamp(0.0, 1.0);
        for (v, o) in nu.iter().zip(out) {
            let i = 1e-2 * (v / 5e14).powi(2) * (0.4 + 0.6 * mu) * (1.0 + 0.3 * n[2] + 0.2 * n[0] * n[1] + 0.1 * (phi).sin() * n[1]);
            let l = 1.0 - mu * mu;
            *o = [i, 0.3 * i * l, 0.2 * i * l * n[0], 0.05 * i * n[1] * mu];
        }
    }
}

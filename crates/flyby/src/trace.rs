//! One line of sight from first principles, with every number on the way.
//!
//! Rays, shifts and the rotation of polarisation are worked out here anew,
//! straight from `ns-gr`, without the renderer's lens tables, disc grid, blocks
//! or tiles: for these the trace is an oracle for the frame. Two tables are
//! SHARED with it, and an error in them shows in neither: the emissivity table
//! of a magnetised surface (`surface::Magnetised`, checked against `ns-surf` in
//! `tests/surface.rs`) and the cube map of the diffuse light (`sky::CubeSky`,
//! compared with `ns-sky` by `probe_diffuse_map` in `tests/audit.rs`).

use crate::session::Session;
use ns_render::disc::StarPose;
use ns_render::math::*;
use ns_render::*;
use serde_json::{Value, json};

pub struct Traced {
    /// Stokes radiance in the camera frame per band, frame basis.
    pub stokes: Vec<[f64; 4]>,
    pub hit: bool,
    pub steps: Vec<Value>,
}

fn step(name: &str, value: impl serde::Serialize, unit: &str, truth: &[&str]) -> Value {
    json!({ "quantity": name, "value": value, "unit": unit, "truth": truth })
}

/// Rodrigues-free boost of a direction towards the source: static frame from
/// camera frame, James et al. form, and nu_cam/nu_static.
fn aberrate(n: V3, beta: V3) -> (V3, f64) {
    let b = norm(beta);
    if b == 0.0 {
        return (n, 1.0);
    }
    let gamma = 1.0 / (1.0 - b * b).sqrt();
    let e = scale(beta, 1.0 / b);
    let c = dot(n, e);
    let p = comb(n, 1.0, e, -c);
    // Source directions: cos' = (cos - beta)/(1 - beta cos) from camera to static.
    let k = 1.0 / (1.0 - b * c);
    (comb(e, (c - b) * k, p, k / gamma), 1.0 / (gamma * (1.0 - b * c)))
}

impl Session {
    /// The centre of image position (x, y), pixel centres at integers + 0.5.
    /// Diffuse sky light only: catalogue stars are points and have no radiance.
    pub fn trace(&self, tau_s: f64, x: f64, y: f64) -> Traced {
        self.follow(&self.optics.event(tau_s), self.pose(tau_s), x, y, true)
    }
    /// The same for many sight lines of one frame, without the log.
    pub fn sight(&self, ev: &CameraEvent, pose: StarPose, x: f64, y: f64) -> Traced {
        self.follow(ev, pose, x, y, false)
    }
    fn follow(&self, ev: &CameraEvent, pose: StarPose, x: f64, y: f64, log: bool) -> Traced {
        use std::f64::consts::PI;
        let (rg, r, radius) = (self.optics.r_g_cm(), ev.r_cm, self.optics.star_radius_cm());
        let v = camera::View::new(&self.camera, ev);
        let nc = self.camera.ray(x, y);
        let n_cam = add(comb(v.triad[0], nc[0], v.triad[1], nc[1]), scale(v.triad[2], nc[2]));
        let (n, d_b) = aberrate(n_cam, ev.beta);
        let inward = scale(ev.r_hat, -1.0);
        let theta = norm(cross(n, inward)).atan2(dot(n, inward));
        let b = r * theta.sin() / (1.0 - rg / r).sqrt();
        let b_max = radius / (1.0 - rg / radius).sqrt();
        let mut steps = if !log { vec![] } else { vec![
            step("camera proper time tau", ev.tau_s, "s", &["gr.timelike-proper-time-quadrature"]),
            step("camera radius r", r, "cm", &["gr.timelike-radial-equation-schwarzschild"]),
            step("camera velocity, static frame, ICRS axes", ev.beta, "c", &["gr.timelike-constants-schwarzschild", "gr.camera-four-velocity-static-frame"]),
            step("Schwarzschild radius r_g", rg, "cm", &["gr.schwarzschild-radius"]),
            step("sight direction, camera axes (right, up, forward)", nc, "1", &["gr.camera-projection-convention"]),
            step("sight direction, static frame, ICRS axes", n, "1", &["gr.camera-aberration"]),
            step("Doppler factor nu_cam/nu_static", d_b, "1", &["gr.doppler-factor-sr"]),
            step("angle from the star's centre, static frame", theta, "rad", &["gr.static-tetrad"]),
            step("impact parameter b", b, "cm", &["gr.observer-sky-angle"]),
            step("largest impact parameter of the surface b_max", b_max, "cm", &["gr.impact-parameter-max"]),
        ] };
        // Azimuth of the sight line about the star's direction.
        let p = comb(n, 1.0, inward, -dot(n, inward));
        let p = if norm(p) > 0.0 { unit(p) } else { perp_basis(inward).0 };
        let hit = theta < 0.5 * PI && b < b_max;
        let nb = self.nu.len();
        let mut stokes = vec![[0.0; 4]; nb];
        if !hit {
            let phi = PI - ns_gr::exact::sweep_to_infinity(rg, r, theta);
            let dir = comb(inward, phi.cos(), p, phi.sin());
            let g = d_b / ev.lapse;
            if log { steps.push(step("signed angle of the source from the star's centre", phi, "rad", &["gr.bending-integral-finite-radius"])); }
            if log { steps.push(step("direction of the source at infinity, ICRS", dir, "1", &["gr.bending-integral-finite-radius"])); }
            if log { steps.push(step("frequency ratio nu_cam/nu_infinity", g, "1", &["gr.frequency-ratio-general", "gr.frequency-redshift"])); }
            if let Some(s) = self.sky.as_ref().and_then(|s| s.diffuse.as_ref()) {
                let lib = s.components();
                let mut w = vec![0f32; lib.len()];
                s.weights(dir, 1.0 / self.camera.f_px, &mut w);
                for (o, nu) in stokes.iter_mut().zip(&self.nu) {
                    o[0] = g.powi(3) * w.iter().enumerate().map(|(c, w)| *w as f64 * lib.eval(c, nu / g)).sum::<f64>();
                }
            }
        } else {
            let sin_a = (b / b_max).min(1.0);
            let alpha = sin_a.asin();
            let psi = ns_gr::exact::deflection(rg, radius, alpha, r);
            let normal = comb(ev.r_hat, psi.cos(), p, psi.sin());
            // The photon leaves in the ray's plane at alpha from the normal,
            // turned towards the camera's radius vector.
            let k = comb(normal, alpha.cos(), comb(ev.r_hat, psi.sin(), p, -psi.cos()), sin_a);
            let g = d_b * ((1.0 - rg / radius) / (1.0 - rg / r)).sqrt();
            let nu_em: Vec<f64> = self.nu.iter().map(|n| n / g).collect();
            let to = |v: V3| pose.axes.map(|a| dot(a, v));
            let mut st = vec![[0.0; 4]; nb];
            self.surface.radiance(to(normal), to(k), pose.phi_rot, &nu_em, &mut st);
            // Electric field of Q > 0 at the surface is normal to the ray's
            // plane, and stays so. In the camera frame it is E' of a wave with
            // unit E = s and B = k x s along the photon's path k = -n.
            let s = cross(p, ev.r_hat);
            let kp = scale(n, -1.0);
            let bf = cross(kp, s);
            let bb = norm(ev.beta);
            let gamma = 1.0 / (1.0 - bb * bb).sqrt();
            let e = add(comb(s, gamma, cross(ev.beta, bf), gamma), scale(ev.beta, -gamma * gamma / (gamma + 1.0) * dot(ev.beta, s)));
            let up = unit(comb(v.triad[1], 1.0, n_cam, -dot(v.triad[1], n_cam)));
            let left = cross(up, n_cam);
            let chi = dot(e, left).atan2(dot(e, up));
            let g3 = g.powi(3);
            let (c, sn) = ((2.0 * chi).cos(), (2.0 * chi).sin());
            // p = s x k lies clockwise of s on screen: a surface angle psi_s
            // from s towards p is chi - psi_s on screen, and V turns the other way.
            for (o, i) in stokes.iter_mut().zip(&st) {
                *o = [g3 * i[0], g3 * (i[1] * c + i[2] * sn), g3 * (i[1] * sn - i[2] * c), -g3 * i[3]];
            }
            if log { steps.push(step("emission angle alpha", alpha, "rad", &["gr.emission-angle-impact-parameter"])); }
            if log { steps.push(step("swept angle psi from the point below the camera", psi, "rad", &["gr.bending-integral-finite-radius"])); }
            if log { steps.push(step("surface point, star axes", to(normal), "1", &["gr.bending-integral-finite-radius"])); }
            if log { steps.push(step("photon direction at the surface, star axes", to(k), "1", &["gr.emission-angle-impact-parameter"])); }
            if log { steps.push(step("rotation phase", pose.phi_rot, "rad", &["gr.timelike-dt-dtau-schwarzschild"])); }
            if log { steps.push(step("frequency ratio g = nu_cam/nu_em", g, "1", &["gr.frequency-ratio-general", "gr.frequency-redshift", "gr.doppler-factor-sr"])); }
            if log { steps.push(step("emitted frequency", &nu_em, "Hz", &["gr.frequency-ratio-general"])); }
            let src = self.surface.source();
            if log { steps.push(json!({ "quantity": "emitted Stokes radiance (I, Q, U, V)", "value": st, "unit": "erg s^-1 cm^-2 Hz^-1 sr^-1", "basis": "s = n x k/|n x k|, p = s x k; V > 0 turns from s to p, clockwise for the viewer", "truth": src.truth, "model": src.label })); }
        }
        if log { steps.push(step("Stokes radiance at the camera (I, Q, U, V)", &stokes, "erg s^-1 cm^-2 Hz^-1 sr^-1", &["gr.invariant-inu-over-nu3", "gr.intensity-g-cubed", "pipeline.polarisation-transport", "pipeline.stokes-iau"])); }
        Traced { stokes, hit, steps }
    }
}

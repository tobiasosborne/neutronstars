//! The camera: tetrad, pointing and pixel projection. One Lorentz projection
//! of the photon momentum on the tetrad is the whole of aberration and Doppler (gr.static-tetrad).
use crate::orbit::{CameraEvent, Orbit};
use crate::real::Real;
use crate::star::Star;
use crate::vec3::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pointing {
    /// Axis on the apparent centre of the star, `up` = orbit normal, rolled.
    TrackStar { roll: f64 },
    /// Gyroscope-fixed: equals `TrackStar { roll }` at `tau_ref`.
    Inertial { tau_ref: f64, roll: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Projection {
    Pinhole { f_px: f64 },
    Equidistant { f_px: f64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub(crate) ev: CameraEvent,
    /// Tetrad legs `e_i = b(n_i)`: the boosted static direction `n_i` (axes W).
    pub(crate) legs: [V3; 3],
    pub(crate) projection: Projection,
    pub(crate) width: u32,
    pub(crate) height: u32,
    pub(crate) cx: f64,
    pub(crate) cy: f64,
}

/// Components on the boosted static triad (labelled by static directions, axes
/// W) of a photon with static energy 1 and static direction `p`, per unit
/// camera energy. gr.tetrad-vector-components with the leg
/// `b(n) = (u_n, n + u_n u/(1+gamma))` of gr.tetrad-lorentz-transformation.
fn photon_in_camera(ev: &CameraEvent, p: V3) -> V3 {
    let u = scale(ev.velocity, ev.gamma);
    let pu = dot(p, u);
    let e = ev.gamma - pu;
    scale(add(p, scale(u, pu / (1.0 + ev.gamma) - 1.0)), 1.0 / e)
}

fn tracking_legs(ev: &CameraEvent, roll: f64) -> [V3; 3] {
    // gr.camera-aberration: sight line = minus the photon direction
    let fwd = unit(scale(photon_in_camera(ev, ev.position), -1.0), "tracking axis");
    let up = unit_orthogonal(ev.normal, fwd, "camera up");
    let right = cross(fwd, up);
    let (s, c) = roll.sin_cos();
    [
        add(scale(right, c), scale(up, s)),
        add(scale(up, c), scale(right, -s)),
        fwd,
    ]
}

impl Camera {
    pub fn new(
        star: &Star, orbit: &Orbit, tau: f64, pointing: Pointing, projection: Projection, width: u32, height: u32,
    ) -> Camera {
        let ev = orbit.at_proper_time(tau);
        let legs = match pointing {
            Pointing::TrackStar { roll } => tracking_legs(&ev, roll),
            Pointing::Inertial { tau_ref, roll } => {
                let ev0 = orbit.at_proper_time(tau_ref);
                let plane = |e: &CameraEvent| {
                    let (r, p, g) = (e.position, cross(e.normal, e.position), e.gyro_axes());
                    [0, 1].map(|i| add(scale(r, g[i][0]), scale(p, g[i][1])))
                };
                let (g0, g1) = (plane(&ev0), plane(&ev));
                tracking_legs(&ev0, roll).map(|l| {
                    combine(dot(l, g0[0]), g1[0], dot(l, g0[1]), g1[1], dot(l, ev.normal), ev.normal)
                })
            }
        };
        Camera::assemble(star, ev, legs, projection, width, height)
    }

    /// `right`, `up`: static-frame directions (axes W), carried into the
    /// camera frame by the pure boost.
    pub fn from_event(
        star: &Star, ev: CameraEvent, right: V3, up: V3, projection: Projection, width: u32, height: u32,
    ) -> Camera {
        let right = unit(right, "image right");
        let up = unit_orthogonal(up, right, "image up");
        Camera::assemble(star, ev, [right, up, cross(up, right)], projection, width, height)
    }

    fn assemble(star: &Star, ev: CameraEvent, legs: [V3; 3], projection: Projection, width: u32, height: u32) -> Camera {
        assert!(ev.r > star.radius, "camera radius {} cm is inside the star {} cm", ev.r, star.radius);
        assert!(width > 0 && height > 0, "empty image {width}x{height}");
        let (cx, cy) = (0.5 * width as f64, 0.5 * height as f64);
        match projection {
            Projection::Pinhole { f_px } => assert!(f_px > 0.0 && f_px.is_finite(), "focal length {f_px} px"),
            Projection::Equidistant { f_px } => assert!(
                f_px.is_finite() && cx.hypot(cy) <= std::f64::consts::PI * f_px,
                "equidistant image corner at {} rad exceeds pi (f = {f_px} px)", cx.hypot(cy) / f_px
            ),
        }
        Camera { ev, legs, projection, width, height, cx, cy }
    }

    /// The same camera with its axis on the sight direction `n` (camera axes);
    /// `up` stays as close as it can.
    pub fn turned(mut self, n: V3) -> Camera {
        let l = self.legs;
        let fwd = unit(combine(n[0], l[0], n[1], l[1], n[2], l[2]), "new axis");
        let hint = if n[1].abs() < 0.9 * norm(n) { l[1] } else { l[2] };
        let up = unit_orthogonal(hint, fwd, "camera up");
        self.legs = [cross(fwd, up), up, fwd];
        self
    }

    pub fn event(&self) -> &CameraEvent {
        &self.ev
    }
    pub fn size(&self) -> (u32, u32) {
        (self.width, self.height)
    }
    pub fn projection(&self) -> Projection {
        self.projection
    }

    /// Unit sight direction `(right, up, forward)` of a continuous pixel
    /// position (gr.camera-projection-convention).
    pub fn sight(&self, x: f64, y: f64) -> V3 {
        let (dx, dy) = (x - self.cx, self.cy - y);
        match self.projection {
            Projection::Pinhole { f_px } => {
                let l = 1.0 / (dx * dx + dy * dy + f_px * f_px).sqrt();
                [dx * l, dy * l, f_px * l]
            }
            Projection::Equidistant { f_px } => {
                let rp = dx.hypot(dy);
                let t = rp / f_px;
                assert!(t <= std::f64::consts::PI, "field angle {t} exceeds pi at pixel ({x}, {y})");
                let k = if rp > 0.0 { t.sin() / rp } else { 1.0 / f_px };
                [dx * k, dy * k, t.cos()]
            }
        }
    }

    /// Pixel position of a sight direction; `None` behind a pinhole.
    pub fn project(&self, n: V3) -> Option<(f64, f64)> {
        let s = n[0].hypot(n[1]);
        let k = match self.projection {
            Projection::Pinhole { f_px } => {
                if n[2] <= 0.0 {
                    return None;
                }
                f_px / n[2]
            }
            Projection::Equidistant { f_px } => {
                if s == 0.0 && n[2] < 0.0 {
                    return None; // the whole circle theta = pi
                }
                if s == 0.0 { f_px } else { f_px * s.atan2(n[2]) / s }
            }
        };
        Some((self.cx + n[0] * k, self.cy - n[1] * k))
    }

    /// Solid angle per unit pixel area at a position, sr.
    pub fn pixel_solid_angle(&self, x: f64, y: f64) -> f64 {
        let (dx, dy) = (x - self.cx, self.cy - y);
        match self.projection {
            Projection::Pinhole { f_px } => {
                let q = 1.0 + (dx * dx + dy * dy) / (f_px * f_px);
                1.0 / (f_px * f_px * q * q.sqrt())
            }
            Projection::Equidistant { f_px } => {
                let t = dx.hypot(dy) / f_px;
                let sinc = if t < 1e-4 { 1.0 - t * t / 6.0 } else { t.sin() / t };
                sinc / (f_px * f_px)
            }
        }
    }

    /// Static-frame unit sight direction (axes W) of a pixel position.
    pub fn static_sight(&self, x: f64, y: f64) -> V3 {
        let n = self.sight(x, y);
        let m = self.static_matrix();
        let q = m.map(|r| r[0] * n[0] + r[1] * n[1] + r[2] * n[2] + r[3]);
        scale([q[0], q[1], q[2]], 1.0 / q[3])
    }

    /// Camera-frame sight direction of a static-frame sight direction at the
    /// camera (axes W), and `nu_cam/nu_static` (gr.camera-blueshift-celestial at a = 0).
    pub fn sight_of_static(&self, k: V3) -> (V3, f64) {
        let p = scale(k, -1.0);
        let n = scale(photon_in_camera(&self.ev, p), -1.0);
        (self.legs.map(|l| dot(l, n)), self.ev.gamma * (1.0 - dot(self.ev.velocity, p)))
    }

    pub(crate) fn static_matrix(&self) -> [[f64; 4]; 4] {
        boost_matrix(scale(self.ev.velocity, self.ev.gamma), &self.legs)
    }
}

/// `(K, E)`: static-frame sight vector and photon energy, linear in
/// `(n_right, n_up, n_forward, |n|)`: rows of a 4x4 matrix, axes W then energy.
/// `u = gamma v` (gr.camera-four-velocity-static-frame); the legs `b(l) = (u_l, l + u_l u/(1 + gamma))`
/// (gr.tetrad-lorentz-transformation).
pub(crate) fn boost_matrix<T: Real>(u: [T; 3], legs: &[[T; 3]; 3]) -> [[T; 4]; 4] {
    let one = T::of(1.0);
    let g = (one + dot(u, u)).sqrt();
    let un = legs.map(|l| dot(l, u));
    let row = |i: usize| {
        let b = |j: usize| legs[j][i] + u[i] * un[j] / (one + g);
        [b(0), b(1), b(2), -u[i]]
    };
    [row(0), row(1), row(2), [-un[0], -un[1], -un[2], g]]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::C_CGS;

    fn star() -> Star {
        Star::new(1.3271244e26 * 1.4, 1.2e6)
    }

    #[test]
    fn aberration_and_doppler_are_james_2015_far_from_the_star() {
        // gr.camera-aberration (A.8, A.9) and gr.doppler-factor-sr, printed form
        let s = Star::new(1e-6, 1e6);
        let o = Orbit::new(&s, 0.6, 1e12, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let ev = o.at_radius(2e12, true);
        let beta = norm(ev.velocity);
        let y = scale(ev.velocity, 1.0 / beta);
        let z = ev.normal;
        let x = cross(y, z);
        // legs e_x, e_y = velocity, e_z: right = x, up = y, forward = -z
        let cam = Camera::from_event(&s, ev, x, y, Projection::Pinhole { f_px: 1.0 }, 2, 2);
        let mut worst = 0f64;
        for (t, p) in [(0.4f64, 0.3f64), (1.2, 2.0), (2.5, 4.4), (1.57, 1.57)] {
            let n = [t.sin() * p.cos(), t.sin() * p.sin(), t.cos()];
            let m = cam.static_matrix();
            let v = [n[0], n[1], -n[2], 1.0];
            let k: Vec<f64> = m.iter().map(|r| r.iter().zip(v).map(|(a, b)| a * b).sum()).collect();
            let kv = [k[0] / k[3], k[1] / k[3], k[2] / k[3]];
            let d = 1.0 - beta * n[1];
            let g = (1.0 - beta * beta).sqrt();
            // n_F is the direction of motion: minus the sight vector
            let want = [g * n[0] / d, (n[1] - beta) / d, g * n[2] / d];
            for (w, ax) in want.iter().zip([x, y, z]) {
                worst = worst.max((dot(kv, ax) - w).abs());
            }
            // nu_cam/nu_st = sqrt(1-b^2)/(1 - b N_y)
            worst = worst.max((1.0 / k[3] - g / d).abs() * d);
        }
        println!("aberration and Doppler at beta = {beta:.6}: max err {worst:.2e} against James 2015 A.9, A.16; tol 1e-15");
        assert!(worst < 1e-15);
    }

    #[test]
    fn tracking_axis_sees_the_centre_and_projection_inverts() {
        let s = star();
        let o = Orbit::new(&s, 0.3, 5e6, [0.2, 1.0, 0.1], [0.0, 0.3, 1.0]);
        for tau in [-1e-3, 0.0, 4e-4] {
            for pr in [Projection::Pinhole { f_px: 900.0 }, Projection::Equidistant { f_px: 500.0 }] {
                let c = Camera::new(&s, &o, tau, Pointing::TrackStar { roll: 0.4 }, pr, 1920, 1080);
                let (n, _) = c.sight_of_static(scale(c.ev.position, -1.0));
                assert!((n[2] - 1.0).abs() < 1e-15 && n[0].hypot(n[1]) < 1e-15, "{n:?}");
                for (x, y) in [(3.0, 5.0), (960.0, 540.0), (1919.5, 1000.25)] {
                    let (a, b) = c.project(c.sight(x, y)).unwrap();
                    assert!((a - x).abs() < 1e-11 && (b - y).abs() < 1e-11);
                }
                let l = c.legs;
                let tr = cross(l[0], l[1]);
                assert!((dot(tr, l[2]) + 1.0).abs() < 1e-15, "right x up = -forward");
            }
        }
    }

    #[test]
    fn inertial_pointing_equals_tracking_at_the_reference_and_keeps_a_far_star_fixed() {
        // weak field, long orbit: a distant source keeps its aberration-corrected place
        let s = Star::new(1e14, 1e3);
        let o = Orbit::new(&s, 1e-3, 1e9, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let pin = Projection::Pinhole { f_px: 1000.0 };
        let t = 1e9 / (1e-3 * C_CGS);
        let a = Camera::new(&s, &o, -t, Pointing::TrackStar { roll: 0.0 }, pin, 100, 100);
        let b = Camera::new(&s, &o, -t, Pointing::Inertial { tau_ref: -t, roll: 0.0 }, pin, 100, 100);
        let c = Camera::new(&s, &o, 2.0 * t, Pointing::Inertial { tau_ref: -t, roll: 0.0 }, pin, 100, 100);
        for i in 0..3 {
            assert!(norm(add(a.legs[i], scale(b.legs[i], -1.0))) < 1e-15);
            // flat limit: the legs are fixed in W up to GM/(r c^2) ~ 1e-16
            assert!(norm(add(a.legs[i], scale(c.legs[i], -1.0))) < 1e-9, "{:?} {:?}", a.legs[i], c.legs[i]);
        }
    }
}

//! `ns-gr` behind the renderer's `Optics`.

use ns_core::cgs;
use ns_render::math::*;
use ns_render::{CameraEvent, Optics, Provenance, RadialLens};

pub struct GrOptics {
    pub star: ns_gr::star::Star,
    pub orbit: ns_gr::orbit::Orbit,
    pub tau_end_s: f64,
}

/// `truth/` entries behind the worldline and the rays.
pub const TRUTH: [&str; 14] = [
    "const.speed-of-light",
    "const.gm-sun-nominal-cgs",
    "gr.schwarzschild-line-element",
    "gr.schwarzschild-radius",
    "gr.timelike-constants-schwarzschild",
    "gr.timelike-radial-equation-schwarzschild",
    "gr.timelike-proper-time-quadrature",
    "gr.timelike-dt-dtau-schwarzschild",
    "gr.timelike-angular-momentum-from-periastron",
    "gr.timelike-speed-at-infinity",
    "gr.bending-integral-finite-radius",
    "gr.impact-parameter-max",
    "gr.observer-sky-angle",
    "gr.emission-angle-impact-parameter",
];

impl GrOptics {
    /// `m_star_n` = GM/(GM)_sun^N, radius and periastron in cm.
    pub fn new(m_star_n: f64, radius_cm: f64, v_inf_c: f64, r_peri_cm: f64, peri_dir: V3, normal: V3, tau_end_s: f64) -> Self {
        let star = ns_gr::star::Star::new(m_star_n * cgs::GM_SUN_N, radius_cm);
        GrOptics { star, orbit: ns_gr::orbit::Orbit::new(&star, v_inf_c, r_peri_cm, peri_dir, normal), tau_end_s }
    }
    /// Coordinate time for light from the point of the surface below the
    /// camera to reach it, s.
    pub fn light_delay_s(&self, r_cm: f64) -> f64 {
        ns_gr::exact::light_time(self.star.r_g(), self.star.radius(), 0.0, r_cm)
    }
}

impl Optics for GrOptics {
    fn source(&self) -> Provenance {
        Provenance::new("ns-gr: closed-form Schwarzschild worldline, gyroscope and null geodesics", &TRUTH)
    }
    fn star_radius_cm(&self) -> f64 {
        self.star.radius()
    }
    fn r_g_cm(&self) -> f64 {
        self.star.r_g()
    }
    fn tau_range_s(&self) -> (f64, f64) {
        (-self.tau_end_s, self.tau_end_s)
    }
    fn event(&self, tau_s: f64) -> CameraEvent {
        assert!(tau_s.abs() <= self.tau_end_s * (1.0 + 1e-12), "tau = {tau_s} s is outside +-{} s", self.tau_end_s);
        let e = self.orbit.at_proper_time(tau_s);
        let p = self.orbit.at_radius(self.orbit.r_peri(), true);
        // G1, G2 coincide with (e_r, e_phi) at periastron and are carried along.
        let phi_hat = cross(e.normal, e.position);
        let g = e.gyro_axes().map(|a| comb(e.position, a[0], phi_hat, a[1]));
        let (r0, f0) = (p.position, cross(p.normal, p.position));
        let gyro = [0, 1, 2].map(|k| add(comb(g[0], r0[k], g[1], f0[k]), scale(e.normal, e.normal[k])));
        CameraEvent {
            tau_s: e.tau,
            t_s: e.t,
            r_cm: e.r,
            phi_rad: e.phi,
            r_hat: e.position,
            orbit_normal: e.normal,
            beta: e.velocity,
            lapse: (1.0 - self.star.r_g() / e.r).sqrt(),
            gyro,
        }
    }
    fn lens(&self, r_cam_cm: f64) -> Box<dyn RadialLens + '_> {
        let (rg, radius) = (self.star.r_g(), self.star.radius());
        // gr.observer-sky-angle: sin(theta) = b sqrt(1 - r_g/r)/r at b = b_max.
        let sin_l = self.star.b_max() / r_cam_cm * (1.0 - rg / r_cam_cm).sqrt();
        assert!(r_cam_cm > 1.5 * rg && r_cam_cm > radius, "camera radius {r_cam_cm:e} cm");
        Box::new(GrLens { rg, radius, r: r_cam_cm, sin_l, theta_l: sin_l.asin() })
    }
}

struct GrLens {
    rg: f64,
    radius: f64,
    r: f64,
    sin_l: f64,
    theta_l: f64,
}

impl RadialLens for GrLens {
    fn theta_limb(&self) -> f64 {
        self.theta_l
    }
    fn sky_angle(&self, theta: f64) -> f64 {
        // The ray sweeps this azimuth from the camera to infinity; the camera
        // itself stands at pi from the direction of the star.
        std::f64::consts::PI - ns_gr::exact::sweep_to_infinity(self.rg, self.r, theta)
    }
    fn swept_angle(&self, theta: f64) -> f64 {
        let alpha = (theta.sin() / self.sin_l).min(1.0).asin();
        ns_gr::exact::deflection(self.rg, self.radius, alpha, self.r)
    }
}

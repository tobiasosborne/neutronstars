//! A shot with its data loaded, ready to render any frame.

use crate::gr::GrOptics;
use crate::hash::FrameHash;
use crate::manifest::*;
use crate::shot::*;
use crate::sky::SkyModel;
use ns_core::cgs;
use ns_render::disc::{DiscGrid, StarPose};
use ns_render::math::*;
use ns_render::surface::BlackBody;
use ns_render::*;
use serde_json::{Value, json};
use std::sync::Arc;

pub struct Session {
    pub shot: Shot,
    pub optics: GrOptics,
    pub clock: Clock,
    pub camera: Camera,
    pub nu: Vec<f64>,
    pub surface: Box<dyn SurfaceRadiance>,
    pub sky: Option<Arc<SkyModel>>,
    pub star_axes: [V3; 3],
    /// Deepest dip of a diffuse spectrum below zero, relative to its peak, over
    /// the frequencies any frame of this path can ask for.
    pub diffuse_dip: f64,
    truth: Truth,
}

/// ICRS direction from RX J1856.5-3754 to the Sun when no catalogue is loaded:
/// what `ns-sky` writes into `meta.txt`.
const SUN_DIR: V3 = [-0.19223148235238560, 0.76529027827662244, 0.61431087176436505];

/// Measured by the auditor's `probe_diffuse_map` (tests/audit.rs) on the shot of
/// the video, reviews/2026-12-29-render-audit.md.
pub const DIFFUSE_LIMIT: &str = "Diffuse light is resampled and loses structure: against ns-sky on the exact ray of each pixel the rms error is 9.5 % of the rms signal (cube map 5.3 %, blocks of 8 px 6.8 %), measured on shots/video.toml. The summed light is right to 1.2e-3.";

impl Session {
    pub fn open(shot: Shot) -> Result<Session, String> {
        let sky = shot.sky.as_ref().map(|s| crate::sky::load(&s.catalogue)).transpose()?.map(Arc::new);
        Self::with_sky(shot, sky)
    }
    /// Ensemble members share one catalogue.
    pub fn with_sky(shot: Shot, sky: Option<Arc<SkyModel>>) -> Result<Session, String> {
        let (optics, clock) = shot.path();
        let mut camera = shot.camera();
        if let PointingSpec::Inertial { reference_tau_s } = shot.camera.pointing {
            let ev = optics.event(reference_tau_s);
            let v = camera::View::new(&camera, &ev);
            let on_gyros = |a: V3| [0, 1, 2].map(|k| dot(ev.gyro[k], a));
            camera.pointing = Pointing::Inertial { axis: unit(on_gyros(v.triad[2])), up: unit(on_gyros(v.triad[1])) };
        }
        camera.validate();
        let nu = shot.nu();
        // Largest shifts anywhere on the path, for any direction: the camera is
        // fastest and deepest at periastron. nu_static/nu_cam within these.
        let p = optics.event(0.0);
        let b = norm(p.beta);
        let shift = ((1.0 - b) / (1.0 + b)).sqrt();
        let (lo, hi) = (nu.iter().copied().fold(f64::MAX, f64::min) * shift, nu.iter().copied().fold(0.0, f64::max) / shift);
        let mut diffuse_dip = 0.0;
        if let Some(d) = sky.as_ref().and_then(|s| s.diffuse.as_ref()) {
            let band = (lo * p.lapse, hi);
            let dip = d.deepest_dip(band);
            diffuse_dip = dip;
            // The frame itself refuses any negative pixel; this catches a
            // broken map before hours of rendering.
            if dip > 1e-2 {
                return Err(format!("diffuse map: a spectrum dips to {dip:e} of its peak below zero between {:e} and {:e} Hz", band.0, band.1));
            }
        }
        let surface: Box<dyn SurfaceRadiance> = match shot.star.surface {
            SurfaceSpec::BlackBody { t_k } => Box::new(BlackBody { t_k }),
            SurfaceSpec::Magnetised { .. } => Box::new({
                let star = (1.0 - optics.r_g_cm() / optics.star_radius_cm()).sqrt();
                let nu = (lo * p.lapse / star * (1.0 - 1e-6), hi / star * (1.0 + 1e-6));
                crate::surface::Magnetised::new(&shot.star, nu, Default::default()).unwrap()
            }),
        };
        let star_axes = shot.star_axes(sky.as_ref().map_or(unit(SUN_DIR), |s| s.sun_dir));
        let truth = Truth::open(&repo().join("truth/entries"))?;
        Ok(Session { nu, optics, clock, camera, surface, sky, star_axes, truth, diffuse_dip, shot })
    }

    /// Rotation phase in the light reaching the camera, relative to periastron.
    pub fn pose(&self, tau_s: f64) -> StarPose {
        let seen = |ev: &CameraEvent| ev.t_s - self.optics.light_delay_s(ev.r_cm);
        let dt = seen(&self.optics.event(tau_s)) - seen(&self.optics.event(0.0));
        let turn = dt / self.shot.star.period_s + self.shot.star.phase_deg / 360.0;
        StarPose { axes: self.star_axes, phi_rot: turn.rem_euclid(1.0) * 2.0 * std::f64::consts::PI }
    }
    pub fn scene(&self, tau_s: f64) -> Scene<'_> {
        Scene {
            optics: &self.optics,
            surface: &*self.surface,
            stars: self.sky.as_ref().map(|s| &s.points),
            diffuse: self.sky.as_ref().and_then(|s| s.diffuse.as_ref()).map(|d| d as &dyn DiffuseSky),
            pose: self.pose(tau_s),
            disc_grid: DiscGrid { n_q: self.shot.disc_grid[0], n_az: self.shot.disc_grid[1], ..Default::default() },
        }
    }
    pub fn render(&self, tau_s: f64) -> Frame {
        render_frame(&self.scene(tau_s), &self.camera, tau_s, &self.nu)
    }
    /// Radiance hash of a frame already in memory: the same as the streamed one.
    pub fn hash(&self, f: &Frame) -> String {
        use ns_render::frame::*;
        use rayon::prelude::*;
        let (h, nb) = (FrameHash::default(), f.nu.len());
        let (tw, th) = (f.width.div_ceil(TILE_W), f.height.div_ceil(TILE_H));
        (0..tw * th).into_par_iter().for_each(|t| {
            let (x0, y0) = (t % tw * TILE_W, t / tw * TILE_H);
            let (w, ht) = (TILE_W.min(f.width - x0), TILE_H.min(f.height - y0));
            let i: Vec<f32> = (y0..y0 + ht).flat_map(|y| &f.i[(y * f.width + x0) * nb..][..w * nb]).copied().collect();
            // The Stokes block is a union of whole tiles.
            let q = f.quv.as_ref().filter(|p| x0 >= p.x0 && x0 < p.x0 + p.w && y0 >= p.y0 && y0 < p.y0 + p.h);
            let q: Option<Vec<f32>> = q.map(|p| (y0..y0 + ht).flat_map(|y| &p.v[((y - p.y0) * p.w + x0 - p.x0) * 3 * nb..][..w * 3 * nb]).copied().collect());
            h.tile(&Tile { x0, y0, w, h: ht, nb, i: &i, quv: q.as_deref() });
        });
        h.finish()
    }

    pub fn mocks(&self) -> Vec<String> {
        let mut v = vec![self.optics.source(), self.surface.source()];
        v.extend(self.sky.as_ref().map(|s| s.provenance.clone()));
        v.into_iter().filter(|p| p.is_mock()).map(|p| p.label).collect()
    }

    /// Angle the camera moves round the star, seen from its centre, between this
    /// frame and the next.
    fn turn_per_frame(&self, tau_s: f64) -> f64 {
        let v = self.clock.video(tau_s) + 1.0 / self.clock.fps;
        let (a, b) = (self.optics.event(tau_s).r_hat, self.optics.event(self.clock.tau(v)).r_hat);
        norm(cross(a, b)).atan2(dot(a, b))
    }

    /// What this frame assumes, limits included.
    pub fn assumptions(&self, tau_s: f64, video: bool) -> Vec<String> {
        let mut v: Vec<String> = ASSUMPTIONS.iter().map(|s| s.to_string()).collect();
        match &self.sky {
            Some(s) => {
                v.push(s.coverage.statement());
                v.push(format!("The sky is seen from: {}. Radial velocities of the stars and of RX J1856.5-3754 are taken as zero.", s.coverage.vantage));
                if s.diffuse.is_some() {
                    v.push(DIFFUSE_LIMIT.into());
                }
            }
            None => v.push("No sky: everything outside the star is black. The direction to the Sun, which fixes the inclination, is the constant that ns-sky writes for its catalogues.".into()),
        }
        if video {
            let a = self.turn_per_frame(tau_s);
            v.push(format!("Each frame is instantaneous, without motion blur. The camera moves {a:.2e} rad round the star between this frame and the next, {:.1} px at this focal length.", a * self.camera.f_px));
        }
        v.extend(crate::surface::limits(&self.shot.star));
        v
    }

    /// Everything but the pixels. `time` is absent for a still off the clock.
    pub fn manifest(&self, tau_s: f64, time: Option<FrameTime>, report: &FrameReport, hash: &str) -> Result<Value, String> {
        let ev = self.optics.event(tau_s);
        let o = &self.optics;
        let mut ingredients = serde_json::Map::new();
        let mut ids: Vec<String> = RENDER_TRUTH.iter().map(|s| s.to_string()).collect();
        ids.extend(self.shot.basis.iter().cloned());
        ids.extend(["const.planck", "const.boltzmann"].map(String::from));
        let mut add = |k: &str, p: Provenance| {
            ids.extend(p.truth.iter().cloned());
            let data: Vec<Value> = p.data.iter().map(|(f, h)| json!({ "file": f, "sha256": h })).collect();
            ingredients.insert(k.into(), json!({ "label": p.label, "truth": p.truth, "data": data, "mock": p.is_mock() }));
        };
        add("spacetime", o.source());
        add("surface", self.surface.source());
        match &self.sky {
            Some(s) => add("sky", s.provenance.clone()),
            None => add("sky", Provenance::new("none: black sky", &[])),
        }
        ids.sort();
        ids.dedup();
        let b = norm(ev.beta);
        let sky_checks = self.sky.as_ref().map(|s| json!({ "coverage": s.coverage, "stars_in_catalogue": s.points.len(), "diffuse_deepest_dip": self.diffuse_dip, "diffuse_resampling_error": s.diffuse.as_ref().map(|d| d.resampling_error) }));
        Ok(json!({
            "format": "flyby-manifest-1",
            "units": "CGS-Gaussian; I_nu in erg s^-1 cm^-2 Hz^-1 sr^-1, camera frame; pixel value = mean over the pixel's solid angle after the core PSF",
            "code": { "git_sha": env!("FLYBY_GIT_SHA"), "rustc": env!("FLYBY_RUSTC"), "target_features": "x86-64-v3" },
            "shot": self.shot,
            "mocks": self.mocks(),
            "assumptions": self.assumptions(tau_s, time.is_some()),
            "constants": { "c_cm_s": cgs::C, "h_erg_s": cgs::H, "k_erg_K": cgs::K_B, "GM_sun_N_cm3_s2": cgs::GM_SUN_N },
            "star": { "GM_cm3_s2": self.shot.star.m_star_n * cgs::GM_SUN_N, "r_g_cm": o.r_g_cm(), "radius_cm": o.star_radius_cm(),
                "one_plus_z": o.star.one_plus_z(), "b_max_cm": o.star.b_max(), "axes_icrs": self.star_axes, "phi_rot_rad": self.pose(tau_s).phi_rot },
            "orbit": { "energy": o.orbit.energy(), "angular_momentum_cm2_s": o.orbit.angular_momentum(), "asymptotic_directions": o.orbit.asymptotic_directions() },
            "clock": { "map": "tau = tau0 sinh(k (video_s - T/2)), inverse video_s = T/2 + asinh(tau/tau0)/k", "fps": self.clock.fps, "frames": self.clock.n_frames,
                "tau0_s": self.clock.tau0_s, "tau_end_s": self.clock.tau_end_s, "k_per_s": self.clock.rate() },
            "frame": { "time": time, "tau_s": ev.tau_s, "t_s": ev.t_s, "r_cm": ev.r_cm, "phi_rad": ev.phi_rad, "position_icrs": ev.r_hat, "orbit_normal_icrs": ev.orbit_normal,
                "beta_static_frame": ev.beta, "speed_c": b, "gamma": 1.0 / (1.0 - b * b).sqrt(), "lapse": ev.lapse, "gyro": ev.gyro,
                "slow_motion": self.clock.slow_motion(tau_s) },
            "camera": { "width": self.camera.width, "height": self.camera.height, "f_px": self.camera.f_px, "projection": self.camera.projection, "pointing": self.camera.pointing, "core_psf": "cubic B-spline M4(x) M4(y), one-pixel knots", "core_psf_sigma_px": ns_render::psf::SIGMA_PX,
                "stokes": "IAU (pipeline.stokes-iau). Q > 0: E along image up, projected perpendicular to the line of sight; U > 0: E 45 degrees counter-clockwise from up on the screen; V > 0: E turns counter-clockwise as the viewer sees it" },
            "nu_hz": self.nu,
            "ingredients": ingredients,
            "sky_checks": sky_checks,
            "report": report,
            "radiance_sha256": hash,
            "truth": self.truth.cite(&ids)?,
        }))
    }
}

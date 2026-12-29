//! The shot description: every parameter of a render, in one TOML file.

use ns_core::cgs;
use ns_render::math::*;
use ns_render::{Camera, Clock, Pointing, Projection};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Shot {
    pub label: String,
    /// `truth/` entries behind the parameter values, and why they were chosen.
    #[serde(default)]
    pub basis: Vec<String>,
    #[serde(default)]
    pub notes: String,
    pub star: StarSpec,
    pub orbit: OrbitSpec,
    pub camera: CameraSpec,
    pub spectrum: SpectrumSpec,
    pub sky: Option<SkySpec>,
    pub clock: ClockSpec,
    /// Nodes of the surface image, limb to centre and in azimuth. More nodes
    /// follow sharper surface patterns; the picture has every pixel either way.
    #[serde(default = "default_grid")]
    pub disc_grid: [usize; 2],
}

fn default_grid() -> [usize; 2] {
    let g = ns_render::disc::DiscGrid::default();
    [g.n_q, g.n_az]
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StarSpec {
    /// GM / (GM)_sun^N.
    pub m_star_n: f64,
    pub radius_km: f64,
    pub surface: SurfaceSpec,
    /// Spin axis against the direction to the Sun.
    pub inclination_deg: f64,
    /// Position angle of the spin axis, north through east as seen from the
    /// star's direction of the Sun. Unknown for RX J1856: a free choice.
    pub spin_position_angle_deg: f64,
    pub period_s: f64,
    /// Rotation phase in the light that reaches the camera at periastron.
    pub phase_deg: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "kebab-case", deny_unknown_fields)]
pub enum SurfaceSpec {
    /// One temperature, no field, isotropic.
    BlackBody { t_k: f64 },
    /// The magnetised star of `ns-surf`: general-relativistic dipole,
    /// temperature map and emitting matter. Mass, radius and inclination are
    /// those of the star.
    Magnetised { b_pole_g: f64, t_pole_k: f64, obliquity_deg: f64, map: MapSpec, matter: MatterSpec },
}

/// Shape of the surface temperature over the magnetic colatitude: `ns-surf`'s `MapKind`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum MapSpec {
    Uniform,
    Slab { chi: f64 },
    FluxTube { depth: f64, chi: f64 },
    Caps { edge: f64, cold: f64 },
}

/// What radiates: `ns-surf`'s `ModelKind`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum MatterSpec {
    BlackBody,
    CondensedIron { ions: IonSpec, eta_rho: f64 },
    /// Isothermal ionised hydrogen, a limit.
    ThinHydrogen { ions: IonSpec, eta_rho: f64, y_g_cm2: f64 },
    /// Ionised hydrogen in radiative equilibrium over iron; `y_g_cm2` is one of
    /// `ns_surf::atmos::TABLE_Y`, `layers` the directory written by
    /// `ns-surf`'s program `layer_table`.
    HydrogenLayer { ions: IonSpec, y_g_cm2: f64, layers: PathBuf },
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum IonSpec {
    Free,
    Fixed,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OrbitSpec {
    /// Speed far from the star, in c.
    pub v_inf_c: f64,
    pub periastron_km: f64,
    /// Direction from the camera to the star at periastron, ICRS.
    pub look: V3,
    /// Direction of the orbital angular momentum, ICRS: image up.
    pub up: V3,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CameraSpec {
    pub width: usize,
    pub height: usize,
    pub hfov_deg: f64,
    pub projection: Projection,
    pub pointing: PointingSpec,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "kebab-case", deny_unknown_fields)]
pub enum PointingSpec {
    Track,
    /// Gyroscopes hold the attitude that tracking has at `reference_tau_s`.
    Inertial { reference_tau_s: f64 },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpectrumSpec {
    /// Vacuum wavelengths in the camera frame, nm.
    pub lambda_nm: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SkySpec {
    pub catalogue: PathBuf,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClockSpec {
    pub fps: f64,
    pub frames: usize,
    /// Limb radius of the star in the first and last frame, pixels.
    pub end_radius_px: f64,
    /// Width of the linear part of the time map, s; default r_p/v_p.
    pub tau0_s: Option<f64>,
}

impl Shot {
    pub fn parse(text: &str) -> Result<Shot, String> {
        let s: Shot = toml::from_str(text).map_err(|e| e.to_string())?;
        s.check()?;
        Ok(s)
    }
    pub fn read(p: &Path) -> Result<Shot, String> {
        Self::parse(&std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?).map_err(|e| format!("{}: {e}", p.display()))
    }
    fn check(&self) -> Result<(), String> {
        let l = &self.spectrum.lambda_nm;
        let err = |c: bool, m: String| if c { Err(m) } else { Ok(()) };
        err(l.is_empty() || l.windows(2).any(|w| !(w[0] < w[1])) || !(l[0] > 0.0), format!("lambda_nm must be positive and increasing: {l:?}"))?;
        err(!(self.star.radius_km > 0.0 && self.star.period_s > 0.0), format!("star radius {} km, period {} s", self.star.radius_km, self.star.period_s))?;
        err(!(self.orbit.periastron_km > self.star.radius_km), format!("periastron {} km is not outside the star, R = {} km", self.orbit.periastron_km, self.star.radius_km))?;
        let [q, az] = self.disc_grid;
        err(q < 5 || az < 8 || az % 2 == 1, format!("disc_grid = {:?} needs at least 5 rings and an even number, at least 8, of azimuths", self.disc_grid))?;
        err(!(self.clock.end_radius_px > 0.0), format!("end_radius_px = {}", self.clock.end_radius_px))?;
        err(norm(cross(self.orbit.look, self.orbit.up)) < 1e-3, format!("look {:?} and up {:?} are parallel", self.orbit.look, self.orbit.up))
    }
    /// Frequencies in Hz, in the order of `lambda_nm`.
    pub fn nu(&self) -> Vec<f64> {
        self.spectrum.lambda_nm.iter().map(|l| cgs::C / (l * 1e-7)).collect()
    }
    pub fn camera(&self) -> Camera {
        let c = &self.camera;
        Camera::with_hfov(c.width, c.height, c.hfov_deg.to_radians(), c.projection, Pointing::Track)
    }
    /// The worldline between the two radii at which the star's limb is
    /// `end_radius_px` wide, and the clock over it.
    pub fn path(&self) -> (crate::gr::GrOptics, Clock) {
        let (o, s) = (&self.orbit, &self.star);
        let peri = scale(unit(o.look), -1.0);
        let mut g = crate::gr::GrOptics::new(s.m_star_n, s.radius_km * 1e5, o.v_inf_c, o.periastron_km * 1e5, peri, o.up, f64::INFINITY);
        // A small limb radius theta = b_max/r on the axis covers f theta pixels.
        let r_end = g.star.b_max() * self.camera().f_px / self.clock.end_radius_px;
        assert!(r_end > 2.0 * o.periastron_km * 1e5, "end_radius_px = {} is reached at {r_end:e} cm, inside twice the periastron", self.clock.end_radius_px);
        let tau_end = g.orbit.proper_time_at_radius(r_end);
        g.tau_end_s = tau_end;
        let p = g.orbit.at_proper_time(0.0);
        let tau0 = self.clock.tau0_s.unwrap_or(p.r / (cgs::C * norm(p.velocity) * p.gamma));
        (g, Clock::new(self.clock.fps, self.clock.frames, tau0, tau_end))
    }
    /// Star axes of `ns-surf` on ICRS: z along the spin, the Sun in the x-z
    /// plane at x > 0. `sun`: unit vector from the star to the Sun.
    pub fn star_axes(&self, sun: V3) -> [V3; 3] {
        let north = [0.0, 0.0, 1.0];
        let n = unit(comb(north, 1.0, sun, -dot(north, sun)));
        // Seen from the Sun, looking along -sun, east is to the left of north.
        let e = cross(n, scale(sun, -1.0));
        let (si, ci) = self.star.inclination_deg.to_radians().sin_cos();
        let (sp, cp) = self.star.spin_position_angle_deg.to_radians().sin_cos();
        let z = comb(sun, ci, comb(n, cp, e, sp), si);
        let x = if si.abs() > 1e-9 { unit(comb(sun, 1.0, z, -dot(sun, z))) } else { n };
        [x, cross(z, x), z]
    }
}

/// `base` with the keys of `over` replaced, table by table.
fn overlay(base: &mut toml::Value, over: &toml::Value) {
    match (base, over) {
        // A table with a tag names another variant: replace it whole.
        (toml::Value::Table(b), toml::Value::Table(o)) if !["model", "mode", "kind"].iter().any(|k| o.contains_key(*k)) => {
            for (k, v) in o {
                match b.get_mut(k) {
                    Some(x) => overlay(x, v),
                    None => {
                        b.insert(k.clone(), v.clone());
                    }
                }
            }
        }
        (b, o) => *b = o.clone(),
    }
}

/// Labelled parameter sets of an ensemble file: `shot = "base.toml"`, then
/// `[[member]]` tables with `label`, `weight` and the shot keys that differ.
/// With `members = "ns-surf"` in place of the tables, the members are the
/// posterior sample of `ns-surf`: mass, radius, inclination, field, map and
/// matter are theirs, everything else is the base shot's. Members of weight 0
/// (models the data reject) come along only with `rejected = true`.
/// Weights must add up to one and labels must be unique.
pub fn ensemble_members(text: &str, dir: &Path) -> Result<Vec<(String, f64, Shot)>, String> {
    let v: toml::Value = toml::from_str(text).map_err(|e| e.to_string())?;
    if let Some(k) = v.as_table().unwrap().keys().find(|k| !["shot", "member", "members", "layers", "rejected"].contains(&k.as_str())) {
        return Err(format!("unknown key {k:?}"));
    }
    let base = dir.join(v.get("shot").and_then(|s| s.as_str()).ok_or("ensemble lacks shot = \"file\"")?);
    let base: toml::Value = toml::from_str(&std::fs::read_to_string(&base).map_err(|e| format!("{}: {e}", base.display()))?).map_err(|e| e.to_string())?;
    match (v.get("members"), v.get("member")) {
        (Some(m), None) if m.as_str() == Some("ns-surf") => {
            let base: Shot = base.try_into().map_err(|e| e.to_string())?;
            let mut stars = ns_surf::ensemble::ensemble();
            let all = stars.len();
            if !v.get("rejected").is_some_and(|r| r.as_bool() == Some(true)) {
                stars.retain(|p| p.weight > 0.0);
            }
            eprintln!("ns-surf's ensemble: {} of {all} members; the others have weight 0 (rejected = true takes them too)", stars.len());
            return posterior(&base, &stars, v.get("layers").and_then(|l| l.as_str()).map(Path::new));
        }
        (Some(m), _) => return Err(format!("members = {m}: only \"ns-surf\", and no [[member]] beside it")),
        _ => {}
    }
    let mut out: Vec<(String, f64, Shot)> = vec![];
    for m in v.get("member").and_then(|m| m.as_array()).ok_or("ensemble lacks [[member]]")? {
        let mut o = m.clone();
        let t = o.as_table_mut().ok_or("member is not a table")?;
        let label = t.get("label").and_then(|l| l.as_str()).ok_or("member lacks label")?.to_string();
        let weight = t.remove("weight").and_then(|w| w.as_float()).ok_or(format!("{label}: weight must be a float"))?;
        let mut shot = base.clone();
        overlay(&mut shot, &o);
        let shot: Shot = shot.try_into().map_err(|e| format!("{label}: {e}"))?;
        shot.check().map_err(|e| format!("{label}: {e}"))?;
        if out.iter().any(|x| x.0 == label) {
            return Err(format!("label {label:?} appears twice"));
        }
        out.push((label, weight, shot));
    }
    weighed(out)
}

/// The members of `ns-surf`'s ensemble on a base shot. `layers`: directory of
/// solved hydrogen layers, for the members that have one.
pub fn posterior(base: &Shot, stars: &[ns_surf::ensemble::StarParams], layers: Option<&Path>) -> Result<Vec<(String, f64, Shot)>, String> {
    if stars.is_empty() {
        return Err("ns-surf's ensemble table is empty in this build".into());
    }
    let sum: f64 = stars.iter().map(|p| p.weight).sum();
    let member = |p: &ns_surf::ensemble::StarParams| {
        let shot = Shot { label: format!("{}, {}", base.label, p.label), star: crate::surface::star_spec(p, &base.star, layers)?, ..base.clone() };
        shot.check().map_err(|e| format!("{}: {e}", p.label))?;
        // The table prints weights with few digits; it checks their sum itself.
        Ok((p.label.clone(), p.weight / sum, shot))
    };
    weighed(stars.iter().map(member).collect::<Result<_, String>>()?)
}

fn weighed(out: Vec<(String, f64, Shot)>) -> Result<Vec<(String, f64, Shot)>, String> {
    let sum: f64 = out.iter().map(|m| m.1).sum();
    if !((sum - 1.0).abs() < 1e-9) || out.iter().any(|m| !(m.1 >= 0.0)) {
        return Err(format!("ensemble weights add up to {sum}"));
    }
    Ok(out)
}

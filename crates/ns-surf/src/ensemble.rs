//! The product (`pipeline.surface-parameters`): labelled, weighted stars, and
//! the radiance that leaves any point of them. See `API.md`.

use crate::Stokes;
use crate::atmos::{HARD, LayerTable, TABLE_Y};
use crate::condensed::*;
use crate::consts::*;
use crate::layer::*;
use crate::star::*;
use crate::surfaces::*;
use crate::tmap::MapKind;
use ns_micro::vacuum::vacuum;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ModelKind {
    /// Planck radiation of the local temperature.
    Blackbody,
    /// Bare condensed iron.
    Condensed { ions: Ions, eta_rho: f64 },
    /// Isothermal ionised hydrogen of column `y` (g/cm^2) over condensed iron.
    ThinH { ions: Ions, eta_rho: f64, y: f64 },
    /// Ionised hydrogen in radiative equilibrium over condensed iron, column
    /// `atmos::TABLE_Y[column]` at gravity `atmos::TABLE_G`; T_s is T_eff.
    /// Needs the solved table: `Star::with_table`.
    HydrogenRe { ions: Ions, column: usize },
}

/// One labelled, weighted parameter set of the ensemble.
#[derive(Clone, Debug)]
pub struct StarParams {
    pub label: String,
    /// sums to 1 over the ensemble
    pub weight: f64,
    pub mass_g: f64,
    pub radius_cm: f64,
    pub distance_cm: f64,
    /// polar field of the GR dipole, G, and local T_s at the magnetic pole, K
    pub b_pole: f64,
    pub t_pole: f64,
    pub map: MapKind,
    /// spin axis to magnetic axis, spin axis to the line of sight to Earth
    pub obliquity: f64,
    pub inclination: f64,
    pub model: ModelKind,
    /// interstellar, not applied by `radiance`: 1/cm^2 and mag
    pub n_h: f64,
    pub a_v: f64,
    /// chi^2 against LETG, pn, HST, pulse and priors, and the HST part
    pub chi2: f64,
    pub chi2_hst: f64,
}

/// Local state of a surface point.
#[derive(Clone, Copy, Debug)]
pub struct Patch {
    pub t_s: f64,
    pub b: f64,
    /// unit field direction, star axes
    pub b_hat: [f64; 3],
    /// field to outward normal, [0, pi]
    pub theta_bn: f64,
    /// magnetic colatitude, [0, pi]
    pub theta_b: f64,
    pub g_s: f64,
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// A star ready to radiate. Immutable, `Send + Sync`.
pub struct Star {
    pub p: StarParams,
    pub geom: Geometry,
    layer: Option<Arc<ThinLayer>>,
    table: Option<Arc<LayerTable>>,
}

impl Star {
    /// A star covered by hydrogen in radiative equilibrium.
    pub fn with_table(p: &StarParams, table: Arc<LayerTable>) -> Star {
        let ModelKind::HydrogenRe { ions, column } = p.model else { panic!("Star::with_table: {:?} needs no table", p.model) };
        assert!(column < TABLE_Y.len(), "Star: column {column}");
        let want = Condensed::iron(ions, 1.0).label_text();
        assert_eq!(table.base, want, "Star::with_table: wrong base");
        Star { table: Some(table), ..Star::build(p) }
    }
    pub fn new(p: &StarParams) -> Star {
        assert!(!matches!(p.model, ModelKind::HydrogenRe { .. }), "Star::new: {:?} needs `with_table`", p.model);
        Star::build(p)
    }
    fn build(p: &StarParams) -> Star {
        assert!(p.t_pole > 1e5 && p.t_pole < 1e7, "Star: T_pole = {} K", p.t_pole);
        let layer = match p.model {
            ModelKind::ThinH { ions, eta_rho, y } => {
                // the layer is tabulated at gravity G_REF; depth goes as g y^2
                let body = Body::new(p.mass_g, p.radius_cm);
                let g = G_NEWTON * p.mass_g / p.radius_cm.powi(2) * body.one_plus_z;
                Some(Arc::new(ThinLayer::new(Condensed::iron(ions, eta_rho), &[y * (g / G_REF).sqrt()])))
            }
            _ => None,
        };
        Star { p: p.clone(), geom: Geometry::new(Body::new(p.mass_g, p.radius_cm)), layer, table: None }
    }

    pub fn magnetic_axis(&self, phi_rot: f64) -> [f64; 3] {
        let (sa, ca) = self.p.obliquity.sin_cos();
        [sa * phi_rot.cos(), sa * phi_rot.sin(), ca]
    }

    pub fn patch(&self, n: [f64; 3], phi_rot: f64) -> Patch {
        assert!((dot3(n, n) - 1.0).abs() < 1e-9, "Star::patch: |n| = {}", dot3(n, n).sqrt());
        let m = self.magnetic_axis(phi_rot);
        let c = dot3(m, n).clamp(-1.0, 1.0);
        let a = self.geom.a_dip;
        let bv: [f64; 3] = std::array::from_fn(|q| c * n[q] + a * (c * n[q] - m[q]));
        let b = dot3(bv, bv).sqrt();
        let b_hat = bv.map(|x| x / b);
        let body = &self.geom.body;
        Patch {
            t_s: self.p.t_pole * self.p.map.t_rel(c, a),
            b: self.p.b_pole * b,
            b_hat,
            theta_bn: dot3(b_hat, n).clamp(-1.0, 1.0).acos(),
            theta_b: c.acos(),
            g_s: G_NEWTON * self.p.mass_g / self.p.radius_cm.powi(2) * body.one_plus_z,
        }
    }

    /// Stokes radiance leaving the surface in the static rest frame, for all
    /// `nu`. `k` is the photon direction in the local frame, in star axes.
    pub fn radiance_spectrum(&self, n: [f64; 3], k: [f64; 3], phi_rot: f64, nu: &[f64], out: &mut [Stokes]) {
        assert_eq!(nu.len(), out.len(), "Star::radiance_spectrum: lengths differ");
        let q = self.patch(n, phi_rot);
        let mu = dot3(n, k);
        assert!(mu > 0.0 && mu <= 1.0 + 1e-9, "Star::radiance: k.n = {mu} outside (0, 1]");
        let mu = mu.min(1.0);
        let cb = q.theta_bn.cos();
        let bt: [f64; 3] = std::array::from_fn(|i| q.b_hat[i] - cb * n[i]);
        let phi = dot3(n, cross(bt, k)).atan2(dot3(bt, k));
        match self.p.model {
            ModelKind::Blackbody => nu.iter().zip(out).for_each(|(v, o)| *o = Stokes::unpolarised(planck_nu(*v, q.t_s))),
            ModelKind::Condensed { ions, eta_rho } => {
                let s = Condensed::iron(ions, eta_rho).surface(q.b);
                nu.iter().zip(out).for_each(|(v, o)| *o = s.emission(*v, q.t_s, mu, q.theta_bn, phi));
            }
            ModelKind::HydrogenRe { column, .. } => {
                let tab = self.table.as_ref().unwrap();
                let mut m = vec![0.0; TABLE_Y.len() * nu.len() * 2];
                tab.modes(nu, &[q.t_s], q.b, q.theta_bn, mu, phi, &mut m);
                let b = field_in_wave_frame(q.theta_bn, phi);
                let chi = (b[0] * mu - b[2] * (1.0 - mu * mu).sqrt()).atan2(b[1]);
                for (e, (v, o)) in nu.iter().zip(out).enumerate() {
                    let j = &m[(column * nu.len() + e) * 2..][..2];
                    let qb = j[1] - j[0];
                    *o = Stokes { i: j[0] + j[1], q: qb * (2.0 * chi).cos(), u: qb * (2.0 * chi).sin(), v: 0.0 }.scale(planck_nu(*v, HARD[column] * q.t_s));
                }
            }
            ModelKind::ThinH { .. } => {
                let l = self.layer.as_ref().unwrap();
                let s = l.base.surface(q.b);
                let vac = vacuum(q.b);
                let (st, ct) = q.theta_bn.sin_cos();
                let sm = (1.0 - mu * mu).sqrt();
                let (up_c, in_c) = (mu * ct + sm * st * phi.cos(), -mu * ct + sm * st * phi.cos());
                // projected field of the outgoing ray in (s, p)
                let b = field_in_wave_frame(q.theta_bn, phi);
                let chi = (b[0] * mu - b[2] * sm).atan2(b[1]);
                let (mut up, mut down) = (vec![], vec![]);
                for (v, o) in nu.iter().zip(out) {
                    let r = mode_reflectivity(&s.reflect(*v, mu, q.theta_bn, phi), mu, q.theta_bn, phi);
                    l.depths(*v, q.t_s, q.b, &vac, up_c, &mut up);
                    l.depths(*v, q.t_s, q.b, &vac, in_c, &mut down);
                    let j: [f64; 2] = std::array::from_fn(|a| 0.5 * (1.0 - (0..2).map(|c| (-(up[0][a] + down[0][c]) / mu).exp() * r[a][c]).sum::<f64>()));
                    let (i, qb) = (j[0] + j[1], j[1] - j[0]);
                    *o = Stokes { i, q: qb * (2.0 * chi).cos(), u: qb * (2.0 * chi).sin(), v: 0.0 }.scale(planck_nu(*v, q.t_s));
                }
            }
        }
    }
    pub fn radiance(&self, n: [f64; 3], k: [f64; 3], phi_rot: f64, nu: f64) -> Stokes {
        let mut o = [Stokes::default()];
        self.radiance_spectrum(n, k, phi_rot, &[nu], &mut o);
        o[0]
    }

    /// Unabsorbed F_nu at Earth at one rotation phase, by quadrature over the
    /// whole lensed disc with `radiance_spectrum` itself.
    pub fn earth_spectrum(&self, phi_rot: f64, nu_obs: &[f64], out: &mut [f64], n_mu: usize) {
        let opz = self.geom.body.one_plus_z;
        let loc: Vec<f64> = nu_obs.iter().map(|v| v * opz).collect();
        let (si, ci) = self.p.inclination.sin_cos();
        let (z, x) = ([si, 0.0, ci], [ci, 0.0, -si]);
        let y = cross(z, x);
        out.fill(0.0);
        let mut st = vec![Stokes::default(); nu_obs.len()];
        let np = 3 * n_mu;
        for (mu, w) in crate::quad::gauss_on(n_mu, 0.0, 1.0) {
            let (sp, cp) = self.geom.lens.psi(mu).sin_cos();
            let sm = (1.0 - mu * mu).sqrt();
            for j in 0..np {
                let (sf, cf) = (2.0 * std::f64::consts::PI * (j as f64 + 0.5) / np as f64).sin_cos();
                let n: [f64; 3] = std::array::from_fn(|q| sp * (cf * x[q] + sf * y[q]) + cp * z[q]);
                let k: [f64; 3] = std::array::from_fn(|q| mu * n[q] + sm * (z[q] - cp * n[q]) / sp);
                self.radiance_spectrum(n, k, phi_rot, &loc, &mut st);
                let g = w * mu * 2.0 * std::f64::consts::PI / np as f64;
                out.iter_mut().zip(&st).for_each(|(o, s)| *o += g * s.i);
            }
        }
        let dil = (self.geom.body.r_inf() / self.p.distance_cm).powi(2) / opz.powi(3);
        out.iter_mut().for_each(|o| *o *= dil);
    }
}

/// The committed ensemble table, written by `bin/ensemble`.
const TABLE: &str = include_str!("../data/ensemble.tsv");

pub fn ensemble() -> Vec<StarParams> {
    parse(TABLE)
}

/// Columns: label weight M/Msun R/km d/pc B_pole/G T_pole/K map p1 p2
/// inclination obliquity surface eta_rho y N_H A_V chi2 chi2_hst.
pub fn parse(text: &str) -> Vec<StarParams> {
    let out: Vec<StarParams> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 19, "ensemble table: {l}");
            let v = |i: usize| f[i].parse::<f64>().unwrap_or_else(|e| panic!("ensemble table, column {i} of {l}: {e}"));
            let map = match f[7] {
                "uniform" => MapKind::Uniform,
                "tube" => MapKind::FluxTube { depth: v(8), chi: v(9) },
                "slab" => MapKind::Slab { chi: v(9) },
                "caps" => MapKind::Caps { edge: v(8), cold: v(9) },
                m => panic!("ensemble table: map {m}"),
            };
            let ions = if f[12].starts_with("fixed") { Ions::Fixed } else { Ions::Free };
            let model = match f[12] {
                "blackbody" => ModelKind::Blackbody,
                "free" | "fixed" => ModelKind::Condensed { ions, eta_rho: v(13) },
                "free+H" | "fixed+H" => ModelKind::ThinH { ions, eta_rho: v(13), y: v(14) },
                // the column is named by its table value at gravity TABLE_G
                "free+HRE" | "fixed+HRE" => {
                    let column = TABLE_Y.iter().position(|y| (y / v(14) - 1.0).abs() < 1e-3).unwrap_or_else(|| panic!("ensemble table: column {} not in {TABLE_Y:?}", v(14)));
                    ModelKind::HydrogenRe { ions, column }
                }
                m => panic!("ensemble table: surface {m}"),
            };
            StarParams {
                label: f[0].into(),
                weight: v(1),
                mass_g: v(2) * GM_SUN / G_NEWTON,
                radius_cm: v(3) * 1e5,
                distance_cm: v(4) * PARSEC,
                b_pole: v(5),
                t_pole: v(6),
                map,
                inclination: v(10),
                obliquity: v(11),
                model,
                n_h: v(15),
                a_v: v(16),
                chi2: v(17),
                chi2_hst: v(18),
            }
        })
        .collect();
    let sum: f64 = out.iter().map(|p| p.weight).sum();
    assert!(out.is_empty() || (sum - 1.0).abs() < 1e-3, "ensemble weights sum to {sum}");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(model: ModelKind, map: MapKind) -> StarParams {
        StarParams {
            label: "test".into(),
            weight: 1.0,
            mass_g: 1.4 * GM_SUN / G_NEWTON,
            radius_cm: 1.3e6,
            distance_cm: 123.0 * PARSEC,
            b_pole: 2e13,
            t_pole: 8e5,
            map,
            obliquity: 0.4,
            inclination: 0.9,
            model,
            n_h: 1e20,
            a_v: 0.07,
            chi2: 0.0,
            chi2_hst: 0.0,
        }
    }

    #[test]
    fn a_uniform_blackbody_star_gives_the_textbook_flux() {
        let s = Star::new(&params(ModelKind::Blackbody, MapKind::Uniform));
        let nu = [6e14, 1e17];
        let mut f = [0.0; 2];
        s.earth_spectrum(0.3, &nu, &mut f, 12);
        for (f, v) in f.iter().zip(nu) {
            let want = std::f64::consts::PI * planck_nu(v, 8e5 / s.geom.body.one_plus_z) * (s.geom.body.r_inf() / (123.0 * PARSEC)).powi(2);
            println!("nu {v:.1e}: pi B(T_inf) (R_inf/d)^2 = {want:.12e}, disc of `radiance` {f:.12e}, tol 1e-12");
            assert!((f / want - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn product_and_inference_paths_agree() {
        // the same star through StarKernel (used by the fits) and through
        // Star::radiance_spectrum (used by the renderer)
        use crate::engine::*;
        use crate::kernel::*;
        let nu: Vec<f64> = [0.003, 0.2, 0.35].iter().map(|e| kev_to_hz(*e)).collect();
        let map = MapKind::FluxTube { depth: 0.004, chi: 0.01 };
        let p = params(ModelKind::Condensed { ions: Ions::Free, eta_rho: 1.0 }, map);
        let s = Star::new(&p);
        let k = StarKernel::new(&s.geom, p.b_pole, &nu, &Condensed::iron(Ions::Free, 1.0), 16, 24);
        let mut m = vec![0.0; L_EVEN * 3];
        k.moments(p.t_pole, map, s.geom.a_dip, &mut m);
        for phase in [0.0, 1.9] {
            let cz = cos_zeta(p.inclination, p.obliquity, phase);
            let l = legendre_even(cz);
            let mut f = [0.0; 3];
            s.earth_spectrum(phase, &nu, &mut f, 20);
            for i in 0..3 {
                let got: f64 = (0..L_EVEN).map(|a| l[a] * m[a * 3 + i]).sum::<f64>() * (s.geom.body.r_inf() / p.distance_cm).powi(2);
                println!("phase {phase}, {:.3} keV: renderer path {:.5e} fit path {got:.5e} ratio-1 {:+.1e} tol 1e-2", hz_to_kev(nu[i]), f[i], got / f[i] - 1.0);
                assert!((got / f[i] - 1.0).abs() < 1e-2);
            }
        }
    }

    #[test]
    fn stokes_are_physical_and_the_thin_layer_has_its_limits() {
        let n = [0.6f64.sin(), 0.0, 0.6f64.cos()];
        let k = { let v = [0.3, 0.5, 0.8f64]; let l = dot3(v, v).sqrt(); v.map(|x| x / l) };
        let map = MapKind::Uniform;
        let nu = [6e14, 7e16];
        let run = |m: ModelKind| { let mut o = [Stokes::default(); 2]; Star::new(&params(m, map)).radiance_spectrum(n, k, 0.7, &nu, &mut o); o };
        let bare = run(ModelKind::Condensed { ions: Ions::Free, eta_rho: 1.0 });
        let thin = run(ModelKind::ThinH { ions: Ions::Free, eta_rho: 1.0, y: 1e-9 });
        let thick = run(ModelKind::ThinH { ions: Ions::Free, eta_rho: 1.0, y: 1e5 });
        for i in 0..2 {
            let b = planck_nu(nu[i], 8e5);
            println!("nu {:.0e}: bare I,Q,U,V/B = {:.6} {:+.6} {:+.6} {:+.6}; y -> 0: {:.6} {:+.6} {:+.6}; y -> infinity: {:.6}", nu[i], bare[i].i / b, bare[i].q / b, bare[i].u / b, bare[i].v / b, thin[i].i / b, thin[i].q / b, thin[i].u / b, thick[i].i / b);
            let s = bare[i];
            assert!(s.q * s.q + s.u * s.u + s.v * s.v <= s.i * s.i * (1.0 + 1e-9));
            assert!((thin[i].i / s.i - 1.0).abs() < 1e-5 && (thick[i].i / b - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn the_committed_table_parses() {
        let e = ensemble();
        println!("{} members, weights sum to {:.6}", e.len(), e.iter().map(|p| p.weight).sum::<f64>());
        for p in &e {
            if !matches!(p.model, ModelKind::HydrogenRe { .. }) {
                Star::new(p);
            }
        }
    }
}

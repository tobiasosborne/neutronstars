//! The magnetised star of `ns-surf` behind the renderer's `SurfaceRadiance`,
//! and its ensemble as shots.

use crate::shot::*;
use std::path::Path;
use ns_core::cgs;
use ns_render::math::*;
use ns_core::spectral::planck_nu;
use ns_render::surface::HeatMap;
use ns_render::{Provenance, SurfaceRadiance};
use ns_surf::Stokes;
use ns_surf::atmos::{LayerTable, TABLE_Y};
use ns_surf::condensed::{CondensedSurface, Ions};
use ns_surf::ensemble::{ModelKind, Star, StarParams};
use ns_surf::surfaces::Condensed;
use ns_surf::tmap::MapKind;

/// The limb nodes of the disc grid ask for mu = 0, where `ns-surf` defines the
/// radiance only as a limit. They get this mu instead; every emissivity here is
/// analytic in mu, so the difference is of this order.
pub const MU_GRAZING: f64 = 1e-9;
/// Lowest mu in `ns-surf`'s table of hydrogen layers. The disc below it is
/// 1.6e-5 of the image, 0.004 px wide at a limb radius of 500 px, and takes the
/// radiance at this mu.
const MU_LAYER: f64 = 0.004 * (1.0 + 1e-9);

/// Emissivity table: magnetic colatitude, emission cosine, azimuth, frequency.
/// Colatitude is 90 deg (1 -+ w^2) with w uniform in each hemisphere: matter at
/// the cold equator changes over a degree. The cosine is (1 - t^2)^2/(1 + t^2)^2
/// as in the renderer's grid, the azimuth is periodic.
#[derive(Clone, Copy, Debug)]
pub struct Nodes {
    pub hemisphere: usize,
    pub t: usize,
    pub phi: usize,
    pub per_e_fold: usize,
}

impl Default for Nodes {
    fn default() -> Self {
        Nodes { hemisphere: 21, t: 49, phi: 32, per_e_fold: 8 }
    }
}

pub struct Magnetised {
    pub star: Star,
    n: Nodes,
    mu_min: f64,
    ln_nu0: f64,
    dln_nu: f64,
    n_nu: usize,
    /// Stokes over B_nu(T), [side][w][t][phi][nu].
    table: Vec<[f32; 4]>,
    label: String,
    truth: Vec<&'static str>,
    data: Vec<(String, String)>,
}

fn ions(k: IonSpec) -> Ions {
    match k {
        IonSpec::Free => Ions::Free,
        IonSpec::Fixed => Ions::Fixed,
    }
}

/// The parameters of `ns-surf` for a shot; `None` for a plain black body.
/// Interstellar columns, distance and fit quality play no part up close.
pub fn params(s: &StarSpec) -> Option<StarParams> {
    let SurfaceSpec::Magnetised { b_pole_g, t_pole_k, obliquity_deg, map, ref matter } = s.surface else { return None };
    Some(StarParams {
        label: "shot".into(),
        weight: 1.0,
        // The renderer knows GM; ns-surf divides it out again with the same G.
        mass_g: s.m_star_n * cgs::GM_SUN_N / ns_surf::consts::G_NEWTON,
        radius_cm: s.radius_km * 1e5,
        distance_cm: f64::NAN,
        b_pole: b_pole_g,
        t_pole: t_pole_k,
        map: match map {
            MapSpec::Uniform => MapKind::Uniform,
            MapSpec::Slab { chi } => MapKind::Slab { chi },
            MapSpec::FluxTube { depth, chi } => MapKind::FluxTube { depth, chi },
            MapSpec::Caps { edge, cold } => MapKind::Caps { edge, cold },
        },
        obliquity: obliquity_deg.to_radians(),
        inclination: s.inclination_deg.to_radians(),
        model: match *matter {
            MatterSpec::BlackBody => ModelKind::Blackbody,
            MatterSpec::CondensedIron { ions: k, eta_rho } => ModelKind::Condensed { ions: ions(k), eta_rho },
            MatterSpec::ThinHydrogen { ions: k, eta_rho, y_g_cm2 } => ModelKind::ThinH { ions: ions(k), eta_rho, y: y_g_cm2 },
            MatterSpec::HydrogenLayer { ions: k, y_g_cm2, .. } => {
                let column = TABLE_Y.iter().position(|y| *y == y_g_cm2);
                ModelKind::HydrogenRe { ions: ions(k), column: column.unwrap_or_else(|| panic!("hydrogen column {y_g_cm2} g/cm^2 is none of {TABLE_Y:?}")) }
            }
        },
        n_h: 0.0,
        a_v: 0.0,
        chi2: f64::NAN,
        chi2_hst: f64::NAN,
    })
}

/// The star of a shot that has the parameters of an ensemble member. The
/// rotation period and the position angle of the spin axis are not theirs.
pub fn star_spec(p: &StarParams, base: &StarSpec, layers: Option<&Path>) -> Result<StarSpec, String> {
    let back = |k: Ions| if k == Ions::Free { IonSpec::Free } else { IonSpec::Fixed };
    Ok(StarSpec {
        m_star_n: p.mass_g * ns_surf::consts::G_NEWTON / cgs::GM_SUN_N,
        radius_km: p.radius_cm / 1e5,
        inclination_deg: p.inclination.to_degrees(),
        surface: SurfaceSpec::Magnetised {
            b_pole_g: p.b_pole,
            t_pole_k: p.t_pole,
            obliquity_deg: p.obliquity.to_degrees(),
            map: match p.map {
                MapKind::Uniform => MapSpec::Uniform,
                MapKind::Slab { chi } => MapSpec::Slab { chi },
                MapKind::FluxTube { depth, chi } => MapSpec::FluxTube { depth, chi },
                MapKind::Caps { edge, cold } => MapSpec::Caps { edge, cold },
            },
            matter: match p.model {
                ModelKind::Blackbody => MatterSpec::BlackBody,
                ModelKind::Condensed { ions, eta_rho } => MatterSpec::CondensedIron { ions: back(ions), eta_rho },
                ModelKind::ThinH { ions, eta_rho, y } => MatterSpec::ThinHydrogen { ions: back(ions), eta_rho, y_g_cm2: y },
                ModelKind::HydrogenRe { ions, column } => MatterSpec::HydrogenLayer {
                    ions: back(ions),
                    y_g_cm2: TABLE_Y[column],
                    layers: layers.ok_or(format!("{} needs layers = \"directory of solved hydrogen layers\"", p.label))?.into(),
                },
            },
        },
        ..base.clone()
    })
}

/// Weights of the 6-point Lagrange polynomial at `u` on nodes 0..n, and the
/// first node. Periodic axes pass `n = None` and wrap the indices.
#[inline(always)]
fn six(u: f64, n: Option<usize>) -> (isize, [f32; 6]) {
    let i = u.floor() as isize - 2;
    let i = n.map_or(i, |n| i.clamp(0, n as isize - 6));
    let x = u - i as f64;
    const D: [f64; 6] = [-120.0, 24.0, -12.0, 12.0, -24.0, 120.0];
    (i, std::array::from_fn(|k| (0..6).filter(|j| *j != k).map(|j| x - j as f64).product::<f64>() as f32 / D[k] as f32))
}

impl Magnetised {
    /// `nu`: lowest and highest frequency in the star's rest frame.
    pub fn new(s: &StarSpec, nu: (f64, f64), n: Nodes) -> Option<Magnetised> {
        let p = params(s)?;
        let SurfaceSpec::Magnetised { map, ref matter, .. } = s.surface else { unreachable!() };
        let mut truth = vec![
            "rt.planck-function-bnu", "surface.py01-gr-dipole-magnitude", "surface.py01-gr-dipole-field-angle", "surface.py01-gr-dipole-a-of-x",
            "surface.ws83-gr-dipole-components", "surface.field-colatitude-from-geometry", "eos.surface-gravity",
        ];
        if matches!(map, MapSpec::Slab { .. }) {
            truth.extend(["surface.gh83-temperature-distribution", "surface.gh83-dipole-field-inclination"]);
        }
        let iron = ["rt.cond-kirchhoff-law", "rt.cond-dielectric-tensor-condensed", "rt.cond-surface-density-ion-sphere", "rt.cond-damping-rates-golden-rule", "rt.cond-approx-planar-patch"];
        let mut of = |k: IonSpec| {
            truth.extend(iron);
            truth.push(if k == IonSpec::Free { "rt.cond-approx-free-ions" } else { "rt.cond-approx-fixed-ions" });
        };
        match *matter {
            MatterSpec::BlackBody => truth.push("surface.gh83-approx-blackbody-emission"),
            MatterSpec::CondensedIron { ions, .. } => of(ions),
            MatterSpec::ThinHydrogen { ions, .. } => {
                of(ions);
                truth.push("rt.cond-isothermal-layer");
            }
            MatterSpec::HydrogenLayer { ions, .. } => {
                of(ions);
                truth.push("rt.cond-inner-bc");
            }
        }
        let mut data = vec![];
        let star = match matter {
            MatterSpec::HydrogenLayer { ions, layers, .. } => {
                let name = if *ions == IonSpec::Free { "free" } else { "fixed" };
                let mut files: Vec<_> = std::fs::read_dir(layers).unwrap_or_else(|e| panic!("{}: {e}", layers.display())).map(|f| f.unwrap().path()).collect();
                files.retain(|f| f.extension().is_some_and(|e| e == "slab") && f.file_stem().unwrap().to_string_lossy().starts_with(name));
                files.sort();
                data = files.iter().map(|f| (f.display().to_string(), crate::hash::file(f).unwrap_or_else(|e| panic!("{e}")))).collect();
                Star::with_table(&p, std::sync::Arc::new(LayerTable::load(layers, name)))
            }
            _ => Star::new(&p),
        };
        let span = (nu.1 / nu.0).ln();
        assert!(span >= 0.0 && n.hemisphere >= 6 && n.t >= 6 && n.phi >= 6, "emissivity table over {nu:?} Hz with {n:?}");
        let n_nu = ((span * n.per_e_fold as f64).ceil() as usize + 1).max(6);
        let dln_nu = span.max(1e-3) / (n_nu - 1) as f64;
        let mut m = Magnetised {
            mu_min: if matches!(matter, MatterSpec::HydrogenLayer { .. }) { MU_LAYER } else { MU_GRAZING },
            star, n, ln_nu0: nu.0.ln(), dln_nu, n_nu, table: vec![], truth, data,
            label: format!("ns-surf: dipole B_pole = {:e} G, T_pole = {} K, map {:?}, matter {:?}", p.b_pole, p.t_pole, p.map, p.model),
        };
        m.table = m.fill();
        Some(m)
    }

    fn fill(&self) -> Vec<[f32; 4]> {
        use rayon::prelude::*;
        use std::f64::consts::PI;
        let g = self.n;
        let nu: Vec<f64> = (0..self.n_nu).map(|i| (self.ln_nu0 + i as f64 * self.dln_nu).exp()).collect();
        let magnetic = self.star.magnetic_axis(0.0);
        let e = unit(cross(magnetic, if magnetic[0].abs() < 0.8 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
        // Normal and southward tangent of each colatitude, off the exact pole
        // and equator, where directions degenerate.
        let rows: Vec<(V3, V3)> = (0..2 * g.hemisphere)
            .map(|k| {
                let w = (k % g.hemisphere) as f64 / (g.hemisphere - 1) as f64;
                let c = (0.5 * PI * w * w).clamp(1e-7, 0.5 * PI - 1e-7).sin() * [1.0, -1.0][k / g.hemisphere];
                let r = (1.0 - c * c).sqrt();
                (unit(comb(magnetic, c, e, r)), unit(comb(e, c, magnetic, -r)))
            })
            .collect();
        // `radiance_spectrum` works out the state of the metal in every call,
        // 0.5 ms that depend on the field alone: here once per colatitude.
        let iron: Vec<Option<CondensedSurface>> = rows
            .par_iter()
            .map(|(n, _)| match self.star.p.model {
                ModelKind::Condensed { ions, eta_rho } => Some(Condensed::iron(ions, eta_rho).surface(self.star.patch(*n, 0.0).b)),
                _ => None,
            })
            .collect();
        (0..2 * g.hemisphere * g.t)
            .into_par_iter()
            .flat_map_iter(|k| {
                let (row, t) = (k / g.t, (k % g.t) as f64 / (g.t - 1) as f64);
                let (n, south) = rows[row];
                let q = self.star.patch(n, 0.0);
                // Off the normal, where the azimuth of the ray degenerates.
                let mu = ((1.0 - t * t) / (1.0 + t * t)).powi(2).clamp(self.mu_min, 1.0 - 1e-12);
                let mut st = vec![Stokes::default(); nu.len()];
                let mut out = Vec::with_capacity(g.phi * nu.len());
                for f in 0..g.phi {
                    let (sf, cf) = (2.0 * PI * f as f64 / g.phi as f64).sin_cos();
                    let k = comb(n, mu, comb(south, cf, cross(n, south), sf), (1.0 - mu * mu).sqrt());
                    if let Some(s) = &iron[row] {
                        let bt = comb(q.b_hat, 1.0, n, -dot(q.b_hat, n));
                        let phi = dot(n, cross(bt, k)).atan2(dot(bt, k));
                        nu.iter().zip(&mut st).for_each(|(v, o)| *o = s.emission(*v, q.t_s, mu, q.theta_bn, phi));
                    } else {
                        self.star.radiance_spectrum(n, k, 0.0, &nu, &mut st);
                    }
                    out.extend(nu.iter().zip(&st).map(|(nu, s)| [s.i, s.q, s.u, s.v].map(|v| (v / planck_nu(*nu, q.t_s)) as f32)));
                }
                out
            })
            .collect()
    }

    /// First table row and weights for magnetic cosine `c`.
    #[inline(always)]
    fn colatitude(&self, c: f64) -> (usize, [f32; 6]) {
        // sin(angle from the equator) = |c|.
        let w = (c.abs().min(1.0).asin() / (0.5 * std::f64::consts::PI)).sqrt() * (self.n.hemisphere - 1) as f64;
        let (i, w) = six(w, Some(self.n.hemisphere));
        ((c < 0.0) as usize * self.n.hemisphere + i as usize, w)
    }

    /// Straight from `ns-surf`, without the table.
    pub fn direct(&self, n: V3, k: V3, phi_rot: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        let mu = dot(n, k);
        assert!(mu > -1e-9, "photon enters the surface: mu = {mu}");
        // At the pole and in the normal direction the azimuth is free.
        let k = if mu < self.mu_min { let mu = self.mu_min * (1.0 + 1e-9); comb(n, mu, unit(comb(k, 1.0, n, -dot(n, k))), (1.0 - mu * mu).sqrt()) } else { k };
        let mut st = vec![Stokes::default(); nu.len()];
        self.star.radiance_spectrum(n, k, phi_rot, nu, &mut st);
        for (o, s) in out.iter_mut().zip(&st) {
            *o = [s.i, s.q, s.u, s.v];
        }
    }
}

impl SurfaceRadiance for Magnetised {
    fn source(&self) -> Provenance {
        Provenance { data: self.data.clone(), ..Provenance::new(&self.label, &self.truth) }
    }
    fn heat(&self, phi_rot: f64) -> Option<HeatMap<'_>> {
        let (p, a) = (&self.star.p, self.star.geom.a_dip);
        Some(HeatMap { axis: self.star.magnetic_axis(phi_rot), t: Box::new(move |c| p.t_pole * p.map.t_rel(c, a)) })
    }
    fn radiance(&self, n: V3, k: V3, phi_rot: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        use std::f64::consts::PI;
        let axis = self.star.magnetic_axis(phi_rot);
        let c = dot(axis, n).clamp(-1.0, 1.0);
        let mu = dot(n, k).clamp(0.0, 1.0);
        let g = self.n;
        let (row, ww) = self.colatitude(c);
        let t = (1.0 - mu).sqrt() / (1.0 + mu.sqrt()) * (g.t - 1) as f64;
        // Azimuth of k from the southward tangent: south = (c n - axis)/sin.
        let south = comb(n, c, axis, -1.0);
        let f = dot(k, cross(n, south)).atan2(dot(k, south)).rem_euclid(2.0 * PI) / (2.0 * PI) * g.phi as f64;
        let ((it, mut wt), (jf, wf)) = (six(t, Some(g.t)), six(f, None));
        if t > (g.t - 2) as f64 {
            // Between the last node (mu = 4e-4) and the limb: linear in mu, as
            // grazing emission is. A polynomial through a value of zero would
            // swing below it.
            let e = 1.0 - 1.0 / (g.t - 1) as f64;
            let k = (mu / ((1.0 - e * e) / (1.0 + e * e)).powi(2)) as f32;
            wt = [0.0, 0.0, 0.0, 0.0, k, 1.0 - k];
        }
        let ts = self.star.p.t_pole * self.star.p.map.t_rel(c, self.star.geom.a_dip);
        // One sum over the directions for every frequency node, then the bands.
        let mut line = vec![[0f32; 4]; self.n_nu];
        for (a, wa) in ww.iter().enumerate() {
            for (b, wb) in wt.iter().enumerate() {
                for (d, wd) in wf.iter().enumerate() {
                    let j = (jf + d as isize).rem_euclid(g.phi as isize) as usize;
                    let base = (((row + a) * g.t + it as usize + b) * g.phi + j) * self.n_nu;
                    let k = wa * wb * wd;
                    for (o, v) in line.iter_mut().zip(&self.table[base..base + self.n_nu]) {
                        *o = std::array::from_fn(|q| v[q].mul_add(k, o[q]));
                    }
                }
            }
        }
        for (nu, o) in nu.iter().zip(out) {
            let u = (nu.ln() - self.ln_nu0) / self.dln_nu;
            assert!(u > -1e-6 && u < (self.n_nu - 1) as f64 + 1e-6, "{nu:e} Hz is outside the emissivity table, {:e} to {:e} Hz", self.ln_nu0.exp(), (self.ln_nu0 + self.dln_nu * (self.n_nu - 1) as f64).exp());
            let (iu, wu) = six(u, Some(self.n_nu));
            let mut s = [0f32; 4];
            for (v, w) in line[iu as usize..].iter().zip(wu) {
                (0..4).for_each(|q| s[q] = v[q].mul_add(w, s[q]));
            }
            let b = planck_nu(*nu, ts);
            *o = s.map(|v| v as f64 * b);
        }
    }
}

/// Limits of the surface model of this star, for the manifest.
pub fn limits(s: &StarSpec) -> Vec<String> {
    let SurfaceSpec::Magnetised { ref matter, .. } = s.surface else { return vec![] };
    let mut v = vec![match matter {
        MatterSpec::HydrogenLayer { .. } => format!("Below an emission cosine of {MU_LAYER:.4} the hydrogen layer radiates as at that cosine: ns-surf has no lower one."),
        _ => format!("Below an emission cosine of {MU_GRAZING:e} the surface radiates as at that cosine."),
    }];
    if matches!(matter, MatterSpec::ThinHydrogen { .. }) {
        v.push(THIN_H_LIMIT.into());
    }
    v
}
/// Measured by the audit (all rays of `tests/surface.rs`) and worklog
/// 2026-12-28-render.md, 2026-12-29 (by angle from the field).
pub const THIN_H_LIMIT: &str = "The emissivity table of thin hydrogen misses its bar of 1e-2: against ns-surf the rms error of the Stokes parameters over B_nu(T) is 2.9e-2, the largest 0.28. The layer is transparent only to rays close to the magnetic field or to its mirror image, and the table does not follow that: rms error of I 1.1e-1 within 0.05 rad of the field, 3.4e-2 from 0.05 to 0.1 rad, 3e-3 to 5e-3 beyond 0.2 rad.";

//! One star model from parameters to chi^2: shared by the fits, the sampler and
//! the ensemble writer.

use crate::condensed::Ions;
use crate::consts::*;
use crate::engine::*;
use crate::infer::*;
use crate::joint::*;
use crate::kernel::*;
use crate::star::*;
use crate::surfaces::*;
use crate::tmap::MapKind;
use rayon::prelude::*;
use std::path::Path;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum MapChoice {
    Uniform,
    /// T^4 = cos^2 + chi sin^2
    Slab,
    /// own flux-tube conduction
    Tube,
    /// phenomenological two-temperature caps
    Caps,
}

impl MapChoice {
    pub fn parse(s: &str) -> MapChoice {
        match s {
            "uniform" => MapChoice::Uniform,
            "slab" => MapChoice::Slab,
            "tube" => MapChoice::Tube,
            "caps" => MapChoice::Caps,
            _ => panic!("unknown map {s}"),
        }
    }
}

pub const NP: usize = 12;
/// Parameters: ln T_pole/K, M/Msun, R/km, d/pc, ln B_pole/1e12 G, log10 chi
/// (caps: 5 log10 T_cold/T_hot), log10 depth (caps: log10 cap fraction - 1.5),
/// N_H/1e20, A_V, inclination, obliquity, optical brightness of the layer.
pub const NAMES: [&str; NP] = ["lnT", "M", "R", "d", "lnB12", "lgchi", "lgL", "NH20", "AV", "i", "alpha", "fopt"];
pub const LO: [f64; NP] = [12.0, 1.0, 9.0, 80.0, 1.1, -5.0, -3.5, 0.0, 0.0, 0.0, 0.0, 0.0];
pub const HI: [f64; NP] = [14.5, 2.2, 16.0, 200.0, 4.6, 0.0, -1.5, 6.0, 0.25, 1.5708, 1.5708, 3.0];

/// Surface composition of one ensemble member.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Optical {
    /// the same surface emits at all energies
    Same,
    /// ideal thin layer: transparent in X-rays, a blackbody at the local
    /// surface temperature in the optical
    IdealLayer,
    /// as `IdealLayer`, times a free brightness factor
    FittedLayer,
}

pub fn opz_grid() -> Vec<f64> {
    (0..5).map(|i| 1.08 + 0.12 * i as f64).collect()
}
pub fn b_grid() -> Vec<f64> {
    (0..19).map(|i| 3e12 * (100.0f64 / 3.0).powf(i as f64 / 18.0) * (1.0 + 1e-9 * (i as f64 / 9.0 - 1.0))).collect()
}

/// Polar fields of the stars a layer table covers: B runs from B_pole down to
/// no less than B_pole / 2 at the equator. Steps of at most 0.2 in ln B.
pub fn polar_fields((lo, ratio, n): (f64, f64, usize)) -> Vec<f64> {
    let (a, b) = ((2.0 * lo).ln() + 1e-9, (lo * ratio.powi(n as i32 - 1)).ln() - 1e-9);
    assert!(b > a, "polar_fields: the table spans less than a factor 2 above {lo:e} G");
    let m = (((b - a) / 0.2).ceil() as usize).max(3);
    (0..=m).map(|i| (a + (b - a) * i as f64 / m as f64).exp()).collect()
}

/// Hydrogen columns of the layer family, g/cm^2 at gravity `layer::G_REF`.
pub const COLUMNS: [f64; 8] = [1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0];

fn cache_file(name: &str, cache: &Path) -> std::path::PathBuf {
    cache.join(format!("{name}_c{NC}_e2.kernel"))
}

/// Kernel grid of a named surface, cached in `cache`: "blackbody", "free",
/// "fixed", or "free@k" and "fixed@k" for an isothermal hydrogen layer of
/// column `COLUMNS[k]` over that base, or "re-free-partial@k" for a layer
/// in radiative equilibrium of column `atmos::TABLE_Y[k]`, from the solved table
/// in `cache/layers` (bin `layer_table`), or "patch-NAME": the spectrum of one
/// patch, `cache/patches/NAME.txt`, over the whole star.
pub fn grid(name: &str, j: &Joint, cache: &Path) -> KernelGrid {
    if let Some(g) = KernelGrid::load(&cache_file(name, cache)) {
        return g;
    }
    std::fs::create_dir_all(cache).expect("cache directory");
    let ions = |n: &str| match n {
        "free" => Ions::Free,
        "fixed" => Ions::Fixed,
        _ => panic!("unknown surface {n}"),
    };
    if let Some((base, _)) = name.strip_prefix("re-").and_then(|n| n.split_once('@')) {
        use crate::atmos::*;
        let table = LayerTable::load(&cache.join("layers"), base);
        let zs: Vec<f64> = (0..4).map(|i| 1.08 + 0.16 * i as f64).collect();
        let bs = polar_fields(table.axis_b);
        for (i, g) in KernelGrid::family(&zs, &bs, &j.nu, &table, 12, 16).into_iter().enumerate() {
            g.save(&cache_file(&format!("re-{base}@{i}"), cache));
        }
    } else if let Some(file) = name.strip_prefix("patch-") {
        let patch = crate::atmos::Patch::load(&cache.join("patches").join(format!("{file}.txt")));
        KernelGrid::new(&opz_grid(), &[1e13], &j.nu, &patch, 12, 8).save(&cache_file(name, cache));
    } else if let Some((base, _)) = name.split_once('@') {
        let layer = crate::layer::ThinLayer::new(Condensed::iron(ions(base), 1.0), &COLUMNS);
        let zs: Vec<f64> = (0..4).map(|i| 1.08 + 0.16 * i as f64).collect();
        for (i, g) in KernelGrid::family(&zs, &b_grid(), &j.nu, &layer, 12, 16).into_iter().enumerate() {
            g.save(&cache_file(&format!("{base}@{i}"), cache));
        }
    } else if name == "blackbody" {
        KernelGrid::new(&opz_grid(), &[1e13], &j.nu, &BlackbodySurface, 16, 24).save(&cache_file(name, cache));
    } else {
        KernelGrid::new(&opz_grid(), &b_grid(), &j.nu, &Condensed::iron(ions(name), 1.0), 16, 24).save(&cache_file(name, cache));
    }
    KernelGrid::load(&cache_file(name, cache)).unwrap_or_else(|| panic!("no surface {name}"))
}

pub struct Problem<'a> {
    pub j: &'a Joint,
    pub grid: &'a KernelGrid,
    pub map: MapChoice,
    pub optical: Optical,
    /// leave the HST points out and report the optical deficit
    pub xray_only: bool,
    /// parameters held fixed: (index, value)
    pub pins: Vec<(usize, f64)>,
    /// add the spin-down prior on the polar field
    pub timing: bool,
}

/// Polar surface field of a dipole that brakes the star, G, and the width of
/// its logarithm. Derived here: I Omega |dOmega/dt| = k mu^2 Omega^4/c^3 gives
/// mu^2 = I c^3 P Pdot/(4 pi^2 k); B_pole = 2 mu f(x)/R^3 with the GR dipole
/// factor f = -3 [ln(1-x) + x + x^2/2]/x^3, x = r_g/R. P and Pdot:
/// obs.rxj1856-spin-period, obs.rxj1856-period-derivative. Unknowns of order
/// one: I = 1.6e45 g cm^2 within 40 %, k = 1 within a factor 2 (2/3 for a
/// vacuum orthogonal dipole). They give 0.35 in ln B.
pub fn spin_down_field(mass_g: f64, radius_cm: f64) -> (f64, f64) {
    let (p, pdot, inertia) = (7.055_202_88, 2.97e-14, 1.6e45);
    let mu = (inertia * C_LIGHT.powi(3) * p * pdot).sqrt() / (2.0 * std::f64::consts::PI);
    let x = 2.0 * G_NEWTON * mass_g / (radius_cm * C_LIGHT * C_LIGHT);
    let f = -3.0 * ((-x).ln_1p() + x + 0.5 * x * x) / x.powi(3);
    (2.0 * mu * f / radius_cm.powi(3), 0.35)
}

pub struct Out {
    pub chi: Chi2,
    pub prior: f64,
    pub mags: Vec<f64>,
    pub rx: Vec<f64>,
}

/// Work space of one thread.
pub struct Work {
    k: StarKernel,
    m: Vec<f64>,
}

impl Problem<'_> {
    pub fn work(&self) -> Work {
        Work { k: self.grid.scratch(), m: vec![0.0; L_EVEN * self.j.nu.len()] }
    }
    pub fn map_kind(&self, p: &[f64]) -> MapKind {
        match self.map {
            MapChoice::Uniform => MapKind::Uniform,
            MapChoice::Slab => MapKind::Slab { chi: 10f64.powf(p[5]) },
            MapChoice::Caps => MapKind::Caps { edge: 1.0 - 10f64.powf(p[6] + 1.5), cold: 10f64.powf(p[5] / 5.0) },
            MapChoice::Tube => MapKind::FluxTube { depth: 10f64.powf(p[6]), chi: 10f64.powf(p[5]) },
        }
    }
    /// chi^2 including priors, or None outside the domain.
    pub fn eval(&self, p: &[f64], w: &mut Work, full: bool) -> Option<(f64, Out)> {
        assert_eq!(p.len(), NP);
        if (0..NP).any(|i| !(p[i] >= LO[i] && p[i] <= HI[i])) {
            return None;
        }
        // `Body` refuses stars near the photon sphere; the grid ends before
        if 2.0 * p[1] * GM_SUN / (p[2] * 1e5 * C_LIGHT * C_LIGHT) > 0.6 {
            return None;
        }
        let body = Body::new(p[1] * GM_SUN / G_NEWTON, p[2] * 1e5);
        let opz = body.one_plus_z;
        if opz < self.grid.opz[0] || opz > *self.grid.opz.last().unwrap() {
            return None;
        }
        let ln_b = p[4] + 1e12f64.ln();
        if self.grid.ln_b.len() > 1 && !(ln_b >= self.grid.ln_b[0] && ln_b <= *self.grid.ln_b.last().unwrap()) {
            return None;
        }
        // the coldest and the hottest point must lie inside the tabulated T
        let (map, a_dip) = (self.map_kind(p), crate::lens::dipole_a(1.0 - 1.0 / (opz * opz)));
        if let Some((lo, hi)) = self.grid.temperatures() {
            if p[0].exp() > hi || p[0].exp() * map.t_rel(0.0, a_dip) < lo {
                return None;
            }
        }
        self.grid.at(opz, ln_b.exp(), &mut w.k);
        w.k.moments(p[0].exp(), map, a_dip, &mut w.m);
        if self.optical == Optical::FittedLayer {
            for row in w.m.chunks_exact_mut(self.j.nu.len()) {
                row[self.j.n_x..].iter_mut().for_each(|v| *v *= p[11]);
            }
        }
        let v = View { dilution: (body.r_inf() / (p[3] * PARSEC)).powi(2), n_h20: p[7], a_v: p[8], inclination: p[9], obliquity: p[10] };
        let mut chi = self.j.chi2(&w.m, &v);
        if self.map == MapChoice::Uniform && self.grid.ln_b.len() == 1 {
            chi.pulse = 0.0; // a uniform blackbody has no phase: reported as amplitude 0
        }
        // distance 123 +11 -15 pc (Walter 2010); extinction flat over the
        // published 0.05 to 0.12 mag, 0.03 mag wings outside
        let sd = if p[3] > 123.0 { 11.0 } else { 15.0 };
        let av = if p[8] > 0.12 { (p[8] - 0.12) / 0.03 } else if p[8] < 0.05 { (0.05 - p[8]) / 0.03 } else { 0.0 };
        let braking = if self.timing && self.grid.ln_b.len() > 1 {
            let (b, width) = spin_down_field(p[1] * GM_SUN / G_NEWTON, p[2] * 1e5);
            ((p[4] + 1e12f64.ln() - b.ln()) / width).powi(2)
        } else {
            0.0
        };
        let prior = ((p[3] - 123.0) / sd).powi(2) + av * av + braking;
        let total = chi.letg + chi.pn + chi.pulse + prior + if self.xray_only { 0.0 } else { chi.hst };
        let (mags, rx) = if full {
            let (f0, _) = self.j.view(&w.m, &v);
            let x = self.j.absorbed(&f0, v.n_h20);
            let mut r = self.j.letg.residuals(&x, &[0.13, 0.16, 0.2, 0.25, 0.3, 0.4, 0.5, 0.62]);
            r.extend(self.j.pn.residuals(&x, &[0.3, 0.4, 0.5, 0.6, 0.7, 0.8]));
            (self.j.magnitudes(&w.m, &v), r)
        } else {
            (vec![], vec![])
        };
        Some((total, Out { chi, prior, mags, rx }))
    }

    /// Indices of the parameters this model depends on.
    pub fn free_parameters(&self) -> Vec<usize> {
        (0..NP)
            .filter(|i| !self.pins.iter().any(|p| p.0 == *i))
            .filter(|i| match i {
                4 => self.grid.ln_b.len() > 1,
                5 => self.map != MapChoice::Uniform,
                6 => matches!(self.map, MapChoice::Tube | MapChoice::Caps),
                11 => self.optical == Optical::FittedLayer,
                _ => true,
            })
            .collect()
    }
    /// Full parameter vector from the free ones.
    pub fn expand(&self, base: &[f64], free: &[usize], x: &[f64]) -> Vec<f64> {
        let mut p = base.to_vec();
        free.iter().zip(x).for_each(|(i, v)| p[*i] = *v);
        p
    }

    /// Legendre moments and view of one star, for synthetic data and output.
    pub fn star(&self, p: &[f64]) -> (Vec<f64>, View) {
        let mut w = self.work();
        assert!(self.eval(p, &mut w, false).is_some(), "star: parameters {p:?} outside the domain");
        let body = Body::new(p[1] * GM_SUN / G_NEWTON, p[2] * 1e5);
        let v = View { dilution: (body.r_inf() / (p[3] * PARSEC)).powi(2), n_h20: p[7], a_v: p[8], inclination: p[9], obliquity: p[10] };
        (w.m, v)
    }

    /// Best of `starts` restarted simplex searches from random points and of one
    /// from each entry of `warm`.
    pub fn best_from(&self, starts: u64, warm: &[Vec<f64>]) -> (Vec<f64>, f64) {
        (0..starts + warm.len() as u64)
            .into_par_iter()
            .map(|s| {
                let mut r = Rng::new(100 + s);
                let mut u = |a: f64, b: f64| a + (b - a) * r.uniform();
                let mut x = vec![u(13.4, 13.7), u(1.2, 1.7), u(10.0, 15.0), 123.0, u(1.3, 4.4), u(-4.0, -1.0), u(-3.0, -2.0), u(0.5, 2.0), 0.08, u(0.05, 1.45), u(0.05, 0.55), 1.0];
                if s >= starts {
                    x = warm[(s - starts) as usize].clone();
                }
                let dx = [0.05, 0.1, 0.8, 5.0, 0.2, 0.5, 0.2, 0.2, 0.02, 0.2, 0.1, 0.1];
                let mut w = self.work();
                let mut f = |p: &[f64]| self.eval(&self.pinned(p), &mut w, false).map_or(1e12, |v| v.0);
                let mut c = f64::INFINITY;
                for _ in 0..5 {
                    let (y, v) = nelder_mead(&mut f, &x, &dx, 1e-2, 2500);
                    x = y;
                    let gain = c - v;
                    c = v;
                    if gain < 0.1 {
                        break;
                    }
                }
                (self.pinned(&x), c)
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
    }

    pub fn best(&self, starts: u64) -> (Vec<f64>, f64) {
        self.best_from(starts, &[])
    }
    fn pinned(&self, p: &[f64]) -> Vec<f64> {
        let mut q = p.to_vec();
        self.pins.iter().for_each(|(i, v)| q[*i] = *v);
        q
    }

    pub fn report(&self, p: &[f64]) -> String {
        let (c, o) = self.eval(p, &mut self.work(), true).expect("report: parameters outside the domain");
        let h = o.mags.iter().map(|m| format!("{m:.3}")).collect::<Vec<_>>().join(" ");
        format!(
            "{:?}: total {c:.1} = LETG {:.1} + pn {:.1} + HST {:.1}{} + pulse {:.2} (a = {:.3} %) + prior {:.2}\n   {}\n   T_pole = {:.3e} K, ST mags {h}\n   data/model-1, LETG|pn: {}",
            self.map,
            o.chi.letg,
            o.chi.pn,
            o.chi.hst,
            if self.xray_only { " (not fitted)" } else { "" },
            o.chi.pulse,
            100.0 * o.chi.amplitude,
            o.prior,
            NAMES.iter().zip(p).map(|(n, v)| format!("{n}={v:.3}")).collect::<Vec<_>>().join(" "),
            p[0].exp(),
            o.rx.iter().map(|r| format!("{:+.3}", r)).collect::<Vec<_>>().join(" ")
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polar_fields_stay_inside_the_layer_table() {
        for (lo, n) in [(8.372e12, 4), (8.372e12, 5), (1.45e12, 13)] {
            let b = polar_fields((lo, 1.42, n));
            let top = lo * 1.42f64.powi(n as i32 - 1);
            let step = b.windows(2).map(|w| (w[1] / w[0]).ln()).fold(0.0, f64::max);
            println!("table {lo:.2e} to {top:.2e} G: {} polar fields {:.3e} to {:.3e} G, step {step:.3} (<= 0.2)", b.len(), b[0], b[b.len() - 1]);
            assert!(b.len() >= 4 && step <= 0.2 + 1e-9);
            assert!(0.5 * b[0] >= lo && b[b.len() - 1] <= top);
            assert!((0.5 * b[0] / lo - 1.0).abs() < 1e-6 && (b[b.len() - 1] / top - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn spin_down_field_in_the_textbook_limit() {
        // Newtonian star, I = 1e45, k = 2/3, R = 10 km: the equatorial field is
        // 3.2e19 sqrt(P Pdot) (obs.rxj1856-dipole-field, 1.5e13 G)
        let (b, _) = spin_down_field(1e27, 1e6);
        let equatorial = 0.5 * b * (1.0f64 / 1.6 * 1.5).sqrt();
        let want = 3.2e19 * (7.0552 * 2.97e-14f64).sqrt();
        println!("equatorial spin-down field: expected {want:.3e} [3.2e19 sqrt(P Pdot)], computed {equatorial:.3e}, tol 1 %");
        assert!((equatorial / want - 1.0).abs() < 0.01);
        println!("polar field for 1.4 Msun, 13 km: {:.2e} G", spin_down_field(1.4 * GM_SUN / G_NEWTON, 1.3e6).0);
    }

    /// Injected blackbody stars come back from synthetic LETG, pn and HST data
    /// with counting noise and calibration errors.
    #[test]
    fn injected_blackbody_parameters_are_recovered() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let j = Joint::load(&root.join("data"), &root.join("../../refs"));
        let grid = KernelGrid::new(&opz_grid(), &[1e13], &j.nu, &BlackbodySurface, 4, 4);
        fn problem<'a>(j: &'a Joint, grid: &'a KernelGrid) -> Problem<'a> {
            Problem { j, grid, map: MapChoice::Uniform, optical: Optical::Same, xray_only: false, pins: vec![], timing: false }
        }
        let pr = problem(&j, &grid);
        let truth = [13.55, 1.4, 12.0, 123.0, 2.5, -2.0, -2.5, 1.2, 0.08, 0.5, 0.2, 1.0];
        let (m, v) = pr.star(&truth);
        // what the data can see: kT at infinity, R_inf/d, N_H, A_V
        let seen = |p: &[f64]| {
            let opz = (1.0 - 2.0 * p[1] * GM_SUN / (p[2] * 1e5 * C_LIGHT * C_LIGHT)).powf(-0.5);
            [p[0].exp() * K_B / EV / opz, p[2] * opz / p[3], p[7], p[8]]
        };
        let n = 8u64;
        let runs: Vec<([f64; 4], f64, f64)> = (0..n)
            .into_par_iter()
            .map(|s| {
                let syn = j.synthetic(&m, &v, &mut Rng::new(900 + s));
                let q = problem(&syn, &grid);
                let (p, c) = q.best_from(2, &[]);
                (seen(&p), c, q.eval(&truth, &mut q.work(), false).unwrap().0)
            })
            .collect();
        let data = (j.letg.bins + j.pn.bins + 4) as f64;
        let mean = |f: &dyn Fn(&([f64; 4], f64, f64)) -> f64| runs.iter().map(f).sum::<f64>() / n as f64;
        let (at_truth, sd) = (mean(&|r| r.2), (2.0 * data / n as f64).sqrt());
        println!("chi^2 at the injected star: expected {data} +- {sd:.1} [number of data], computed {at_truth:.1}, tol 4 sigma; at the blind fit {:.1}", mean(&|r| r.1));
        assert!((at_truth - data).abs() < 4.0 * sd);
        assert!(runs.iter().all(|r| r.1 < r.2 + 0.5), "a blind fit is worse than the truth");
        for (k, name) in ["kT_inf/eV", "R_inf/d km/pc", "N_H/1e20", "A_V"].iter().enumerate() {
            let (mu, t) = (mean(&|r| r.0[k]), seen(&truth)[k]);
            let s = (runs.iter().map(|r| (r.0[k] - mu).powi(2)).sum::<f64>() / (n as f64 - 1.0) / n as f64).sqrt();
            println!("{name}: injected {t:.4}, recovered {mu:.4} +- {s:.4}, {:+.1} sigma, tol 4 sigma", (mu - t) / s);
            assert!((mu - t).abs() < 4.0 * s);
        }
    }

    #[test]
    fn a_star_beyond_the_photon_sphere_limit_is_outside_the_domain() {
        // the corner M = 2.2, R = 9 km of the parameter box has r_g/R = 0.72
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let j = Joint::load(&root.join("data"), &root.join("../../refs"));
        let grid = KernelGrid::new(&opz_grid(), &[1e13], &j.nu, &BlackbodySurface, 4, 4);
        let pr = Problem { j: &j, grid: &grid, map: MapChoice::Uniform, optical: Optical::Same, xray_only: false, pins: vec![], timing: true };
        let mut p = vec![13.5, 1.4, 13.0, 123.0, 2.5, -2.0, -2.5, 1.0, 0.08, 0.5, 0.2, 1.0];
        assert!(pr.eval(&p, &mut pr.work(), false).is_some());
        (p[1], p[2]) = (2.2, 9.0);
        println!("r_g/R = {:.3}: expected None", 2.0 * p[1] * GM_SUN / (p[2] * 1e5 * C_LIGHT * C_LIGHT));
        assert!(pr.eval(&p, &mut pr.work(), false).is_none());
    }
}

/// "free", "free+layer", "free+fit": surface name, optical treatment and grid.
pub fn setup(spec: &str, j: &Joint, cache: &Path) -> (KernelGrid, Optical) {
    let (name, opt) = spec.split_once('+').map_or((spec, Optical::Same), |(n, o)| {
        (n, match o { "layer" => Optical::IdealLayer, "fit" => Optical::FittedLayer, _ => panic!("unknown layer {o}") })
    });
    let mut g = grid(name, j, cache);
    if opt != Optical::Same {
        let bb = grid("blackbody", j, cache);
        g.replace_nodes(&bb, j.n_x..j.nu.len());
        g.label += if opt == Optical::IdealLayer { " under an ideal thin layer" } else { " under a layer of fitted optical brightness" };
    }
    (g, opt)
}

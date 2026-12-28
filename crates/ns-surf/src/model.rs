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

/// Kernel grid of a named surface, cached in `cache`.
pub fn grid(name: &str, j: &Joint, cache: &Path) -> KernelGrid {
    let path = cache.join(format!("{name}_c{NC}_16x24_even.kernel"));
    if let Some(g) = KernelGrid::load(&path) {
        return g;
    }
    let g = match name {
        "blackbody" => KernelGrid::new(&opz_grid(), &[1e13], &j.nu, &BlackbodySurface, 12, 16),
        "free" => KernelGrid::new(&opz_grid(), &b_grid(), &j.nu, &Condensed::iron(Ions::Free, 1.0), 16, 24),
        "fixed" => KernelGrid::new(&opz_grid(), &b_grid(), &j.nu, &Condensed::iron(Ions::Fixed, 1.0), 16, 24),
        _ => panic!("unknown surface {name}"),
    };
    std::fs::create_dir_all(cache).expect("cache directory");
    g.save(&path);
    g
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
        let body = Body::new(p[1] * GM_SUN / G_NEWTON, p[2] * 1e5);
        let opz = body.one_plus_z;
        if opz < self.grid.opz[0] || opz > *self.grid.opz.last().unwrap() {
            return None;
        }
        self.grid.at(opz, p[4].exp() * 1e12, &mut w.k);
        w.k.moments(p[0].exp(), self.map_kind(p), crate::lens::dipole_a(1.0 - 1.0 / (opz * opz)), &mut w.m);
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
        let prior = ((p[3] - 123.0) / sd).powi(2) + av * av;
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

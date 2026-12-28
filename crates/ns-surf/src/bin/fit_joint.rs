//! Best fits of the surface models to LETG + pn + HST + pulse amplitude.
//! Usage: fit_joint [blackbody|free|fixed ...]
use ns_surf::condensed::Ions;
use ns_surf::consts::*;
use ns_surf::engine::*;
use ns_surf::infer::*;
use ns_surf::joint::*;
use ns_surf::kernel::*;
use ns_surf::star::*;
use ns_surf::surfaces::*;
use ns_surf::tmap::MapKind;
use rayon::prelude::*;
use std::path::Path;

#[derive(Clone, Copy, PartialEq, Debug)]
enum MapChoice {
    Uniform,
    Slab,
    Tube,
    Caps,
}

/// Parameters: ln T_pole/K, M/Msun, R/km, d/pc, ln B12, log10 chi, log10 depth,
/// N_H/1e20, A_V, inclination, obliquity.
const NAMES: [&str; 11] = ["lnT", "M", "R", "d", "lnB12", "lgchi", "lgL", "NH20", "AV", "i", "alpha"];
const LO: [f64; 11] = [12.0, 1.0, 9.0, 80.0, 1.1, -5.0, -3.5, 0.0, 0.0, 0.0, 0.0];
const HI: [f64; 11] = [14.5, 2.2, 16.0, 200.0, 3.39, 0.0, -1.5, 6.0, 0.25, 1.5708, 1.5708];

struct Problem<'a> {
    j: &'a Joint,
    grid: &'a KernelGrid,
    map: MapChoice,
    /// leave the HST points out and report the optical deficit
    xray_only: bool,
}

struct Out {
    chi: Chi2,
    prior: f64,
    mags: Vec<f64>,
    rx: Vec<f64>,
}

impl Problem<'_> {
    fn eval(&self, p: &[f64], full: bool) -> Option<(f64, Out)> {
        if (0..11).any(|i| !(p[i] >= LO[i] && p[i] <= HI[i])) {
            return None;
        }
        let body = Body::new(p[1] * GM_SUN / G_NEWTON, p[2] * 1e5);
        let opz = body.one_plus_z;
        if opz < self.grid.opz[0] || opz > *self.grid.opz.last().unwrap() {
            return None;
        }
        let map = match self.map {
            MapChoice::Uniform => MapKind::Uniform,
            MapChoice::Slab => MapKind::Slab { chi: 10f64.powf(p[5]) },
            MapChoice::Caps => MapKind::Caps { edge: 1.0 - 10f64.powf(p[6] + 1.5), cold: 10f64.powf(p[5] / 5.0) },
            MapChoice::Tube => MapKind::FluxTube { depth: 10f64.powf(p[6]), chi: 10f64.powf(p[5]) },
        };
        let mut k = self.grid.scratch();
        self.grid.at(opz, p[4].exp() * 1e12, &mut k);
        let mut m = vec![0.0; L_EVEN * self.j.nu.len()];
        let a_dip = ns_surf::lens::dipole_a(1.0 - 1.0 / (opz * opz));
        k.moments(p[0].exp(), map, a_dip, &mut m);
        let v = View { dilution: (body.r_inf() / (p[3] * PARSEC)).powi(2), n_h20: p[7], a_v: p[8], inclination: p[9], obliquity: p[10] };
        let mut chi = self.j.chi2(&m, &v);
        if self.map == MapChoice::Uniform && self.grid.ln_b.len() == 1 {
            chi.pulse = 0.0; // a uniform blackbody has no phase: reported as amplitude 0
        }
        // distance 123 +11 -15 pc (Walter 2010); extinction 0.05 to 0.12 mag
        // published range, one sigma outside it 0.03
        let sd = if p[3] > 123.0 { 11.0 } else { 15.0 };
        let av = if p[8] > 0.12 { (p[8] - 0.12) / 0.03 } else if p[8] < 0.05 { (0.05 - p[8]) / 0.03 } else { 0.0 };
        let prior = ((p[3] - 123.0) / sd).powi(2) + av * av;
        let total = chi.letg + chi.pn + chi.pulse + prior + if self.xray_only { 0.0 } else { chi.hst };
        let (mags, rx) = if full {
            let (f0, _) = self.j.view(&m, &v);
            let x = self.j.absorbed(&f0, v.n_h20);
            let mut r = self.j.letg.residuals(&x, &[0.13, 0.16, 0.2, 0.25, 0.3, 0.4, 0.5, 0.62]);
            r.extend(self.j.pn.residuals(&x, &[0.3, 0.4, 0.5, 0.6, 0.7, 0.8]));
            (self.j.magnitudes(&m, &v), r)
        } else {
            (vec![], vec![])
        };
        Some((total, Out { chi, prior, mags, rx }))
    }
}

fn main() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let j = Joint::load(&root.join("data"), &root.join("../../refs"));
    println!("{} LETG bins, {} pn bins, 4 HST bands, {} nodes", j.letg.bins, j.pn.bins, j.nu.len());
    let args: Vec<String> = std::env::args().skip(1).collect();
    let zs: Vec<f64> = (0..5).map(|i| 1.08 + 0.12 * i as f64).collect();
    let bs: Vec<f64> = (0..13).map(|i| 3e12 * 10f64.powf(i as f64 / 12.0)).collect();
    for arg in &args {
        let (name, xray_only) = arg.strip_suffix(":x").map_or((arg.as_str(), false), |n| (n, true));
        let t0 = std::time::Instant::now();
        let grid = match name {
            "blackbody" => KernelGrid::new(&zs, &[1e13], &j.nu, &BlackbodySurface, 12, 16),
            "free" => KernelGrid::new(&zs, &bs, &j.nu, &Condensed::iron(Ions::Free, 1.0), 10, 12),
            "fixed" => KernelGrid::new(&zs, &bs, &j.nu, &Condensed::iron(Ions::Fixed, 1.0), 10, 12),
            _ => panic!("unknown model {name}"),
        };
        println!("== {} xray_only={xray_only} (kernel grid {:.1} s)", grid.label, t0.elapsed().as_secs_f64());
        for map in [MapChoice::Uniform, MapChoice::Slab, MapChoice::Tube, MapChoice::Caps] {
            let pr = Problem { j: &j, grid: &grid, map, xray_only };
            let best = (0..12u64)
                .into_par_iter()
                .map(|s| {
                    let mut r = Rng::new(100 + s);
                    let x0: Vec<f64> = vec![13.4 + 0.3 * r.uniform(), 1.2 + 0.5 * r.uniform(), 10.0 + 5.0 * r.uniform(), 123.0, 1.3 + 1.9 * r.uniform(), -4.0 + 3.0 * r.uniform(), -3.0 + r.uniform(), 0.5 + 1.5 * r.uniform(), 0.08, 0.05 + 1.4 * r.uniform(), 0.05 + 0.5 * r.uniform()];
                    let dx = [0.05, 0.1, 0.8, 5.0, 0.2, 0.5, 0.2, 0.2, 0.02, 0.2, 0.1];
                    let mut f = |p: &[f64]| pr.eval(p, false).map_or(1e12, |v| v.0);
                    let mut x = x0;
                    let mut c = f64::INFINITY;
                    for _ in 0..4 {
                        let (y, v) = nelder_mead(&mut f, &x, &dx, 1e-2, 2500);
                        x = y;
                        if c - v < 0.1 { c = v; break; }
                        c = v;
                    }
                    (x, c)
                })
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap();
            let (c, o) = pr.eval(&best.0, true).expect("best fit outside the domain");
            println!("{map:?}: total {c:.1} = LETG {:.1} + pn {:.1} + HST {:.1} + pulse {:.2} (a = {:.3} %) + prior {:.2}", o.chi.letg, o.chi.pn, o.chi.hst, o.chi.pulse, 100.0 * o.chi.amplitude, o.prior);
            println!("   {}", NAMES.iter().zip(&best.0).map(|(n, v)| format!("{n}={v:.3}")).collect::<Vec<_>>().join(" "));
            println!("   T_pole = {:.3e} K, mags {:?}", best.0[0].exp(), o.mags.iter().map(|m| (m * 1e3).round() / 1e3).collect::<Vec<_>>());
            println!("   residuals LETG|pn: {}", o.rx.iter().map(|r| format!("{:+.3}", r)).collect::<Vec<_>>().join(" "));
        }
    }
}

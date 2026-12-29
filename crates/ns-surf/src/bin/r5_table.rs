//! The R5 table: best fit of every surface family, judged by lane phot's
//! harness on a spectrum from `Star` (the renderer's path, not the fit's).
//! Usage: r5_table [pin=INDEX:VALUE] [timing=0] SPEC/MAP...
//! `pin` holds a parameter of `model::Problem` for the specs after it, `timing=0`
//! drops the spin-down prior on the field.
use ns_phot::harness::R5Harness;
use ns_surf::atmos::{LayerTable, Patch};
use ns_surf::condensed::Ions;
use ns_surf::consts::*;
use ns_surf::engine::L_EVEN;
use ns_surf::ensemble::*;
use ns_surf::joint::*;
use ns_surf::kernel::StarKernel;
use ns_surf::model::*;
use ns_surf::star::{Body, Geometry};
use ns_surf::tmap::MapKind;
use std::path::Path;
use std::sync::Arc;

fn main() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let (refs, cache) = (root.join("../../refs"), root.join("../../target/surf-cache"));
    let j = Joint::load(&root.join("data"), &refs);
    let harness = R5Harness::load(&refs).expect("R5 harness");
    println!("{} LETG bins, {} pn bins, 4 HST bands, pulse; harness: every band within 2 sigma and p >= 0.05", j.letg.bins, j.pn.bins);
    let (mut pins, mut timing) = (vec![], true);
    for arg in std::env::args().skip(1) {
        if let Some(p) = arg.strip_prefix("pin=") {
            let (i, v) = p.split_once(':').expect("pin=INDEX:VALUE");
            pins.push((i.parse().unwrap(), v.parse().unwrap()));
            println!("pins {pins:?}");
            continue;
        }
        if arg == "timing=0" {
            timing = false;
            println!("no spin-down prior");
            continue;
        }
        let (spec, map) = arg.split_once('/').expect("SPEC/MAP");
        let (grid, optical) = setup(spec, &j, &cache);
        assert_eq!(optical, Optical::Same, "r5_table: {spec} has no surface model behind it");
        let pr = Problem { j: &j, grid: &grid, map: MapChoice::parse(map), optical, xray_only: false, pins: pins.clone(), timing };
        let (p, _) = pr.best(16);
        println!("== {arg}: {}\n{}", grid.label, pr.report(&p));
        // phase mean on a grid over the HST bands, 1000 to 11000 A
        let lnu: Vec<f64> = (0..24).map(|i| (C_LIGHT / 1.1e-4).ln() + (11.0f64).ln() * i as f64 / 23.0).collect();
        let nu: Vec<f64> = lnu.iter().map(|l| l.exp()).collect();
        let mut f = vec![0.0; nu.len()];
        if let Some(file) = spec.strip_prefix("patch-") {
            // one local spectrum in all directions and no surface model for `Star`: a kernel of its own
            assert_eq!(pr.map, MapChoice::Uniform, "r5_table: a patch covers the star uniformly");
            let patch = Patch::load(&cache.join("patches").join(format!("{file}.txt")));
            let body = Body::new(p[1] * GM_SUN / G_NEWTON, p[2] * 1e5);
            let mut m = vec![0.0; L_EVEN * nu.len()];
            StarKernel::new(&Geometry::new(body), 1e13, &nu, &patch, 12, 8).moments(p[0].exp(), MapKind::Uniform, 0.0, &mut m);
            let dilution = (body.r_inf() / (p[3] * PARSEC)).powi(2);
            f.iter_mut().zip(&m).for_each(|(f, m)| *f = dilution * m);
        } else {
            let (name, k) = spec.split_once('@').map_or((spec, None), |(n, k)| (n, Some(k.parse::<usize>().unwrap())));
            let ions = if name.contains("fixed") { Ions::Fixed } else { Ions::Free };
            let model = match (name, k) {
                ("blackbody", _) => ModelKind::Blackbody,
                ("free" | "fixed", None) => ModelKind::Condensed { ions, eta_rho: 1.0 },
                ("free" | "fixed", Some(k)) => ModelKind::ThinH { ions, eta_rho: 1.0, y: COLUMNS[k] },
                (_, Some(column)) => ModelKind::HydrogenRe { ions, column },
                _ => panic!("{spec}"),
            };
            let sp = StarParams {
                label: arg.clone(), weight: 1.0, mass_g: p[1] * GM_SUN / G_NEWTON, radius_cm: p[2] * 1e5, distance_cm: p[3] * PARSEC,
                b_pole: p[4].exp() * 1e12, t_pole: p[0].exp(), map: pr.map_kind(&p), obliquity: p[10], inclination: p[9], model, n_h: p[7] * 1e20, a_v: p[8], chi2: 0.0, chi2_hst: 0.0,
            };
            let star = match model {
                ModelKind::HydrogenRe { .. } => Star::with_table(&sp, Arc::new(LayerTable::load(&cache.join("layers"), name.strip_prefix("re-").unwrap()))),
                _ => Star::new(&sp),
            };
            let mut one = f.clone();
            for ph in 0..4 {
                star.earth_spectrum(std::f64::consts::PI * (ph as f64 + 0.5) / 4.0, &nu, &mut one, 12);
                f.iter_mut().zip(&one).for_each(|(a, b)| *a += 0.25 * b);
            }
        }
        let spectrum = |v: f64| {
            let x = (v.ln() - lnu[0]) / (lnu[1] - lnu[0]);
            assert!((0.0..=23.0).contains(&x), "r5_table: nu = {v:e} outside the grid");
            let i = (x as usize).clamp(1, 21) - 1;
            let w = |a: usize| (0..4).filter(|b| *b != a).map(|b| (x - (i + b) as f64) / (a as f64 - b as f64)).product::<f64>();
            (0..4).map(|a| w(a) * f[i + a].ln()).sum::<f64>().exp()
        };
        for av in [p[8], 0.05, 0.12] {
            let r = harness.evaluate(&spectrum, av).expect("harness");
            let pulls: Vec<String> = r.rows.iter().map(|r| format!("{} {:+.2}", r.obs.band.name(), r.pull)).collect();
            println!("   R5 at A_V = {av:.3}: {:?}, chi2 {:.2}, p = {:.3}, observed/model = {:.3} +- {:.3}; pulls {}", r.verdict, r.chi2, r.probability, r.excess_factor, r.excess_error, pulls.join(", "));
        }
    }
}

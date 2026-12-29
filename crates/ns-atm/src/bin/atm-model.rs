//! Solve one model and print it. Usage: atm-model key=value ...
//! keys: teff g b theta(deg) column vac conv(partial|none|complete) elements rings azimuths order panels mtop mbot tol spec=1 prof=1 serial=1 opac(micro|fixedion|stub) flux=FILE (photon energies in keV: prints E, F_E in erg/s/cm^2/keV)
use ns_atm::consts::*;
use ns_atm::ionised::{IonisedMicro, Rates};
use ns_atm::medium::{IonisedStub, Medium};
use ns_atm::solver::*;
use ns_atm::transfer::{BlackBase, Conversion, LowerBoundary};
use std::collections::HashMap;
use std::sync::Arc;

fn main() {
    let a: HashMap<String, String> = std::env::args()
        .skip(1)
        .map(|s| s.split_once('=').map(|(k, v)| (k.to_string(), v.to_string())).unwrap_or_else(|| panic!("expected key=value, got {s}")))
        .collect();
    let known = ["teff", "g", "b", "theta", "column", "vac", "conv", "elements", "rings", "azimuths", "order", "panels", "mtop", "mbot", "tol", "spec", "prof", "serial", "opac", "corder", "cpanels", "flux", "dlo", "dhi"];
    for k in a.keys() {
        assert!(known.contains(&k.as_str()), "unknown key {k}");
    }
    let f = |k: &str, d: f64| a.get(k).map(|v| v.parse::<f64>().unwrap_or_else(|_| panic!("bad number {k}={v}"))).unwrap_or(d);
    let d = SolverConfig::default();
    let (b, vac) = (f("b", 1.5e13), f("vac", 1.0) != 0.0);
    // NS_ATM_CACHE=dir keeps the exact collision rates of each field between runs
    let cache = std::env::var_os("NS_ATM_CACHE").map(|d| std::path::PathBuf::from(d).join(format!("rates-{}-{b:e}.bin", a.get("opac").map_or("micro", |s| s))));
    let mut rates: Option<Arc<IonisedMicro>> = None;
    let med: Arc<dyn Medium + Send + Sync> = match a.get("opac").map(|s| s.as_str()).unwrap_or("micro") {
        o @ ("micro" | "fixedion") => {
            let m = IonisedMicro::with_rates(b, vac, if o == "micro" { Rates::Exact } else { Rates::FixedIonBorn });
            if let Some(f) = &cache {
                if f.exists() {
                    m.load(f).unwrap_or_else(|e| panic!("{e}"));
                }
            }
            rates.insert(Arc::new(m)).clone()
        }
        "stub" => Arc::new(IonisedStub::new(b, vac)),
        o => panic!("opac={o}"),
    };
    let col = a.get("column").map(|c| c.parse::<f64>().unwrap());
    let base: Option<&dyn LowerBoundary> = col.map(|_| &BlackBase as &dyn LowerBoundary);
    let spec = ModelSpec {
        teff: f("teff", 4e5),
        gravity: f("g", 1.4e14),
        theta_bn: f("theta", 0.0).to_radians(),
        column: col.map(Extent::Finite).unwrap_or(Extent::SemiInfinite),
    };
    let cfg = SolverConfig {
        elements: f("elements", d.elements as f64) as usize,
        rings: f("rings", d.rings as f64) as usize,
        azimuths: f("azimuths", d.azimuths as f64) as usize,
        nu_order: f("order", d.nu_order as f64) as usize,
        nu_panels: f("panels", d.nu_panels),
        dense: (f("dlo", d.dense.0), f("dhi", d.dense.1)),
        coarse_nu: (f("corder", d.coarse_nu.0 as f64) as usize, f("cpanels", d.coarse_nu.1)),
        m_top: f("mtop", d.m_top),
        m_bot: f("mbot", d.m_bot),
        tol: f("tol", d.tol),
        parallel: f("serial", 0.0) == 0.0,
        conversion: match a.get("conv").map(|s| s.as_str()).unwrap_or("partial") {
            "partial" => Conversion::Partial,
            "none" => Conversion::None,
            "complete" => Conversion::Complete,
            o => panic!("conv={o}"),
        },
        ..d
    };
    let atm = match solve(&*med, base, &spec, &cfg) {
        Ok(a) => a,
        Err(e) => {
            if let AtmError::NotConverged { report } = &e {
                for h in &report.history {
                    eprintln!("  flux {:.2e} equilibrium {:.2e} step {:.2e}", h.0, h.1, h.2);
                }
            }
            eprintln!("FAILED");
            std::process::exit(1)
        }
    };
    let r = &atm.report;
    println!("# {}", r.label);
    println!("# {spec:?}");
    println!("# nodes {} frequencies {} lines {} time {:.3} s", atm.m.len(), r.frequencies, r.lines, r.seconds);
    for h in &r.history {
        println!("# flux {:.2e} equilibrium {:.2e} step {:.2e}", h.0, h.1, h.2);
    }
    if f("prof", 0.0) != 0.0 {
        for i in 0..atm.m.len() {
            println!("{:.5e} {:.7e} {:.5e}", atm.m[i], atm.temperature[i], atm.density[i]);
        }
    }
    if let Some(file) = a.get("flux") {
        use rayon::prelude::*;
        let e: Vec<f64> = std::fs::read_to_string(file).unwrap().split_whitespace().map(|x| x.parse().unwrap()).collect();
        let fl: Vec<f64> = e.par_iter().map(|e| atm.flux(&*med, base, e * KEV / H) * KEV / H).collect();
        for (e, f) in e.iter().zip(fl) {
            println!("F {e:.6e} {f:.6e}");
        }
    }
    if f("spec", 0.0) != 0.0 {
        let (mu, w) = ns_atm::quad::gauss_legendre(8, 0.0, 1.0);
        for k in 0..60 {
            let e = 10f64.powf(-3.0 + 4.0 * k as f64 / 59.0);
            let nu = e * KEV / H;
            let phis = [0.3f64, 1.2, 2.1, 2.9];
            let dirs: Vec<(f64, f64)> = mu.iter().flat_map(|&m| phis.map(|p| (m, p))).collect();
            let i = atm.emergent(&*med, base, nu, &dirs).unwrap();
            let mut fl = [0.0; 2];
            for (k, i) in i.iter().enumerate() {
                for j in 0..2 {
                    fl[j] += 2.0 * std::f64::consts::PI * w[k / 4] * mu[k / 4] * i[j] / 4.0;
                }
            }
            println!("E {:.5e} F_X {:.5e} F_O {:.5e} bb {:.5e}", e, fl[0], fl[1], std::f64::consts::PI * planck(nu, spec.teff).0);
        }
    }
    if let (Some(f), Some(m)) = (&cache, &rates) {
        m.save(f).unwrap();
    }
}

//! Optical excess of one patch: a hydrogen layer in radiative equilibrium.
//! Usage: re_layer base=black|free|fixed b=G theta=deg y=a,b,.. teff=K g=cm/s2
//! For every column: temperature profile, and the local spectrum seen as an
//! X-ray blackbody (T_x, dilution A) with its optical excess. `patch=FILE` appends
//! `T_eff nu F_nu` for `atmos::Patch`; `{y}` in FILE stands for the column.
use ns_atm::ionised::{IonisedMicro, Rates};
use ns_atm::medium::Medium;
use ns_atm::solver::*;
use ns_atm::transfer::{BlackBase, LowerBoundary};
use ns_surf::atmos::{CondensedBase, table_frequencies, xray_blackbody};
use ns_surf::condensed::*;
use ns_surf::consts::*;
use ns_surf::kernel::SpectralModel;
use ns_surf::partial::*;
use ns_surf::quad::gauss_on;
use ns_surf::surfaces::Condensed;
use std::collections::HashMap;

/// Frequencies of a patch file: those of the table and two at its red end.
fn patch_frequencies(b: f64) -> Vec<f64> {
    [1.2e-3, 1.5e-3].map(kev_to_hz).into_iter().chain(table_frequencies(b)).collect()
}

fn main() {
    let a: HashMap<String, String> = std::env::args().skip(1).map(|s| s.split_once('=').map(|(k, v)| (k.into(), v.into())).unwrap_or_else(|| panic!("key=value, got {s}"))).collect();
    let f = |k: &str, d: f64| a.get(k).map_or(d, |v| v.parse().unwrap_or_else(|_| panic!("{k}={v}")));
    let (b, teff, th, g) = (f("b", 4e12), f("teff", 5.3e5), f("theta", 0.0).to_radians(), f("g", 1.4e14));
    let base_name = a.get("base").map_or("black", |s| s);
    let base: Box<dyn LowerBoundary> = match base_name {
        "black" => Box::new(BlackBase),
        "free" => Box::new(CondensedBase::new(&Condensed::iron(Ions::Free, 1.0), b)),
        "fixed" => Box::new(CondensedBase::new(&Condensed::iron(Ions::Fixed, 1.0), b)),
        o => panic!("base={o}"),
    };
    // rates=1: fixed ion, Born, as in the published models (verification only)
    let rates = if f("rates", 0.0) != 0.0 { Rates::FixedIonBorn } else { Rates::Exact };
    let cfg = SolverConfig { tol: f("tol", 1e-4), parallel: false, elements: f("elements", 20.0) as usize, rings: f("rings", 6.0) as usize, ..Default::default() };
    // matter=partial: ionisation equilibrium with bound opacities; floor=K and ceiling=K move the edges of the equilibrium
    let med: Box<dyn Medium> = match a.get("matter").map_or("ionised", |s| s) {
        "ionised" => Box::new(IonisedMicro::with_rates(b, f("vac", 1.0) != 0.0, rates)),
        "partial" => {
            let dir = std::path::Path::new(a.get("atoms").map_or("target/atoms", |s| s));
            let m = PartialMicro::new(b, f("vac", 1.0) != 0.0, dir);
            m.load(&dir.join(format!("bound-{b:.4e}.bin")));
            // every frequency costs a second: the solver's lattice first, in parallel
            let t0 = std::time::Instant::now();
            let doublings = f("doublings", 1.0) as u32;
            a.get("y").map_or("1.2", |s| s).split(',').for_each(|y| m.prepare(&solver_frequencies(b, teff, y.parse().unwrap(), &cfg, doublings)));
            if a.contains_key("patch") {
                m.prepare(&patch_frequencies(b));
            }
            println!("# {} frequencies in {:.0} s", m.tabulated(), t0.elapsed().as_secs_f64());
            m.save(&dir.join(format!("bound-{b:.4e}.bin")));
            let top = m.t_max();
            Box::new(m.with_edges(f("floor", 1.8e5), f("ceiling", top)))
        }
        o => panic!("matter={o}"),
    };
    let med = &*med;
    println!("# {}", med.label());
    // rest-frame energies for 1+z = 1.2: 2.6 to 7.3 eV and 0.15 to 0.7 keV at Earth
    let opt = [0.0031, 0.0045, 0.0062, 0.0088];
    println!("# {} B={b:.2e} theta={:.0} teff={teff:.2e} g={g:.2e}", base.label(), th.to_degrees());
    println!("#      y  T_base/1e5 T(1e-3 y)  T_top  | T_x/1e5     A  rms(lnF) | excess at 2.6 3.8 5.2 7.3 eV | T_opt/T_base | s");
    // one line per spectrum: fit the X-ray blackbody, print the optical excess
    let bb = |e: f64, t: f64| std::f64::consts::PI * planck_nu(kev_to_hz(e), t);
    let judge = |head: String, flux: &dyn Fn(f64) -> f64, t_base: f64, tail: String| {
        let (tx, dilution, rms) = xray_blackbody(flux, teff);
        let ex: Vec<f64> = opt.iter().map(|e| flux(*e) / (dilution * bb(*e, tx))).collect();
        println!(
            "{head} | {:7.3} {:7.4} {:7.3} | {:6.2} {:6.2} {:6.2} {:6.2} | {:6.3} | {tail}",
            tx / 1e5, dilution, rms, ex[0], ex[1], ex[2], ex[3], flux(opt[0]) / bb(opt[0], t_base)
        );
    };
    if let Some(ions) = match base_name { "free" => Some(Ions::Free), "fixed" => Some(Ions::Fixed), _ => None } {
        let c = Condensed::iron(ions, 1.0);
        let t = 1.3 * teff;
        let bare = |e: f64| {
            let mut j = [0.0];
            let mut s = 0.0;
            for (mu, w) in gauss_on(12, 0.0, 1.0) {
                for (phi, v) in gauss_on(12, 0.0, std::f64::consts::PI) {
                    c.ratio(&[kev_to_hz(e)], t, b, th, mu, phi, &mut j);
                    s += 2.0 * mu * w * v / std::f64::consts::PI * j[0];
                }
            }
            s * bb(e, t)
        };
        judge(format!("{:8.3} {:9.3} {:9.3} {:7.3}", 0.0, t / 1e5, t / 1e5, t / 1e5), &bare, t, "bare".into());
    }
    for y in a.get("y").map_or("1.2", |s| s).split(',').map(|s| s.parse::<f64>().unwrap()) {
        let spec = ModelSpec { teff, gravity: g, theta_bn: th, column: Extent::Finite(y) };
        let m = match solve(med, Some(&*base), &spec, &cfg) {
            Ok(m) => m,
            Err(e) => {
                println!("{y:8.3} failed: {}", e.to_string().chars().take(300).collect::<String>());
                continue;
            }
        };
        let flux = |e: f64| m.flux(med, Some(&*base), kev_to_hz(e));
        let n = m.m.len();
        let at = |frac: f64| m.temperature[m.m.iter().position(|v| *v >= frac * y).unwrap_or(n - 1)];
        judge(format!("{y:8.3} {:9.3} {:9.3} {:7.3}", m.temperature[n - 1] / 1e5, at(1e-3) / 1e5, m.temperature[0] / 1e5), &flux, m.temperature[n - 1], format!("{:.0}", m.report.seconds));
        if let Some(file) = a.get("patch") {
            // appended: one file per column, one run per temperature
            use std::io::Write;
            let path = file.replace("{y}", &format!("{y}"));
            let mut o = std::fs::OpenOptions::new().create(true).append(true).open(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
            patch_frequencies(b).iter().for_each(|nu| writeln!(o, "{teff:e} {nu:.10e} {:.6e}", flux(nu / kev_to_hz(1.0))).unwrap());
        }
        if a.contains_key("spec") {
            for i in 0..60 {
                let e = 10f64.powf(-3.0 + 3.3 * i as f64 / 59.0);
                println!("S {e:.4e} {:.4e} {:.4e}", flux(e), bb(e, m.temperature[n - 1]));
            }
        }
    }
}

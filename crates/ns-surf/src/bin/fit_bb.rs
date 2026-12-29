//! Blackbody fits to the LETG counts: the verification target is Burwitz et
//! al. (2003) Table 2. Prints the residual spectrum. Usage: fit_bb [lo hi]
use ns_surf::consts::*;
use ns_surf::infer::*;
use ns_surf::ism::sigma_mm83;
use ns_surf::xray::*;
use std::path::Path;

/// Absorbed blackbody photon spectrum: kT in keV, r_km apparent radius at
/// 120 pc, n20 in 1e20 cm^-2. photons cm^-2 s^-1 keV^-1.
fn bb(e: &[f64], sig: &[f64], p: &[f64], out: &mut [f64]) {
    let t = p[0] * 1e3 * EV / K_B;
    let a = std::f64::consts::PI * (p[1] * 1e5 / (120.0 * PARSEC)).powi(2);
    for ((o, e), s) in out.iter_mut().zip(e).zip(sig) {
        let nu = kev_to_hz(*e);
        *o = a * planck_nu(nu, t) / (H_PLANCK * H_PLANCK * nu) * 1e3 * EV * (-p[2] * 1e20 * s).exp();
    }
}

fn main() {
    // each instrument alone, then the residuals of its own best fit
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    let sets: [(&str, &[&str], f64, f64, usize); 5] = [
        ("LETG 2000-2001", &["letg_2000_2001_m", "letg_2000_2001_p"], 20.0, 95.0, 10),
        ("LETG 2013-2019", &["letg_2013_2019_m", "letg_2013_2019_p"], 20.0, 95.0, 10),
        ("pn epoch 1", &["pn_e1"], 0.24, 1.2, 4),
        ("pn epoch 2", &["pn_e2"], 0.24, 1.2, 4),
        ("pn epoch 3", &["pn_e3"], 0.24, 1.2, 4),
    ];
    for (name, files, lo, hi, group) in sets {
        let sp: Vec<Spectrum> = files.iter().map(|f| Spectrum::read(&dir.join(format!("{f}.fold")))).collect();
        let e = sp[0].nodes.e_kev.clone();
        let sig: Vec<f64> = e.iter().map(|x| sigma_mm83(*x)).collect();
        for (what, sel) in [("each", 0usize), ("all", 1)] {
            let groups: Vec<Vec<usize>> = if sel == 0 { (0..sp.len()).map(|i| vec![i]).collect() } else { vec![(0..sp.len()).collect()] };
            if sel == 1 && sp.len() == 1 && what == "all" {
                continue;
            }
            for g in groups {
                let model = |p: &[f64], s: usize| {
                    let mut f = vec![0.0; e.len()];
                    bb(&e, &sig, p, &mut f);
                    let mut m = vec![0.0; sp[s].bins()];
                    sp[s].fold(&f, &mut m);
                    m
                };
                let used = |s: usize, k: usize| sp[s].edges[k] >= lo - 1e-9 && sp[s].edges[k + 1] <= hi + 1e-9;
                let mut stat = |p: &[f64]| {
                    if p[0] < 0.01 || p[1] <= 0.0 || p[2] < 0.0 {
                        return f64::INFINITY;
                    }
                    g.iter().map(|&s| { let m = model(p, s); (0..m.len()).filter(|k| used(s, *k)).map(|k| w_stat(sp[s].src[k], sp[s].bkg[k], sp[s].alpha, m[k])).sum::<f64>() }).sum()
                };
                let (p, c) = nelder_mead(&mut stat, &[0.0635, 4.4, 0.95], &[0.002, 0.3, 0.1], 1e-3, 4000);
                let n: usize = g.iter().map(|&s| (0..sp[s].bins()).filter(|k| used(s, *k)).count()).sum();
                println!("{name} {:?}: kT_inf = {:.2} eV, R_inf = {:.3} km (d/120 pc), N_H = {:.3}e20, W = {c:.1} for {n} bins", g.iter().map(|s| files[*s]).collect::<Vec<_>>(), 1e3 * p[0], p[1], p[2]);
                if sel == 1 || sp.len() == 1 {
                    let m: Vec<Vec<f64>> = g.iter().map(|&s| model(&p, s)).collect();
                    let mut line = String::new();
                    for a in (0..sp[0].bins()).step_by(group) {
                        if !used(0, a) { continue; }
                        line += &format!(" {:.3}", sp[0].edges[a]);
                        for &s in &g {
                            let b = (a + group).min(sp[s].bins());
                            let sum = |v: &Vec<f64>| v[a..b].iter().sum::<f64>();
                            line += &format!(":{:+.1}%", 100.0 * ((sum(&sp[s].src) - sp[s].alpha * sum(&sp[s].bkg)) / sum(&m[s]) - 1.0));
                        }
                    }
                    println!("  data/model-1 by bin start:{line}");
                }
            }
        }
    }
}

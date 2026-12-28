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
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (lo, hi) = if a.len() == 2 { (a[0], a[1]) } else { (20.0, 95.0) };
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    let sp = [Spectrum::read(&dir.join("letg_2000_2001_m.fold")), Spectrum::read(&dir.join("letg_2000_2001_p.fold"))];
    let e = sp[0].nodes.e_kev.clone();
    let sig: Vec<f64> = e.iter().map(|x| sigma_mm83(*x)).collect();
    let stat = |p: &[f64], sides: &[usize], src: &[Vec<f64>; 2], bkg: &[Vec<f64>; 2]| -> f64 {
        if p[0] < 0.01 || p[1] <= 0.0 || p[2] < 0.0 {
            return f64::INFINITY;
        }
        let mut f = vec![0.0; e.len()];
        bb(&e, &sig, p, &mut f);
        let mut tot = 0.0;
        for &s in sides {
            let mut m = vec![0.0; sp[s].bins()];
            sp[s].fold(&f, &mut m);
            for k in 0..m.len() {
                if sp[s].edges[k] >= lo && sp[s].edges[k + 1] <= hi {
                    tot += w_stat(src[s][k], bkg[s][k], sp[s].alpha, m[k]);
                }
            }
        }
        tot
    };
    let src = [sp[0].src.clone(), sp[1].src.clone()];
    let bkg = [sp[0].bkg.clone(), sp[1].bkg.clone()];
    let nbin = sp[0].edges.windows(2).filter(|w| w[0] >= lo && w[1] <= hi).count();
    for (name, sides) in [("minus", &[0usize][..]), ("plus", &[1]), ("both", &[0, 1])] {
        let (p, c) = nelder_mead(&mut |p| stat(p, sides, &src, &bkg), &[0.0635, 4.4, 0.95], &[0.002, 0.3, 0.1], 1e-4, 4000);
        println!("{name}: kT_inf = {:.2} eV, R_inf = {:.3} km (d/120 pc), N_H = {:.3}e20, W = {c:.1} for {} bins   [Burwitz: 63.5(2), 4.4(1), 0.95(3)]", 1e3 * p[0], p[1], p[2], nbin * sides.len());
        if name == "both" {
            let mut f = vec![0.0; e.len()];
            bb(&e, &sig, &p, &mut f);
            println!("  lambda   net(m)   model  pull |  net(p)   model  pull   (5 A bins)");
            let m: Vec<Vec<f64>> = (0..2).map(|s| { let mut m = vec![0.0; sp[s].bins()]; sp[s].fold(&f, &mut m); m }).collect();
            for g in (0..sp[0].bins()).step_by(10) {
                print!("  {:5.0} ", sp[0].edges[g]);
                for s in 0..2 {
                    let sum = |v: &Vec<f64>| v[g..g + 10].iter().sum::<f64>();
                    let (a, b, c) = (sum(&sp[s].src), sum(&sp[s].bkg), sum(&m[s]));
                    let net = a - sp[s].alpha * b;
                    print!(" {net:7.0} {c:7.0} {:6.1} ({:+.3}) |", (net - c) / (a + sp[s].alpha.powi(2) * b).sqrt(), net / c - 1.0);
                }
                println!();
            }
            // recovery of injected parameters from Poisson data
            let mut r = Rng::new(1856);
            let mut got = Vec::new();
            for _ in 0..20 {
                let mut s2 = src.clone();
                let mut b2 = bkg.clone();
                for s in 0..2 {
                    for k in 0..m[s].len() {
                        s2[s][k] = r.poisson(m[s][k] + sp[s].alpha * bkg[s][k]);
                        b2[s][k] = r.poisson(bkg[s][k]);
                    }
                }
                got.push(nelder_mead(&mut |p| stat(p, sides, &s2, &b2), &[0.060, 5.0, 1.2], &[0.002, 0.3, 0.1], 1e-3, 4000).0);
            }
            for (j, n) in ["kT/keV", "R/km", "N_H/1e20"].iter().enumerate() {
                let mean = got.iter().map(|g| g[j]).sum::<f64>() / 20.0;
                let sd = (got.iter().map(|g| (g[j] - mean).powi(2)).sum::<f64>() / 19.0).sqrt();
                println!("  recovery {n}: injected {:.5} recovered {mean:.5} +- {:.5} (scatter {sd:.5}), bias/sigma_mean {:+.2}", p[j], sd / 20f64.sqrt(), (mean - p[j]) / (sd / 20f64.sqrt()));
            }
        }
    }
}

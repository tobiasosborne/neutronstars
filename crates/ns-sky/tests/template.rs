use ns_sky::{photometry::*, sed::*, sedgrid::planck_base, template::*};
use rayon::prelude::*;
use std::path::PathBuf;
fn calib() -> PathBuf {
    std::env::var("NS_SKY_DATA").map(PathBuf::from).unwrap_or("/home/tobias/neutronstars/refs/data/big/sky".into()).join("calib")
}
fn pct(v: &mut [f64], p: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    v[((v.len() - 1) as f64 * p) as usize]
}

/// Leave one star out, predict its spectrum from G, BP, RP alone, compare
/// with what HST measured. The Planck base is the control.
#[test]
fn three_magnitudes_predict_a_measured_spectrum() {
    let pb = Passbands::load(&calib()).unwrap();
    let w = BandWeights::new(&pb);
    let lib = Library::load(&calib(), &w, &pb).unwrap();
    println!("{} HST spectra, BP-RP {:.2}..{:.2}, {} non-positive samples left out", lib.spectra.len(), lib.spectra[0].c, lib.spectra.last().unwrap().c, lib.dropped);
    assert!(lib.spectra.len() > 450 && lib.spectra[0].c < -0.5 && lib.spectra.last().unwrap().c > 4.5);
    let bands = [(200.0, 330.0), (330.0, 400.0), (400.0, 500.0), (500.0, 700.0), (700.0, 1000.0)];
    let res: Vec<Vec<[Option<f64>; 2]>> = (0..lib.spectra.len()).into_par_iter().map(|i| {
        let s = &lib.spectra[i];
        let fit = |b: &[f64]| solve_shape(&w, b, w.mean(Band::Bp, &s.f), w.mean(Band::Rp, &s.f), 1e9).map(|x| x.0);
        let (own, bb) = (fit(&lib.base(s.c, s.bp_g, Some(i))), fit(&planck_base(&w, &pb, s.c)));
        bands.iter().map(|(lo, hi)| {
            let rms = |m: &Option<Vec<f64>>| m.as_ref().map(|m| {
                let r: Vec<f64> = (0..N_NU).filter(|k| (*lo..*hi).contains(&lambda_node(*k)) && s.seen[*k]).map(|k| (m[k] / s.f[k]).ln().powi(2)).collect();
                (r.iter().sum::<f64>() / r.len().max(1) as f64).sqrt()
            });
            [rms(&own), rms(&bb)]
        }).collect()
    }).collect();
    println!("rms ln(model/HST) per star: median and 84th percentile; templates (left-out star) | Planck base");
    for (b, (lo, hi)) in bands.iter().enumerate() {
        for (n, d) in [("ngsl", true), ("calspec", false)] {
            let mut v: Vec<f64> = res.iter().zip(&lib.spectra).filter(|(_, s)| s.name.contains("ngsl") == d).filter_map(|(r, _)| r[b][0]).collect();
            println!("    {n}: {} stars, median {:.2} %, 84th {:.2} %", v.len(), 100.0 * pct(&mut v, 0.5), 100.0 * pct(&mut v, 0.84));
        }
        let col = |k: usize| res.iter().filter_map(|r| r[b][k]).collect::<Vec<_>>();
        let (mut a, mut p) = (col(0), col(1));
        let (na, np, m, q) = (a.len(), p.len(), pct(&mut a, 0.5), pct(&mut p, 0.5));
        println!("  {lo:.0}-{hi:.0} nm: {:.2} % {:.2} % ({na} solved) | {:.2} % {:.2} % ({np} solved)", 100.0 * m, 100.0 * pct(&mut a, 0.84), 100.0 * q, 100.0 * pct(&mut p, 0.84));
        if *lo >= 400.0 {
            assert!(m < 0.03 && m < 0.6 * q, "band {lo}: {m} against Planck {q}");
        }
    }
}

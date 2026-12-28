use ns_sky::{basis::*, photometry::*, sed::*, sedgrid::*};

/// Every spectrum of the stellar locus, squeezed into the diffuse map's node weights.
#[test]
fn node_spectra_carry_the_whole_locus() {
    let data = std::path::PathBuf::from(std::env::var("NS_SKY_DATA").unwrap_or("/home/tobias/neutronstars/refs/data/big/sky".into()));
    let pb = Passbands::load(&data.join("calib")).unwrap();
    let w = BandWeights::new(&pb);
    let grid = SedGrid::load(&data.join("sed")).unwrap();
    let b = Basis::new(&grid, &w);
    println!("range of BP-RP | worst G, BP, RP error | rms spectral error at 380..780 nm: median, worst");
    // The bluest range is loose: hot white dwarfs and O stars meet there and give hardly any diffuse light.
    for (lo, hi, tb, tol) in [(-0.5, 0.0, 0.01, 0.15), (0.0, 0.3, 0.01, 0.05), (0.3, 1.0, 0.01, 0.05), (1.0, 2.0, 0.01, 0.08), (2.0, 3.0, 0.01, 0.11), (3.0, 4.5, 0.03, 0.5)] {
        let (mut band, mut rms) = ([0f64; 3], vec![]);
        for ic in 0..NC {
            let c = colour_of(ic);
            if !(lo..hi).contains(&c) { continue; }
            let (sed, fit) = grid.assign(c, grid.locus.at(c));
            assert_eq!(fit, Fit::Exact, "BP-RP {c}");
            let s: Vec<f64> = grid.shapes[(sed as usize - FIRST_GRID_SED) * N_NU..][..N_NU].iter().map(|v| *v as f64).collect();
            let k = b.split(w.mean(Band::Bp, &s), w.mean(Band::Rp, &s));
            assert!(k.iter().all(|x| *x >= 0.0) && (k.iter().sum::<f64>() - 1.0).abs() < 1e-12 && k.iter().filter(|x| **x > 0.0).count() <= 2);
            let e = b.expand(&k);
            for x in BANDS { band[x as usize] = band[x as usize].max((w.mean(x, &e) / w.mean(x, &s) - 1.0).abs()); }
            let r: Vec<f64> = (0..N_NU).filter(|i| (380.0..780.0).contains(&lambda_node(*i))).map(|i| (e[i] / s[i] - 1.0).powi(2)).collect();
            rms.push((r.iter().sum::<f64>() / r.len() as f64).sqrt());
        }
        rms.sort_by(f64::total_cmp);
        println!("  {lo:4}..{hi:3} | {:.1e} {:.1e} {:.1e}, tolerance 1e-6 {tb} {tb} | {:.3} {:.3}, tolerance on the worst {tol}", band[0], band[1], band[2], rms[rms.len() / 2], rms.last().unwrap());
        assert!(band[0] < 1e-6 && band[1] < tb && band[2] < tb && *rms.last().unwrap() < tol);
    }
    // beyond the ends: the end node, still normalised
    assert_eq!(b.split(1e3, 1.0)[0], 1.0);
    assert_eq!(b.split(1e-3, 1.0)[K - 1], 1.0);
}

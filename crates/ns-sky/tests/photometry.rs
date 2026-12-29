use ns_sky::photometry::*;
use std::path::PathBuf;

fn calib() -> PathBuf {
    std::env::var("NS_SKY_DATA").map(PathBuf::from).unwrap_or("/home/tobias/neutronstars/refs/data/big/sky".into()).join("calib")
}

/// Vega rescaled to f_550 = 3.62286e-11 W m^-2 nm^-1 (obs.gaia-vega-f550) has
/// G = BP = RP = 0 in VEGAMAG by definition, so the published VEGAMAG and AB zero
/// points, the passbands and our integrator must agree with one another.
#[test]
fn vega_reproduces_the_published_zero_points() {
    let pb = Passbands::load(&calib()).unwrap();
    let (x, y) = read_calspec(&calib().join("alpha_lyr_mod_002.fits")).unwrap();
    let mut f = rebin_1nm(&x, &y, &pb.lambda);
    // f_550 at 550.0 nm: linear interpolation on the native spectrum
    let i = x.partition_point(|v| *v <= 550.0) - 1;
    let f550 = y[i] + (y[i + 1] - y[i]) * (550.0 - x[i]) / (x[i + 1] - x[i]);
    let k = 3.62286e-11 * 1e3 / f550; // W/m^2 = 1e3 erg/s/cm^2
    f.iter_mut().for_each(|v| *v *= k);
    for (b, name) in BANDS.iter().zip(["G", "BP", "RP"]) {
        let ab = Passbands::ab_mag(pb.mean_f_nu(*b, &f));
        let want = pb.zp_ab[*b as usize] - pb.zp_vega[*b as usize];
        println!("Vega AB {name}: published ZP_AB - ZP_VEG = {want:.4}, computed {ab:.4}, error {:+.4}, tolerance 0.006", ab - want);
        assert!((ab - want).abs() < 6e-3, "{name}");
        let zp = 2.5 * pb.electrons(*b, &f).log10();
        println!("  electrons through P S: zero point {zp:.4} vs ZP_VEG {:.4}", pb.zp_vega[*b as usize]);
        assert!((zp - pb.zp_vega[*b as usize]).abs() < 6e-3, "{name}: {zp}");
    }
}

#[test]
fn catalogue_flux_round_trips_and_matches_catalogue_magnitudes() {
    let pb = Passbands::load(&calib()).unwrap();
    // Gaia DR3 6914582336478705664: fluxes and VEGAMAG magnitudes from the archive row
    for (b, f, m) in [(Band::G, 779.6830034831054, 18.457571), (Band::Bp, 412.67770483292446, 18.799515), (Band::Rp, 522.8880064340786, 17.951874)] {
        let v = pb.vega_mag(b, f);
        println!("{b:?}: catalogue {m}, computed {v:.6}");
        assert!((v - m).abs() < 2e-5);
        assert!((pb.electron_flux(b, pb.catalogue_f_nu(b, f)) / f - 1.0).abs() < 1e-14);
    }
}

#[test]
fn rebinning_conserves_flux_and_a_flat_f_nu_source_has_flat_ab() {
    let pb = Passbands::load(&calib()).unwrap();
    let x: Vec<f64> = (0..9000).map(|i| 300.0 + 0.1 * i as f64).collect();
    let y: Vec<f64> = x.iter().map(|l| 1e-20 * C_NM_S / (l * l)).collect(); // F_nu = 1e-20
    let f = rebin_1nm(&x, &y, &pb.lambda);
    for b in BANDS {
        let v = pb.mean_f_nu(b, &f);
        assert!((v / 1e-20 - 1.0).abs() < 1e-5, "{b:?} {v}");
    }
    // 1e-20 cgs = 1e-23 W m^-2 Hz^-1, so -2.5 log10 = 57.5 and AB = 57.5 - 56.10
    assert!((Passbands::ab_mag(1e-20) - 1.4).abs() < 1e-9);
}

/// Every HST spectrum we train on must open: CALSPEC `_stis` files carry 2-byte
/// integer quality columns, NGSL files do not.
#[test]
fn every_hst_spectrum_opens() {
    let calib = calib();
    let (mut n, mut bad) = (0, vec![]);
    for d in ["calspec", "ngsl"] {
        for e in std::fs::read_dir(calib.join(d)).unwrap() {
            let p = e.unwrap().path();
            if p.extension().is_none_or(|x| x != "fits") { continue; }
            n += 1;
            match read_calspec(&p) {
                Err(e) => bad.push(format!("{}: {e}", p.display())),
                Ok((x, y)) => assert!(x.len() == y.len() && x[0] > 80.0 && *x.last().unwrap() < 3.1e5 && x.windows(2).all(|w| w[1] >= w[0]), "{}", p.display()),
            }
        }
    }
    println!("{n} files opened, {} refused", bad.len());
    assert!(n > 500 && bad.is_empty(), "{:#?}", &bad[..bad.len().min(5)]);
}

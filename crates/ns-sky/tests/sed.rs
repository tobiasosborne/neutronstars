use ns_sky::{photometry::*, sed::*};
use std::path::PathBuf;
fn calib() -> PathBuf {
    std::env::var("NS_SKY_DATA").map(PathBuf::from).unwrap_or("/home/tobias/neutronstars/refs/data/big/sky".into()).join("calib")
}

#[test]
fn grid_photometry_agrees_with_the_one_nanometre_integrals() {
    let pb = Passbands::load(&calib()).unwrap();
    let w = BandWeights::new(&pb);
    for (file, tol) in [("alpha_lyr_mod_002.fits", 1.5e-3), ("sun_reference_stis_002.fits", 1.5e-3)] {
        let (x, y) = read_calspec(&calib().join(file)).unwrap();
        let fine = rebin_1nm(&x, &y, &pb.lambda);
        let coarse = from_f_lambda(&x, &y);
        for b in BANDS {
            let (a, c) = (pb.mean_f_nu(b, &fine), w.mean(b, &coarse));
            println!("{file} {b:?}: 1 nm {a:.6e}, 1% grid {c:.6e}, relative error {:+.2e}, tolerance {tol:.0e}", c / a - 1.0);
            assert!((c / a - 1.0).abs() < tol);
        }
    }
}

#[test]
fn solver_hits_the_requested_colours_exactly() {
    let pb = Passbands::load(&calib()).unwrap();
    let w = BandWeights::new(&pb);
    let mut n = 0;
    for t in [2500.0, 4000.0, 6000.0, 12000.0, 40000.0] {
        let base = planck_shape(t);
        let g = w.mean(Band::G, &base);
        let (b0, r0) = (w.mean(Band::Bp, &base) / g, w.mean(Band::Rp, &base) / g);
        let (same, c) = solve_shape(&w, &base, b0, r0, 8.0).unwrap();
        assert!(c[0].abs() < 1e-9 && c[1].abs() < 1e-9);
        assert!(same.iter().zip(&base).all(|(a, b)| (a * g / b - 1.0).abs() < 1e-9));
        for (db, dr) in [(0.05, 0.0), (-0.05, 0.02), (0.03, 0.03)] {
            let (want_b, want_r) = (b0 * (1.0 + db), r0 * (1.0 + dr));
            if let Some((s, _)) = solve_shape(&w, &base, want_b, want_r, 8.0) {
                n += 1;
                assert!(s.iter().all(|v| *v > 0.0 && v.is_finite()));
                assert!((w.mean(Band::G, &s) - 1.0).abs() < 1e-12);
                assert!((w.mean(Band::Bp, &s) / want_b - 1.0).abs() < 1e-9);
                assert!((w.mean(Band::Rp, &s) / want_r - 1.0).abs() < 1e-9);
            }
        }
    }
    println!("{n} of 15 perturbed colours reachable");
    assert!(n >= 10);
    assert!(solve_shape(&w, &planck_shape(5000.0), f64::NAN, 1.0, 8.0).is_none());
}

#[test]
#[should_panic(expected = "outside the 200..2000 nm grid")]
fn frequencies_off_the_grid_fail_loudly() {
    locate(C_NM_S / 2100.0);
}

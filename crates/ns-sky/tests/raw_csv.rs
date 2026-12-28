use ns_sky::raw::*;

const HEADER: &str = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_flux,phot_bp_mean_flux,phot_rp_mean_flux,phot_bp_mean_flux_error,phot_rp_mean_flux_error,phot_bp_rp_excess_factor,nu_eff_used_in_astrometry,pseudocolour,radial_velocity,astrometric_params_solved,has_xp_continuous,has_xp_sampled,duplicated_source,in_qso_candidates,in_galaxy_candidates,ref_epoch";
// Values of Gaia DR3 6914582336478705664 as served by the archive bulk file.
const ROW: &str = "6914582336478705664,310.95707253757945,-4.6247897820669985,0.23028795120969311,0.15728301,-0.369292005700371,-8.411251324323814,0.9268907,779.6830034831054,412.67770483292446,522.8880064340786,8.258398,7.9724727,1.1999309,1.5442753,null,null,31,\"False\",\"False\",\"False\",\"False\",\"False\",2016.0";

fn parse(row: &str) -> Result<RawSource, String> {
    Columns::from_header(HEADER)?.parse(row.as_bytes())
}

#[test]
fn archive_row_is_copied_exactly() {
    let r = parse(ROW).unwrap();
    assert_eq!(r.source_id, 6914582336478705664);
    assert_eq!(r.ra.to_bits(), 310.95707253757945f64.to_bits());
    assert_eq!(r.dec.to_bits(), (-4.6247897820669985f64).to_bits());
    assert_eq!(r.parallax, 0.23028795f32);
    assert_eq!(r.pmdec, -8.411251f32);
    assert_eq!(r.flux_bp, 412.6777f32);
    assert_eq!((r.ruwe_milli, r.nu_eff_1e4, r.excess_milli), (927, 15443, 1200));
    assert_eq!(r.flags, flag::FIVE_PARAM);
    assert!(r.radial_velocity.is_nan());
}

#[test]
fn nulls_and_flags() {
    let row = "5,10.0,20.0,null,null,null,null,null,12.5,null,,null,null,null,null,null,null,3,\"True\",\"False\",\"True\",\"True\",\"False\",2016.0";
    let r = parse(row).unwrap();
    assert!(r.parallax.is_nan() && r.flux_bp.is_nan() && r.flux_rp.is_nan());
    assert_eq!(r.flux_g, 12.5);
    assert_eq!(r.flags, flag::XP_CONTINUOUS | flag::DUPLICATED | flag::QSO_CANDIDATE);
    assert_eq!((r.ruwe_milli, r.nu_eff_1e4), (0, 0));
}

#[test]
fn malformed_rows_are_errors_not_records() {
    for (from, to) in [
        ("310.95707253757945", "410.0"),
        ("310.95707253757945", "NaN"),
        ("310.95707253757945", "null"),
        ("-4.6247897820669985", "-94.0"),
        (",31,", ",7,"),
        (",31,", ",3,"),
        ("\"False\"", "\"maybe\""),
        ("2016.0", "2017.5"),
        (",2016.0", ""),
        ("2016.0", "2016.0,1"),
    ] {
        assert!(ROW.contains(from));
        let e = parse(&ROW.replacen(from, to, 1));
        assert!(e.is_err(), "{from} -> {to} was accepted: {e:?}");
    }
    assert!(Columns::from_header("source_id,ra").is_err());
}

#[test]
fn stream_skips_ecsv_comments_and_counts() {
    let s = format!("# %ECSV 1.0\n# ---\n{HEADER}\n{ROW}\n{ROW}\n");
    let mut n = 0;
    let t = read_csv(s.as_bytes(), |_| { n += 1; Ok(()) }).unwrap();
    assert_eq!((n, t.rows, t.five_param, t.with_g, t.with_rv), (2, 2, 2, 2, 0));
    assert!(read_csv(format!("{HEADER}\n").as_bytes(), |_| Ok(())).is_err());
}

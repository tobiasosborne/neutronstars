use ns_sky::xp::*;
fn row(bp: &str, rp: &str) -> String {
    format!("source_id,solution_id,bp_coefficients,bp_coefficient_correlations,bp_n_relevant_bases,rp_n_relevant_bases,rp_coefficients\n42,7,{bp},\"(1,2,3)\",21,18,{rp}\n")
}
fn arr(k: f32, n: usize) -> String {
    format!("\"({})\"", (0..n).map(|i| format!("{}", k * i as f32)).collect::<Vec<_>>().join(", "))
}
#[test]
fn quoted_arrays_parse() {
    let mut got = vec![];
    let n = read_csv(row(&arr(0.5, 55), &arr(-2.0, 55)).as_bytes(), |r| got.push(*r)).unwrap();
    assert_eq!(n, (1, 0));
    let r = got[0];
    assert_eq!((r.source_id, r.n_bp, r.n_rp, r.bp[54], r.rp[1]), (42, 21, 18, 27.0, -2.0));
}
#[test]
fn short_or_broken_arrays_are_errors() {
    for bad in [arr(1.0, 54), arr(1.0, 56), arr(1.0, 55).replace("3,", "x,"), arr(1.0, 55).replace("3,", "NaN,")] {
        assert!(read_csv(row(&bad, &arr(1.0, 55)).as_bytes(), |_| ()).is_err(), "{bad}");
    }
}

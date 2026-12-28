//! R5 for the X-ray blackbody, over the published range of extinction.
use ns_phot::{blackbody_f_nu, km_per_kpc, R5Harness};
use std::path::Path;

fn main() -> ns_phot::Result<()> {
    let refs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../refs");
    let h = R5Harness::load(&refs)?;
    // obs.rxj1856-xray-kt-chandra, obs.rxj1856-xray-bb-r-over-d
    let t = 63.5 * ns_core::cgs::EV / ns_core::cgs::K_B;
    let rd = km_per_kpc(36.7);
    let bb = move |nu: f64| blackbody_f_nu(t, rd, nu);
    println!("blackbody kT_inf = 63.5 eV (T_inf = {t:.0} K), R_inf/D = 36.7 km/kpc\n");
    for r in h.scan_a_v(&bb, &[0.0, 0.05, 0.12, 0.20])? {
        println!("{r}\n");
    }
    for (a, want) in [(1500.0, "7.1 +- 0.4"), (2500.0, "7.1 +- 0.3"), (4700.0, "7.3 +- 0.3")] {
        println!("optical excess at {a} A, A_V = 0.05: Kaplan 2011 {want}, computed {:.2}", h.excess_at(&bb, 0.05, a)?);
    }
    let p = h.fit_power_law(0.05, 2500.0)?;
    println!("power law at A_V = 0.05: F(2500 A) = ({:.2} +- {:.2})e-18 (Kaplan 4.25 +- 0.07), alpha = {:.2} +- {:.2} (3.94 +- 0.06), chi^2 = {:.1} (2.6)",
        p.f_ref * 1e18, p.f_error * 1e18, p.alpha, p.alpha_error, p.chi2);
    Ok(())
}

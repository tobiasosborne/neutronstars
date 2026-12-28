//! Interstellar photoelectric absorption at X-ray energies.

/// Edges of the Morrison & McCammon (1983) table inside our band, keV.
pub const EDGES_KEV: [f64; 7] = [0.100, 0.284, 0.400, 0.532, 0.707, 0.867, 1.303];

/// (upper edge keV, c0, c1, c2) of refs/morrison_mccammon_1983_ism Table 2:
/// "Cross section per hydrogen atom" (c0 + c1 E + c2 E^2) E^-3 1e-24 cm^2.
const MM83: [(f64, f64, f64, f64); 14] = [
    (0.100, 17.3, 608.1, -2150.0),
    (0.284, 34.6, 267.9, -476.1),
    (0.400, 78.1, 18.8, 4.3),
    (0.532, 71.4, 66.8, -51.4),
    (0.707, 95.5, 145.8, -61.1),
    (0.867, 308.9, -380.6, 294.0),
    (1.303, 120.6, 169.3, -47.7),
    (1.840, 141.3, 146.8, -31.5),
    (2.471, 202.7, 104.7, -17.0),
    (3.210, 342.7, 18.7, 0.0),
    (4.038, 352.2, 18.7, 0.0),
    (7.111, 433.9, -2.4, 0.75),
    (8.331, 629.0, 30.9, 0.0),
    (10.000, 701.2, 25.2, 0.0),
];

/// Cross section per hydrogen atom, cm^2 (published fit, a labelled stub).
pub fn sigma_mm83(e_kev: f64) -> f64 {
    assert!((0.030..=10.0).contains(&e_kev), "sigma_mm83: E = {e_kev} keV outside [0.03, 10]");
    let (_, c0, c1, c2) = MM83.into_iter().find(|r| e_kev <= r.0).unwrap();
    (c0 + (c1 + c2 * e_kev) * e_kev) / (e_kev * e_kev * e_kev) * 1e-24
}

/// Ground-state photoionisation cross section of a hydrogenic ion of charge z
/// (Stobbe 1930, exact nonrelativistic dipole), cm^2. Own evaluation.
pub fn sigma_hydrogenic(e_kev: f64, z: f64) -> f64 {
    use crate::consts::*;
    // const.rydberg-energy-ev
    let i = 13.605693122994e-3 * z * z;
    if e_kev < i {
        return 0.0;
    }
    let a0 = HBAR / (ALPHA_F * M_E * C_LIGHT);
    let pi = std::f64::consts::PI;
    let x = i / e_kev;
    let pre = 512.0 * pi * pi / 3.0 * ALPHA_F * a0 * a0 / (z * z) * x.powi(4);
    if e_kev == i {
        return pre * (-4.0f64).exp();
    }
    let eta = (i / (e_kev - i)).sqrt();
    pre * (-4.0 * eta * (1.0 / eta).atan()).exp() / -(-2.0 * pi * eta).exp_m1()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hydrogen_threshold_and_table_consistency() {
        let s = sigma_hydrogenic(13.605693122994e-3, 1.0);
        println!("sigma_H(threshold): expected 6.304e-18 [Verner 1996 / Stobbe], computed {s:.4e} tol 1e-20");
        assert!((s - 6.304e-18).abs() < 1.0e-20);
        // hydrogen alone must stay below the table and carry a plausible share
        for e in [0.1, 0.15, 0.2, 0.28] {
            let f = sigma_hydrogenic(e, 1.0) / sigma_mm83(e);
            println!("H share of MM83 at {e} keV: {f:.3}");
            assert!(f > 0.05 && f < 0.5);
        }
    }
}

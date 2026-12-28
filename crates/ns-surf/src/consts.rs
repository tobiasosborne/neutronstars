//! Physical constants in CGS-Gaussian, each from a `truth/entries/const*.toml`
//! record (CODATA 2018 and IAU nominal values, SI as printed, converted here).
//! `ns-core` owns the workspace constants; these are the same numbers and a
//! test compares them once that crate is merged.

/// const.speed-of-light, cm/s
pub const C_LIGHT: f64 = 2.99792458e10;
/// const.planck, erg s
pub const H_PLANCK: f64 = 6.62607015e-27;
/// hbar = h / 2 pi (exact), erg s
pub const HBAR: f64 = H_PLANCK / (2.0 * std::f64::consts::PI);
/// const.boltzmann, erg/K
pub const K_B: f64 = 1.380649e-16;
/// const.fine-structure
pub const ALPHA_F: f64 = 7.2973525693e-3;
/// const.electron-mass, g
pub const M_E: f64 = 9.1093837015e-28;
/// const.proton-mass, g
pub const M_P: f64 = 1.67262192369e-24;
/// const.atomic-mass-constant, g
pub const M_U: f64 = 1.66053906660e-24;
/// const.gravitational-constant, cm^3 g^-1 s^-2
pub const G_NEWTON: f64 = 6.67430e-8;
/// const.electronvolt (exact 2019 SI), erg
pub const EV: f64 = 1.602176634e-12;
/// IAU 2015 B3 nominal solar mass parameter, cm^3 s^-2
pub const GM_SUN: f64 = 1.3271244e26;
/// parsec = 648000/pi au, au = 149597870700 m (IAU 2012 B2), cm
pub const PARSEC: f64 = 1.495978707e13 * 648000.0 / std::f64::consts::PI;
/// Thomson cross section from alpha and m_e, cm^2
pub const SIGMA_T: f64 = 8.0 / 3.0 * std::f64::consts::PI * R_E * R_E;
/// Classical electron radius alpha hbar / (m_e c), cm
pub const R_E: f64 = ALPHA_F * HBAR / (M_E * C_LIGHT);
/// e^2 = alpha hbar c (Gaussian; the project decision in NOTATION_DECISIONS)
pub const E2: f64 = ALPHA_F * HBAR * C_LIGHT;
/// Stefan-Boltzmann constant 2 pi^5 k^4 / (15 h^3 c^2)
pub const SIGMA_SB: f64 = 2.0 * PI5 * K_B * K_B * K_B * K_B
    / (15.0 * H_PLANCK * H_PLANCK * H_PLANCK * C_LIGHT * C_LIGHT);
const PI2: f64 = std::f64::consts::PI * std::f64::consts::PI;
const PI5: f64 = PI2 * PI2 * std::f64::consts::PI;

/// Elementary charge in esu, sqrt(alpha hbar c).
pub fn e_esu() -> f64 {
    E2.sqrt()
}
/// Electron cyclotron angular frequency e B / (m_e c), rad/s
/// (rt.cond-electron-cyclotron-energy).
pub fn omega_ce(b: f64) -> f64 {
    e_esu() * b / (M_E * C_LIGHT)
}

/// Planck function B_nu(T), erg s^-1 cm^-2 Hz^-1 sr^-1 (rt.planck-function-bnu).
#[inline]
pub fn planck_nu(nu: f64, t: f64) -> f64 {
    debug_assert!(nu > 0.0 && t > 0.0, "planck_nu: nu = {nu}, T = {t}");
    let x = H_PLANCK * nu / (K_B * t);
    2.0 * H_PLANCK * nu * nu * nu / (C_LIGHT * C_LIGHT) / x.exp_m1()
}

/// Photon energy in keV to frequency in Hz.
pub fn kev_to_hz(e: f64) -> f64 {
    e * 1e3 * EV / H_PLANCK
}
pub fn hz_to_kev(nu: f64) -> f64 {
    nu * H_PLANCK / (1e3 * EV)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn derived_constants_match_codata() {
        // const.stefan-boltzmann 5.670374419e-8 W m^-2 K^-4; const.thomson 6.6524587321e-29 m^2
        for (name, got, want, tol) in [
            ("sigma_SB", SIGMA_SB, 5.670374419e-5, 1e-9),
            ("sigma_T", SIGMA_T, 6.6524587321e-25, 1e-9),
            ("e_esu", e_esu(), 4.80320471257e-10, 1e-9),
            ("parsec", PARSEC, 3.085677581491367e18, 1e-14),
            ("hbar omega_ce(1e13 G)/keV", HBAR * omega_ce(1e13) / (1e3 * EV), 115.77, 1e-4),
        ] {
            println!("{name}: expected {want:.10e} computed {got:.10e} rel err {:.1e} tol {tol:.0e}", got / want - 1.0);
            assert!((got / want - 1.0).abs() < tol);
        }
    }
}

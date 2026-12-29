//! CODATA 2018 constants in CGS-Gaussian units.
//! Values: truth/ entries const.* (refs/tiesinga_2021_codata2018.txt), converted as
//! truth/NOTATION_DECISIONS.md prescribes.

/// const.speed-of-light, cm/s
pub const C: f64 = 2.997_924_58e10;
/// const.planck, erg s
pub const H: f64 = 6.626_070_15e-27;
/// hbar = h / 2 pi, erg s
pub const HBAR: f64 = H / (2.0 * std::f64::consts::PI);
/// const.boltzmann, erg/K
pub const KB: f64 = 1.380_649e-16;
/// const.electron-mass, g
pub const ME: f64 = 9.109_383_701_5e-28;
/// const.proton-mass, g
pub const MP: f64 = 1.672_621_923_69e-24;
/// const.elementary-charge, esu (project conversion e[esu] = 10 c[m/s] e[C])
pub const E: f64 = 1.602_176_634e-19 * 2.997_924_58e9;
/// const.thomson-cross-section, cm^2
pub const SIGMA_T: f64 = 6.652_458_732_1e-25;
/// const.fine-structure
pub const ALPHA_F: f64 = 7.297_352_569_3e-3;
/// 1 keV in erg (const.electron-volt)
pub const KEV: f64 = 1.602_176_634e-9;
/// Stefan-Boltzmann constant 2 pi^5 k^4 / (15 h^3 c^2), erg cm^-2 s^-1 K^-4 (const.stefan-boltzmann)
pub const SIGMA_SB: f64 = {
    let pi = std::f64::consts::PI;
    2.0 * pi * pi * pi * pi * pi * KB * KB * KB * KB / (15.0 * H * H * H * C * C)
};
/// QED critical field m_e^2 c^3 / (e hbar), G (opacity.field-qed-bq)
pub const B_Q: f64 = ME * ME * C * C * C / (E * HBAR);

/// Planck function B_nu(T), erg s^-1 cm^-2 Hz^-1 sr^-1, and dB/dlnT.
#[inline]
pub fn planck(nu: f64, t: f64) -> (f64, f64) {
    let x = H * nu / (KB * t);
    let p = 2.0 * H * nu * nu * nu / (C * C);
    let em = (-x).exp();
    let den = -(-x).exp_m1();
    let b = p * em / den;
    (b, b * x / den)
}

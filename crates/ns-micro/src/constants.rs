//! CODATA 2018 constants in CGS-Gaussian units.
//!
//! Truth entries: `const.speed-of-light`, `const.planck`, `const.hbar`,
//! `const.elementary-charge`, `const.boltzmann`, `const.electron-mass`,
//! `const.proton-mass`, `const.fine-structure`, `const.rydberg-energy-joule`,
//! `const.bohr-radius`. SI values as printed there, converted by the factors
//! of `truth/NOTATION_DECISIONS.md` ("CODATA").

/// Speed of light, cm/s (`const.speed-of-light`, exact).
pub const C: f64 = 2.997_924_58e10;
/// Planck constant, erg s (`const.planck`, exact).
pub const H: f64 = 6.626_070_15e-27;
/// Reduced Planck constant, erg s.
pub const HBAR: f64 = H / (2.0 * std::f64::consts::PI);
/// Elementary charge, esu (`const.elementary-charge` x 10 c[m/s]).
pub const E: f64 = 1.602_176_634e-19 * 2.997_924_58e9;
/// Boltzmann constant, erg/K (`const.boltzmann`, exact).
pub const KB: f64 = 1.380_649e-16;
/// Electron mass, g (`const.electron-mass`).
pub const ME: f64 = 9.109_383_701_5e-28;
/// Proton mass, g (`const.proton-mass`).
pub const MP: f64 = 1.672_621_923_69e-24;
/// Electron-proton mass ratio.
pub const ME_MP: f64 = ME / MP;
/// Mass per electron-proton pair of ionised hydrogen, g. The rest mass of the
/// binding energy (1e-8 relative) is neglected.
pub const MH: f64 = ME + MP;
/// Fine-structure constant (`const.fine-structure`).
pub const ALPHA_F: f64 = 7.297_352_569_3e-3;
/// Rydberg energy, erg (`const.rydberg-energy-joule`).
pub const RY: f64 = 2.179_872_361_103_5e-11;
/// Bohr radius, cm (`const.bohr-radius`).
pub const A0: f64 = 5.291_772_109_03e-9;
/// Electron volt, erg (`const.electron-volt`).
pub const EV: f64 = 1.602_176_634e-12;

/// Atomic field `B_0 = m_e^2 c e^3 / hbar^3`, G (`opacity.field-atomic-b0`).
pub fn b_atomic() -> f64 {
    ME * ME * C * E * E * E / (HBAR * HBAR * HBAR)
}
/// QED field `B_Q = m_e^2 c^3 / (e hbar)`, G (`opacity.field-qed-bq`).
pub fn b_qed() -> f64 {
    ME * ME * C * C * C / (E * HBAR)
}
/// Thomson cross section, cm^2 (`opacity.thomson-cross-section`).
pub fn sigma_t() -> f64 {
    let re = E * E / (ME * C * C);
    8.0 * std::f64::consts::PI / 3.0 * re * re
}
/// Electron cyclotron angular frequency, rad/s (`opacity.cyclotron-energy-electron`).
pub fn omega_ce(b: f64) -> f64 {
    E * b / (ME * C)
}
/// Proton cyclotron angular frequency, rad/s (`opacity.notation-photon-cyclotron`).
pub fn omega_cp(b: f64) -> f64 {
    E * b / (MP * C)
}

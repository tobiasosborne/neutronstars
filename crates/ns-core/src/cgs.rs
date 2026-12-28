//! CGS-Gaussian constants, all computed from [`crate::si`].
//!
//! Power-of-ten factors follow `const.erg-joule` (1 erg = 1e-7 J),
//! `const.gauss-tesla` and `truth/NOTATION_DECISIONS.md`.

use crate::si;
use std::f64::consts::PI;

/// Newton square root, usable in constants.
const fn sqrt(x: f64) -> f64 {
    assert!(x > 0.0 && x < f64::INFINITY);
    // Halve the exponent for a first guess within a factor of two.
    let mut y = f64::from_bits((x.to_bits() >> 1) + (1023_u64 << 51));
    let mut i = 0;
    while i < 8 {
        y = 0.5 * (y + x / y);
        i += 1;
    }
    y
}

/// Gauss per tesla. `const.gauss-tesla`
pub const GAUSS_PER_TESLA: f64 = 1e4;

/// Speed of light, cm s^-1. `const.speed-of-light`
pub const C: f64 = si::C * 1e2;
/// Gravitational constant, cm^3 g^-1 s^-2. `const.newtonian-gravitation`
pub const G: f64 = si::G * 1e3;
/// Planck constant, erg s. `const.planck`
pub const H: f64 = si::H * 1e7;
/// Reduced Planck constant h/(2 pi), erg s. `const.hbar`
pub const HBAR: f64 = H / (2.0 * PI);
/// Boltzmann constant, erg K^-1. `const.boltzmann`
pub const K_B: f64 = si::K_B * 1e7;
/// Electron volt, erg. `const.electron-volt`
pub const EV: f64 = si::E * 1e7;
/// Kilo-electron volt, erg.
pub const KEV: f64 = EV * 1e3;
/// Electron mass, g. `const.electron-mass`
pub const M_E: f64 = si::M_E * 1e3;
/// Proton mass, g. `const.proton-mass`
pub const M_P: f64 = si::M_P * 1e3;
/// Atomic mass constant, g. `const.atomic-mass-constant`
pub const M_U: f64 = si::M_U * 1e3;
/// Electron rest energy m_e c^2, erg. `const.electron-mass-energy-mev`
pub const ME_C2: f64 = M_E * C * C;
/// Fine-structure constant. `const.fine-structure`
pub const ALPHA_F: f64 = si::ALPHA_F;

/// Gaussian elementary charge e = sqrt(alpha_f hbar c), esu
/// (`pipeline.constant-set`; the SI bridge 10 c e_SI is a cross-check only).
pub const E_ESU: f64 = sqrt(ALPHA_F * HBAR * C);
/// Stefan-Boltzmann constant (pi^2/60) k^4/(hbar^3 c^2), erg cm^-2 s^-1 K^-4.
/// `const.stefan-boltzmann`
pub const SIGMA_SB: f64 = PI * PI / 60.0 * K_B * (K_B / HBAR) * (K_B / HBAR) * (K_B / HBAR) / (C * C);
/// First radiation constant 2 pi h c^2, erg cm^2 s^-1. `const.first-radiation-constant`
pub const C_1: f64 = 2.0 * PI * H * C * C;
/// Second radiation constant h c/k, cm K. `const.second-radiation-constant`
pub const C_2: f64 = H * C / K_B;
/// Bohr radius hbar/(alpha_f m_e c), cm. `const.bohr-radius`
pub const A_0: f64 = HBAR / (ALPHA_F * M_E * C);
/// Classical electron radius alpha_f^2 a_0, cm. `const.classical-electron-radius`
pub const R_E: f64 = ALPHA_F * ALPHA_F * A_0;
/// Thomson cross section (8 pi/3) r_e^2, cm^2. `const.thomson-cross-section`
pub const SIGMA_T: f64 = 8.0 * PI / 3.0 * R_E * R_E;
/// Hartree energy alpha_f^2 m_e c^2, erg. `const.hartree-energy`
pub const E_H: f64 = ALPHA_F * ALPHA_F * ME_C2;
/// Rydberg energy E_h/2, erg. `const.rydberg-energy-joule`
pub const RY: f64 = 0.5 * E_H;
/// Rydberg constant Ry/(h c), cm^-1. `const.rydberg-constant`
pub const R_RY: f64 = RY / (H * C);
/// Bohr magneton e hbar/(2 m_e c) (Gaussian), erg G^-1. `const.bohr-magneton`
pub const MU_B: f64 = E_ESU * HBAR / (2.0 * M_E * C);

/// Astronomical unit, cm. `const.au`
pub const AU: f64 = si::AU * 1e2;
/// Parsec 648000/pi au, cm. `const.parsec`
pub const PC: f64 = 648_000.0 / PI * AU;
/// Nominal solar mass parameter, cm^3 s^-2. `const.gm-sun-nominal-cgs`
pub const GM_SUN_N: f64 = si::GM_SUN_N * 1e6;
/// Nominal solar mass (GM)^N_sun/G with CODATA G, g; inherits u_r(G) = 2.2e-5.
/// Prefer GM products. `const.m-sun-nominal-cgs`
pub const M_SUN_N: f64 = GM_SUN_N / G;

//! Values typed exactly as printed (CODATA 2018 Table XXXI, IAU resolutions),
//! in SI. Only this file contains typed physical digits.

/// Speed of light, m s^-1, exact. `const.speed-of-light`
pub const C: f64 = 299_792_458.0;
/// Newtonian constant of gravitation, m^3 kg^-1 s^-2. `const.newtonian-gravitation`
pub const G: f64 = 6.674_30e-11;
/// Planck constant, J s, exact. `const.planck`
pub const H: f64 = 6.626_070_15e-34;
/// Elementary charge, C, exact. `const.elementary-charge`
pub const E: f64 = 1.602_176_634e-19;
/// Boltzmann constant, J K^-1, exact. `const.boltzmann`
pub const K_B: f64 = 1.380_649e-23;
/// Electron mass, kg. `const.electron-mass`
pub const M_E: f64 = 9.109_383_701_5e-31;
/// Proton mass, kg. `const.proton-mass`
pub const M_P: f64 = 1.672_621_923_69e-27;
/// Atomic mass constant, kg. `const.atomic-mass-constant`
pub const M_U: f64 = 1.660_539_066_60e-27;
/// Fine-structure constant, dimensionless. `const.fine-structure`
pub const ALPHA_F: f64 = 7.297_352_569_3e-3;
/// Vacuum permeability, N A^-2. Cross-checks only. `const.vacuum-permeability`
pub const MU_0: f64 = 1.256_637_062_12e-6;
/// Vacuum permittivity, F m^-1. Cross-checks only. `const.vacuum-permittivity`
pub const EPSILON_0: f64 = 8.854_187_812_8e-12;
/// Astronomical unit, m, exact. `const.au`
pub const AU: f64 = 149_597_870_700.0;
/// Nominal solar mass parameter (GM)^N_sun, m^3 s^-2, exact. `const.gm-sun-nominal`
pub const GM_SUN_N: f64 = 1.327_124_4e20;

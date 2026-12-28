# ns-core API

The one module of physical constants (`pipeline.constant-set`). No dependencies,
no features, all `f64`. Merge it with `git merge lane/render` and delete private
constants.

## `ns_core::cgs`: what you use (CGS-Gaussian, computed from `si`)

| name | meaning | unit |
|---|---|---|
| `C G H HBAR K_B` | c, G, h, h/2pi, k_B | cm/s, cm^3 g^-1 s^-2, erg s, erg s, erg/K |
| `EV KEV ME_C2` | electron volt, keV, m_e c^2 | erg |
| `M_E M_P M_U` | electron, proton, atomic mass constant | g |
| `ALPHA_F E_ESU` | fine structure, e = sqrt(alpha hbar c) | 1, esu |
| `SIGMA_SB C_1 C_2` | Stefan-Boltzmann, 2 pi h c^2, hc/k | erg cm^-2 s^-1 K^-4, erg cm^2/s, cm K |
| `A_0 R_E SIGMA_T` | Bohr radius, classical electron radius, Thomson | cm, cm, cm^2 |
| `RY E_H R_RY MU_B` | Rydberg and Hartree energy, Rydberg constant, Bohr magneton | erg, erg, cm^-1, erg/G |
| `AU PC` | astronomical unit, parsec = 648000/pi au | cm |
| `GM_SUN_N M_SUN_N` | nominal solar GM; GM/G (carries u_r(G) = 2.2e-5) | cm^3 s^-2, g |
| `GAUSS_PER_TESLA` | 1e4 | |

r_g = 2 GM/c^2 comes from `GM_SUN_N` times the mass in nominal suns, never from grams.

## `ns_core::si`: the printed digits (SI)

`C G H E K_B M_E M_P M_U ALPHA_F MU_0 EPSILON_0 AU GM_SUN_N`. Cross-checks only.

## `ns_core::spectral` (nu in Hz, lambda in cm, T in K)

- `planck_nu(nu, t)` -> B_nu, erg s^-1 cm^-2 Hz^-1 sr^-1
- `nu_from_lambda_cm`, `lambda_cm_from_nu`, `nu_from_kev`, `kev_from_nu`
- `i_lambda_from_i_nu(i_nu, nu)` (per cm of wavelength), `i_nu_from_i_lambda`
- `jy(f)` -> erg s^-1 cm^-2 Hz^-1

Every function panics on a non-finite or non-positive argument, with its value.

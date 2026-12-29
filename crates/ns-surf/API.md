# ns-surf API (v0, 2026-12-28)

What the star is made of, how hot and how magnetised each patch is, and the
radiance that leaves it. CGS-Gaussian, `f64`, frequency `nu` in Hz, `I_nu` in
erg s^-1 cm^-2 Hz^-1 sr^-1, angles in rad, T in K, B in G. Symbols follow
`truth/NOTATION_DECISIONS.md`. Every call asserts its domain and panics with
the offending values.

## For `render`: radiance of a surface point

```rust
/// One labelled, weighted parameter set of the ensemble.
pub struct StarParams {
    pub label: String,        // unique, printable on the frame
    pub weight: f64,          // ensemble weight, sums to 1 over the ensemble
    pub mass_g: f64, pub radius_cm: f64, pub distance_cm: f64,
    pub b_pole: f64,          // G, polar field of the GR dipole
    pub t_pole: f64,          // K, local T_s at the magnetic pole
    pub map: MapKind,         // temperature-map prescription (see below)
    pub obliquity: f64,       // alpha_B: spin axis to magnetic axis
    pub inclination: f64,     // i: spin axis to the line of sight to Earth
    pub model: ModelKind,     // Blackbody | HAtmosphere | ThinH{..} | Condensed{ions, eta_rho}
    pub n_h: f64, pub a_v: f64,   // interstellar, NOT applied by radiance()
}

pub fn ensemble() -> Vec<StarParams>;           // the pipeline.surface-parameters node

/// Immutable, Send + Sync. Build once per parameter set.
pub struct Star { /* ... */ }
impl Star {
    pub fn new(p: &StarParams) -> Star;
    /// Stokes radiance leaving the surface, in the static surface rest frame.
    ///  n_hat: unit vector from the star's centre to the surface point, star frame
    ///  k_hat: unit photon direction in the local static orthonormal frame,
    ///         expressed in the same star axes; k_hat . n_hat = mu in (0, 1]
    ///  phi_rot: rotation phase in rad
    pub fn radiance(&self, n_hat: [f64;3], k_hat: [f64;3], phi_rot: f64, nu: f64) -> Stokes;
    /// The same for many frequencies at once: the form to use per pixel.
    pub fn radiance_spectrum(&self, n_hat: [f64;3], k_hat: [f64;3], phi_rot: f64,
                             nu: &[f64], out: &mut [Stokes]);
    pub fn patch(&self, n_hat: [f64;3], phi_rot: f64) -> Patch;
}

/// Q > 0: E vector perpendicular to the plane of (n_hat, k_hat). U > 0: E at
/// +45 deg from that s axis towards p, with s = n x k / |n x k|, p = s x k.
/// V follows C_sp: V = -2 Im C_sp (see `condensed`). The (n, k) plane is the
/// orbital plane of the ray in Schwarzschild, so this basis is carried
/// unchanged along the geodesic: the camera needs one rotation only.
pub struct Stokes { pub i: f64, pub q: f64, pub u: f64, pub v: f64 }

/// Local state of a surface point.
pub struct Patch {
    pub t_s: f64,             // K, local effective temperature
    pub b: f64,               // G, |B| local static frame
    pub b_hat: [f64;3],       // unit field direction, star axes
    pub theta_bn: f64,        // field to outward normal, [0, pi]
    pub theta_b: f64,         // magnetic colatitude, [0, pi]
    pub g_s: f64,             // cm s^-2
}
```

**Star axes.** Right-handed, `z` along the spin axis, `x` such that the
direction to Earth is `(sin i, 0, cos i)`. At `phi_rot = 0` the magnetic axis is
`(sin alpha_B, 0, cos alpha_B)`; it turns towards `+y`. The renderer owns the
rotation from these axes to ICRS (the position angle of the spin axis is not
known; it is a labelled free choice).

`radiance` contains no redshift, no lensing, no interstellar absorption.
Doppler from the 7 s spin (v/c < 4e-5) is neglected and stated.

## For `phot`: the star from Earth

```rust
/// Unabsorbed F_nu at Earth (erg s^-1 cm^-2 Hz^-1) at observer-frame nu.
pub fn earth_spectrum(p: &StarParams, phi_rot: f64, nu_obs: &[f64], out: &mut [f64]);
pub fn earth_spectrum_phase_mean(p: &StarParams, nu_obs: &[f64], out: &mut [f64]);
```
Convert to `F_lambda` and extinguish with your `A_lambda / A_V` and `p.a_v`.

## For `atm`: the condensed lower boundary

```rust
/// 2x2 complex reflection matrix r[out][in], basis (s, p), of a smooth
/// condensed surface under vacuum; `Ions::{Free, Fixed}` is the ensemble axis.
pub struct CondensedSurface { pub b: f64, pub t: f64, pub z: f64, pub a: f64,
                              pub eta_rho: f64, pub ions: Ions, /* damping */ }
impl CondensedSurface {
    /// mu > 0 cosine of incidence, theta_bn, phi_k = photon azimuth from the
    /// (B, n) plane, nu in Hz.
    pub fn reflect(&self, nu: f64, mu: f64, theta_bn: f64, phi_k: f64) -> Mat2c;
    /// Mode reflectivities R[M][M'] (M out, M' in; 0 = X, 1 = O), nearly
    /// transverse exterior modes with ellipticities K_X(in), K_X(out).
    pub fn mode_reflectivity(&self, nu: f64, mu: f64, theta_bn: f64, phi_k: f64,
                             modes_in: &ModePair, modes_out: &ModePair) -> [[f64;2];2];
    /// Emitted coherency (B_nu/2)(1 - r r^+), as Stokes.
    pub fn emission(&self, nu: f64, mu: f64, theta_bn: f64, phi_k: f64) -> Stokes;
}
```
If `atm` defines a boundary trait, `ns-surf` implements that trait and this
section shrinks to the constructor.

## Status

v0 is the promise. `worklog/2026-12-28-surf.md` says what is green.

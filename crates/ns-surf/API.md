# ns-surf API

What the star is made of, how hot and how magnetised each patch is, and the
radiance that leaves it. CGS-Gaussian, `f64`, frequency `nu` in Hz, `I_nu` in
erg s^-1 cm^-2 Hz^-1 sr^-1, angles in rad, T in K, B in G. Symbols follow
`truth/NOTATION_DECISIONS.md`. Every call asserts its domain and panics with
the offending values.

## For `render`: radiance of a surface point (`ensemble`)

```rust
pub struct StarParams {        // one labelled, weighted member
    pub label: String,         // unique, printable on the frame
    pub weight: f64,           // sums to 1 over the ensemble
    pub mass_g: f64, pub radius_cm: f64, pub distance_cm: f64,
    pub b_pole: f64,           // polar field of the GR dipole
    pub t_pole: f64,           // local T_s at the magnetic pole
    pub map: MapKind,          // Uniform | Slab{chi} | FluxTube{depth, chi} | Caps{edge, cold}
    pub obliquity: f64, pub inclination: f64,  // spin to magnetic axis, spin to Earth
    pub model: ModelKind,      // Blackbody | Condensed{ions, eta_rho} | ThinH{ions, eta_rho, y}
                               // | HydrogenRe{ions, column}
    pub n_h: f64, pub a_v: f64,       // interstellar, NOT applied by radiance()
    pub chi2: f64, pub chi2_hst: f64, // of this member, all data and HST alone
}
pub fn ensemble() -> Vec<StarParams>;   // pipeline.surface-parameters, data/ensemble.tsv
pub fn parse(text: &str) -> Vec<StarParams>;

impl Star {                    // immutable, Send + Sync; build once per member
    pub fn new(p: &StarParams) -> Star;
    /// `HydrogenRe` needs the table of solved layers.
    pub fn with_table(p: &StarParams, table: Arc<atmos::LayerTable>) -> Star;
    pub fn patch(&self, n: [f64; 3], phi_rot: f64) -> Patch;   // t_s, b, b_hat, theta_bn, theta_b, g_s
    pub fn radiance_spectrum(&self, n: [f64; 3], k: [f64; 3], phi_rot: f64, nu: &[f64], out: &mut [Stokes]);
    pub fn radiance(&self, n: [f64; 3], k: [f64; 3], phi_rot: f64, nu: f64) -> Stokes;
    /// Unabsorbed F_nu at Earth at one phase, over the whole lensed disc.
    pub fn earth_spectrum(&self, phi_rot: f64, nu_obs: &[f64], out: &mut [f64], n_mu: usize);
}
```

`n` is the unit vector from the star's centre to the surface point; `k` is the
photon direction in the local static orthonormal frame, in the same star axes,
with `k . n = mu` in (0, 1]. The spectrum is the static surface rest frame's:
no redshift, no lensing, no interstellar absorption. Doppler shifts of the 7 s
spin (v/c < 4e-5) are neglected.

**Stokes.** Q > 0: E perpendicular to the plane of (n, k). U > 0: E at +45 deg
from s = n x k / |n x k| towards p = s x k. V = -2 Im C_sp. The (n, k) plane is
the orbital plane of the ray in Schwarzschild, so this basis is carried
unchanged along the geodesic: the camera needs one rotation only. `V = 0` for
the hydrogen models.

**Star axes.** Right-handed, `z` along the spin axis, `x` such that the
direction to Earth is `(sin i, 0, cos i)`. At `phi_rot = 0` the magnetic axis is
`(sin alpha_B, 0, cos alpha_B)`; it turns towards `+y`. The renderer owns the
rotation from these axes to ICRS; the position angle of the spin axis is
unknown and is a labelled free choice.

## For `atm`: the condensed lower boundary

`atmos::CondensedBase::new(&Condensed::iron(ions, 1.0), b)` implements
`ns_atm::transfer::LowerBoundary` with the part of R that is even in phi (the
odd part cancels over the disc). `condensed::mode_reflectivity` gives the
2 x 2 matrix [reflected][incident], order [X, O], at one signed azimuth.

## Models behind one interface

`kernel::SpectralModel` returns I/B_nu, averaged over the two signs of the
photon azimuth: `BlackbodySurface`, `surfaces::Condensed` (free or fixed ions),
`layer::ThinLayer` (isothermal ionised hydrogen, a limit), `atmos::LayerTable`
(hydrogen in radiative equilibrium, solved by lane `atm`'s code over my iron;
0.1 to 15 g/cm^2, 2.1e12 G and up; names BASE-MATTER, e.g. `free-partial`).

`partial::PartialMicro` is partially ionised hydrogen (lane `micro`'s
`Matter::Partial`) as an `ns_atm::medium::Medium`: equilibrium and bound
opacities tabulated per field in (rho, T), kept on disk (`save`, `load`), with
declared extensions below 1.8e5 K and above lane `micro`'s upper edge. Lane
`atm` can use it as it is for semi-infinite atmospheres. Call `prepare` with the
frequencies that must be exact; those the solver adds between them are
interpolated. `sound_field` moves off fields (by parts in 1e7) where lane `micro`'s atom at
rest breaks down, e.g. 3e12 G.

`atmos::Patch` spreads the spectrum of one solved layer over the whole star, the
star of the published atmosphere fits (`patch-NAME`, from `re_layer patch=FILE`).

`kernel::StarKernel` turns any of them into a linear operator from the
temperature map to the phase-resolved flux; `model::Problem` adds absorption,
response folding, photometry and chi^2.

## Programs

| bin | what it prints |
|---|---|
| `fold_letg`, `fold_pn`, `fit_bb` | reduction of the X-ray data, blackbody fits per instrument |
| `layer_table` | solves the equilibrium hydrogen layers, one file per field; `check` compares fluxes and rays between the nodes with direct solutions |
| `re_layer` | one hydrogen layer, ionised or partial: temperatures, X-ray colour, optical excess (depends on the X-ray band; the fits decide); `patch=FILE` writes its spectrum |
| `fit_joint`, `profile_b` | best fits, and profiles in B_pole |
| `r5_table` | best fit per family, judged by lane `phot`'s harness on `Star`'s spectrum; `pin=8:0.05` holds A_V, `timing=0` drops the spin-down prior |
| `recover` | injection and recovery |
| `posterior` | posteriors and the rows of `data/ensemble.tsv` |
| `bench_star` | speed |

State and results: `worklog/2026-12-28-surf.md`.

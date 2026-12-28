# ns-micro API (lane `micro`)

Hydrogen and radiation in a strong field, computed here, no fits and no
borrowed tables. CGS-Gaussian, `f64`, frequency `nu` in Hz, temperature K, `b`
in G, density g cm^-3, opacity cm^2 g^-1. Everything is in the local rest frame
of the plasma. Status of each item is in `worklog/2026-12-28-micro.md`.

## Conventions

- Mode index `j`: `0` = X (extraordinary, PLCH04 j = 1), `1` = O (ordinary,
  PLCH04 j = 2). X is always the mode with `|K_j| <= 1` (E mostly
  perpendicular to the k-B plane). At the vacuum resonance the *labels* X/O
  swap character, the *branches* `+/-` are continuous: see `ModeOpacity::beta`.
- Polarisation index `a`: `0,1,2` = `alpha_pol = -1, 0, +1` in frame z || B.
  `-1` carries the electron cyclotron resonance, `+1` the proton one (PC03).
- `mu_b = cos(theta_kB)`, signed, in [-1, 1]. Opacities are even in `mu_b`.
- Time dependence exp(-i omega t), so absorption is `Im eps > 0`.
- LTE. `kappa_abs` includes the stimulated-emission factor `1 - exp(-u)`.

## Calls

```rust
use ns_micro::{Micro, Config, Matter, Line, Point};

// One object per field strength. Cheap for Matter::Ionised.
let m = Micro::new(Config { b: 1.0e13, matter: Matter::Ionised })?;

// One object per photon frequency. Runs the exact kernels at Chebyshev nodes in
// ln T and certifies the resulting polynomial. Build once, share across threads.
let line: Line = m.line(nu)?;

// One object per (rho, T). Carries the EOS. Rebuild it when T changes.
let pt: Point = m.point(rho, t)?;

// Hot path, target < 200 ns, both modes, all processes.
let o: ModeOpacity = line.eval(&pt, mu_b);

// Same with exact d/dlnrho and d/dlnT (forward-mode, not differenced).
let d: ModeOpacityD = line.eval_d(&pt, mu_b);
```

```rust
pub struct ModeOpacity {
    pub kappa_abs: [f64; 2],     // true absorption per mode (free-free + bound)
    pub kappa_sca: [f64; 2],     // total scattering out of mode j, into both modes
    pub e2: [[f64; 3]; 2],       // |e_{j,alpha}|^2, rows sum to 1
    pub sigma_sca: [f64; 3],     // scattering opacity per polarisation, cm^2/g
    pub n_ref: [f64; 2],         // real refractive index of each mode
    pub k_ell: [f64; 2],         // ellipticity K_j (PLCH04), |K_0| <= 1 <= |K_1|
    pub beta: f64,               // beta_pol; changes sign at the vacuum resonance
}
```

Redistribution (dipole, exact for the cold-plasma cross sections, azimuth
averaged) from (j, mu) to (j', mu'):

    d kappa_sca(j,mu -> j',mu') / dmu' = (3/4) * sum_a e2[j][a](mu) * sigma_sca[a] * e2[j'][a](mu')

so `kappa_sca[j]` equals its integral over `mu'` in [-1,1] summed over `j'`
in the transverse-mode limit `n -> 1`.

`ModeOpacityD` has the same fields, each value replaced by
`D2 { v, r, t }` = value, d/dlnrho at fixed T, d/dlnT at fixed rho.

## Equation of state

```rust
let e: Eos = pt.eos;    // or m.eos(rho, t)?
pub struct Eos {
    pub p: D2,        // gas pressure, dyn cm^-2 (no radiation pressure)
    pub n_e: D2,      // free electrons, cm^-3
    pub x_ion: D2,    // ionised fraction of all protons, 1 for Matter::Ionised
    pub u: D2,        // internal energy, erg g^-1
    pub s: D2,        // entropy, erg g^-1 K^-1
}
```

## Vacuum resonance

```rust
let v: Option<VacuumResonance> = line.vacuum_resonance(mu_b, t)?;
pub struct VacuumResonance {
    pub rho_v: f64,       // density where beta_pol = 0 at this nu, mu_b
    pub gamma_h: f64,     // adiabaticity gamma = gamma_h * H_rho, per cm
}
// P(no jump) = 1 - exp(-pi/2 * gamma_h * H_rho), H_rho = |ds/dln rho| along the ray
```

## Domain

`1e11 <= b <= 1e14`, `5e4 <= T <= 1e7`, `1e-8 <= rho <= 1e3` for
`Matter::Ionised`; `2e5 <= T <= 1e6`, `1e-4 <= rho <= 1e3` for `Matter::Partial`.
Outside it every constructor returns `Err` with the offending values. `eval`
only `debug_assert`s, because its inputs were checked when `line` and `pt`
were built.

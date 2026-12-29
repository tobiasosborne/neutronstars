# ns-micro API (lane `micro`)

Hydrogen and radiation in a strong field, computed here, no fits and no
borrowed tables. CGS-Gaussian, `f64`, frequency `nu` in Hz, temperature K, `b`
in G, density g cm^-3, opacity cm^2 g^-1. Everything is in the local rest frame
of the plasma. Status of each item is in `worklog/2026-12-28-micro.md`.

## Conventions

- Mode index `j`: `0` = X (extraordinary, PLCH04 j = 1), `1` = O (ordinary,
  PLCH04 j = 2). X is always the mode with `|K_j| <= 1` (E mostly
  perpendicular to the k-B plane). At the vacuum resonance the *labels* X/O
  swap character, the *branches* `+/-` are continuous: see `beta` below.
- Polarisation index `a`: `0,1,2` = `alpha_pol = -1, 0, +1` in frame z || B.
  `-1` carries the electron cyclotron resonance, `+1` the proton one (PC03).
- `mu_b = cos(theta_kB)`, signed, in [-1, 1]. Opacities are even in `mu_b`.
- Time dependence exp(-i omega t), so absorption is `Im eps > 0`.
- LTE. `kappa_abs` includes the stimulated-emission factor `1 - exp(-u)`.

## Calls

```rust
use ns_micro::{Micro, Config, Matter, Line, Point};

// One object per field strength. Cheap for Matter::Ionised.
let m = Micro::new(Config { b: 1.0e13, matter: Matter::Ionised, non_born: NonBorn::default() })?;

// Partially ionised hydrogen, the physical choice below 1e6 K at 1e13 G. The first call
// for a field solves every atomic state (minutes, on RAYON_NUM_THREADS threads) and writes
// a 30 MB file into `dir`; later calls read it. The file is keyed by field, grid and code
// version. Share one `Micro` between threads.
let m = Micro::cached(Config { b: 1.0e13, matter: Matter::Partial, non_born: NonBorn::default() }, dir)?;

// One object per photon frequency. Runs the exact kernels at Chebyshev nodes in
// ln T and certifies the resulting polynomial: `line.cert` is the largest relative
// residual measured off the nodes. 0.05-0.15 s, so build once, in parallel, and share.
// Matter::Partial: 0.2-0.6 s and 0.36 MB per line; `line.removed` is the largest share of
// spurious negative absorption that was set to zero (1e-4 to 1e-2).
let line: Line = m.line(nu)?;

// One object per (rho, T). Carries the EOS. Rebuild it when T changes.
let pt: Point = m.point(rho, t)?;

// Hot path, target < 200 ns, both modes, all processes.
let o: ModeOpacity = line.eval(&pt, mu_b);

// Same with exact d/dlnrho and d/dlnT (forward-mode, not differenced).
let d: ModeOpacityD = line.eval_d(&pt, mu_b);

// Several angles at one (nu, rho, T): do the angle-independent part once.
let slab = line.slab(&pt);            // or line.slab_d(&pt)
let o = slab.at(mu_b);
// slab.kappa_abs_a, slab.sigma_sca: opacities per cyclic polarisation, no mode mixing.
// line.bound_abs(&pt): the part of slab.kappa_abs_a due to bound electrons.
```

```rust
pub struct Opacity<R> {          // ModeOpacity = Opacity<f64>, ModeOpacityD = Opacity<D2>
    pub kappa_abs: [R; 2],       // true absorption per mode (free-free + bound)
    pub kappa_sca: [R; 2],       // total scattering out of mode j, into both modes
    pub e2: [[R; 3]; 2],         // |e_{j,alpha}|^2, rows sum to 1
    pub sigma_sca: [R; 3],       // scattering opacity per polarisation, cm^2/g
    pub n2: [R; 2],              // Re n^2 of each mode; <= 0 means evanescent
    pub k: [R; 2],               // [K_X, 1/K_O], both of modulus <= 1 (PLCH04 K_j)
    pub beta: [R; 2],            // beta_pol = beta[0]/beta[1]; vacuum resonance: beta[0] = 0
}
```

`NonBorn::default()` is `Auto`: exact electron waves along the field for `Partial`, the
zero-field ratio of PC03 for `Ionised`. The latter has the wrong sign in a quantising
field, but it stands in for the bound states that `Ionised` lacks. `NonBorn::None` is the
Born approximation. `DistortedWaves` with `Ionised` is an error.

Redistribution (dipole, exact for the cold-plasma cross sections, azimuth
averaged) from (j, mu) to (j', mu'):

    d kappa_sca(j,mu -> j',mu') / dmu' = (3/4) * sum_a e2[j][a](mu) * sigma_sca[a] * e2[j'][a](mu')

so `kappa_sca[j]` equals its integral over `mu'` in [-1,1] summed over `j'`
for modes that are complete, `sum_j' e2[j'][a](mu')` integrating to 4/3. That holds up
to the longitudinal field component, which is O(1 - n^2).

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
let v: Option<VacuumResonance> = line.vacuum_resonance(&m, mu_b, t)?; // None: outside [1e-9, 1e3]
pub struct VacuumResonance {
    pub rho_v: f64,       // density where beta_pol = 0 at this nu, mu_b
    pub gamma_h: f64,     // adiabaticity gamma = gamma_h * H_rho, per cm
    pub dn: f64,          // |n_X - n_O| there
}
v.p_jump(h_rho)           // exp(-pi/2 gamma): the photon jumps between the continuous
                          // branches and so keeps its X/O label. 1 - p_jump is the
                          // probability of X <-> O conversion. H_rho = |ds/dln rho|, cm.
```

## Domain

`1e11 <= b <= 1e14`, `1e13 <= nu <= 1e20`, `5e4 <= T <= 1e7`, `1e-9 <= rho <= 1e3` for
`Matter::Ionised`.

`Matter::Partial`: `2e12 <= b <= 1e14`, `1.8e5 <= T <= m.partial().unwrap().t_max()` (1.87e6 K at
1e13 G, proportional to B), `1e-8 <= rho <= 1e3`, `0.272 eV <= h nu <= 1.63 keV`. Inside this box
`point` also returns `Err` where the gas is unstable or too strongly coupled: at 1e13 G
above about 300 g/cm^3 at 4e5 K. That is the edge of a first-order transition, not a bug;
a hot atmosphere does not reach it. No molecules.

Outside the domain every constructor returns `Err` with the offending values. `eval`
only `debug_assert`s, because its inputs were checked when `line` and `pt`
were built.

# ns-phot: API

The instrument between a model spectrum at Earth and a measured magnitude.
Status words: **frozen** = code against it; **draft** = names may still move.

## Units and frames

- Input spectrum: flux density at Earth, `F_nu` in erg s^-1 cm^-2 Hz^-1, as a
  function of the frequency *received at Earth*, `nu` in Hz. Redshift, dilution
  `(R_inf/D)^2` and any limb darkening are already applied by the caller.
  Interstellar extinction is **not** applied by the caller: pass `a_v` here.
- `a_v`: visual extinction in mag. An explicit argument everywhere, never a
  default. The published range is 0.05 to 0.12 (Kaplan 2011, vKK 2001), and it
  moves F606W by 0.067 mag, more than the photometric error.
- Magnitudes: `MagSystem::{St, Ab, Vega}`.
- Domain of the bands: 1140 A to 11000 A (nu = 2.7e14 to 2.7e15 Hz).

## Fast path: what a likelihood calls (frozen)

```rust
use ns_phot::{FastPhot, R5Harness};

let h = R5Harness::load(&refs_dir)?;      // measured tables, observations
let fast: FastPhot = h.fast_smooth()?;    // certified for smooth spectra
// or, when your spectrum lives on a fixed frequency grid:
let fast: FastPhot = h.fast_on_grid(&nu_grid_hz)?;

let nu: &[f64] = fast.nodes_hz();         // evaluate YOUR spectrum here, once
let f_nu: Vec<f64> = nu.iter().map(|&n| my_spectrum(n)).collect();

let mut mags = [0.0; ns_phot::MAX_BANDS];
fast.mags_into(&f_nu, a_v, &mut mags)?;   // one magnitude per band, no allocation
let chi2 = h.chi2(&fast, &f_nu, a_v)?;     // against the R5 observations
let cert = fast.certify_planck(1e5)?;     // proven bound for T_inf >= 1e5 K
let est  = fast.error_bound_smooth(&f_nu)?; // estimate for any one spectrum
```

- The band functionals are linear in `F_nu`, so all quadrature happens once, at
  construction. A call is one small matrix-vector product plus one logarithm per
  band. `a_v` may differ on every call, in `[0, 0.5]`.
- `fast_smooth`: you evaluate the spectrum at a few dozen nodes. Accurate to 1e-6
  relative to the slow path for spectra that are analytic across the UV-optical
  (blackbodies, scattering or free-free atmospheres without lines there).
- `fast_on_grid`: your grid must cover the bands. Between grid points the spectrum
  is *defined* as linear in `F_nu/nu^2` against `ln nu`; for that interpolant the
  result equals the slow path to rounding, whatever features it holds.

### Cheapest route for a likelihood over a model grid

Band integrals are linear in the spectrum, so project each model spectrum **once**:
`let m: Moments = fast.moments(&f_nu)?`. Then interpolate, scale by `(R/D)^2` and add
with `Moments::add_scaled`, and finish with `fast.mags_from_moments(&m, a_v, &mut mags)`.
The spectrum is then never touched inside the chain.

## The R5 harness (frozen)

```rust
let table: R5Report = h.evaluate(&|nu_hz| f_nu, a_v)?;  // slow, bounded path
println!("{table}");            // band, observed, error, model, pull, excess factor
table.verdict                   // R5Verdict::{Pass, Fail}
table.excess_factor             // least-squares grey factor model must be raised by
let scan = h.scan_a_v(&spec, &[0.0, 0.05, 0.12, 0.20])?;  // ensemble axis
```

Verdict rule, fixed before any surface model was run: **Pass** needs every
HST band of the verdict set within 2 published sigma *and* a chi^2 probability of at
least 0.05. `strict` additionally reports whether every band is within 1 sigma.
Verdict set: WFPC2 F170W, F300W, F450W, F606W (van Kerkwijk & Kulkarni 2001). The
Walter 2010 F475W point is printed but does not vote: its paper does not state
the magnitude system.

## Slow path (frozen)

```rust
Passband::load(refs_dir, BandId::Wfpc2F606w)?   // product of measured components
band.throughput(lambda_angstrom) -> f64
band.mean_f_lambda(&spec, &ext, a_v)? -> Bounded // value and absolute error bound
band.magnitude(&spec, &ext, a_v, MagSystem::St)? -> Bounded
Extinction::ccm89(r_v)?.a_lambda_over_a_v(lambda_angstrom)?  // 0.1 um to 3.3 um
blackbody_f_nu(t_inf_k, r_inf_over_d, nu_hz)     // pi B_nu (R/D)^2
```

`BandId` covers every HST mode in Kaplan 2011 Tables 3 and 4 plus ACS/HRC F475W.

## Failure

Every function returns `Result<_, PhotError>` and names the offending value.
Nothing is clamped or extrapolated: a band outside your grid, a negative or
non-finite flux and an `a_v` outside the certified range are errors.

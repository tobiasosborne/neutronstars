# ns-atm API (lane `atm`)

Radiation leaving a plane-parallel, magnetised hydrogen atmosphere, in both
normal modes. CGS, `f64`, nu in Hz, `I_nu` in erg s^-1 cm^-2 Hz^-1 sr^-1, local
surface frame (no redshift: the consumer applies I_nu/nu^3 invariance).

## Local frame and directions (binding for `surf` and `render`)

- z = outward normal n. x = direction of the tangential part of B, so
  B_hat = (sin T, 0, cos T) with T = `theta_bn` in [0, pi/2] (`\theta_{Bn}`).
  A field that points inward is replaced by -B: mode intensities depend on B
  only through its axis.
- Emergent ray k = (sqrt(1-mu^2) cos phi, sqrt(1-mu^2) sin phi, mu), mu in (0,1],
  phi = `\varphi_k` in [0, 2 pi) measured from the B-n plane. I(phi) = I(-phi).
- cos theta_kB = mu cos T + sqrt(1-mu^2) sin T cos phi.
- Mode order is `[X, O]` = j = 1, 2 everywhere. In thermal equilibrium each mode
  carries B_nu/2. X: electric vector along k x B. O: in the k-B plane.
  Stokes at emission, Q reference axis = projection of B on the sky:
  I = I_X + I_O, Q = I_O - I_X, U = V = 0 (the escaping modes are linear to
  O(1/|beta|); vacuum birefringence outside carries them adiabatically).

## 1. What a medium must offer (implemented by `micro`, stubbed here)

```rust
pub struct Response {          // at one (nu, rho, T); basic polarisations alpha = +1, -1, 0 in THIS order
    pub abs:  [f64; 3],        // kappa^a_alpha, true absorption, cm^2/g, stimulated emission included
    pub scat: [f64; 6],        // cm^2/g: s_{++}, s_{--}, s_{00}, s_{+-}, s_{+0}, s_{-0}
                               // s_ab = sum_species kappa_T,sp a_a a_b ; kappa^s of a mode follows from it
    pub eps_m1: f64, pub eta_m1: f64, pub g: f64,  // Re(epsilon)-1, Re(eta)-1, Re(g), plasma only (HL03 sign of g)
    pub eta_im: f64,           // Im(eta) = (c/omega) rho kappa_0: collisional width of the plasma resonance
}
pub trait Medium: Sync {
    fn label(&self) -> String;                  // opacity source, copied into every result
    fn field(&self) -> f64;                     // B in G; 0 = unmagnetised
    fn vacuum(&self) -> Vacuum;                 // {a_hat, q, m}, zero to switch vacuum polarisation off
    fn density(&self, p: f64, t: f64) -> f64;   // rho(P, T), g/cm^3
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response;
    fn conductive_opacity(&self, rho: f64, t: f64) -> f64 { f64::INFINITY }
}
```

Mode vectors, K_j, K_z,j, the vacuum resonance, P_jump, angle dependence and
mode-exchange scattering are all derived from `Response` inside `ns-atm`. For an absorption coefficient use
`ModeState::squares` (|e_alpha|^2 with damping), not the squares of `ModeState::vectors`.

## 2. What a lower boundary must offer (implemented by `surf`)

```rust
pub struct SurfaceOptics { pub r: [[f64; 2]; 2] }  // r[j][j'] = R_{jj'}: incident mode j' -> reflected mode j
pub trait LowerBoundary: Sync {
    fn label(&self) -> String;
    /// Reflected ray k = (mu, phi), incident ray = its specular partner (-mu, phi).
    fn optics(&self, nu: f64, t: f64, mu: f64, phi: f64, theta_bn: f64) -> SurfaceOptics;
}
```

Upward intensity at the base: I_j = sum_j' R_jj' I_j'(down) + (1 - sum_j' R_jj') B_nu(T_b)/2.
The emissivity is derived from R (Kirchhoff), so an isothermal enclosure is
exact by construction. `BlackBase` (R = 0) is built in. A semi-infinite
atmosphere uses the diffusion condition and no `LowerBoundary`.

## 3. Solving one model

```rust
let medium = IonisedMicro::new(b, true);      // fully ionised hydrogen from ns-micro
// Collision rates are computed when first needed and shared by all fields of the process. To keep them:
CoulombTable::shared(Rates::Exact).save(path)?;   // and .load(path)? at the next start
let spec = ModelSpec { teff, gravity, theta_bn, column: Extent::SemiInfinite /* or Finite(y in g/cm^2) */ };
let atm  = solve(&medium, None /* or Some(&base) */, &spec, &SolverConfig::default())?;   // Err if not converged
atm.m, atm.temperature, atm.density       // column mass g/cm^2, K, g/cm^3 at the depth nodes
atm.report                                // iterations, residual history, flux and equilibrium errors, opacity label
let i: Vec<[f64; 2]> = atm.emergent(&medium, base, nu, &[(mu, phi), ...])?;   // exact formal solution, [X, O]
let f = atm.flux(&medium, base, nu);      // F_nu of both modes, erg s^-1 cm^-2 Hz^-1
let patch = atm.patch(&medium, base, &Layout::default())?;         // the interpolant of this one model
```

## 4. The grid product and its interpolant

```rust
let grid  = AtmGrid::load(path)?;                       // built by `cargo run --release -p ns-atm --bin atm-grid`
let p     = ModelPoint { teff, b, theta_bn, gravity, column };
let patch = grid.bind(&p)?;                             // once per surface element
let patch = grid.bind_band(&p, (nu_lo, nu_hi))?;        // the same for one band only, cheaper in proportion
let [ix, io] = patch.intensity(nu, mu, phi)?;           // hot path, no allocation; semi-infinite, or over a BLACK base
let [ix, io] = patch.intensity_over(nu, mu, phi, &r)?;  // finite column over a reflecting base
let t     = patch.t_base();                             // K, temperature of the base (finite columns)
let tm    = grid.profile(&p)?;                          // Vec<(m, T)>, 129 depths
grid.certificate()                                      // rms, 99 % and largest errors on models and rays between the nodes
grid.label()                                            // opacity source and boundary used
```

- `r` of `intensity_over` is `LowerBoundary::optics(nu, patch.t_base(), mu, phi, theta_bn).r` for the same ray. The
  temperature structure is that of the base the grid was solved with; `r` must belong to the same surface.
- Range: 5e-4 to 20 keV, mu in (0, 1], any phi, the ranges of the axes. Photon energies are local, before redshift.
- Out-of-domain arguments return `Err(AtmError::Domain)`, never a clamp or an extrapolation.
- A grid over another base: `Build { axes, layout, config, label }`, `compute(&medium, Some(&base), Some(dir))`,
  `AtmGrid::compress`, `certificate`, `certify`, `save`; `bin/atm-grid.rs` shows it. Interrupted builds continue.
- Files are little-endian 64-bit words with a checksum; `load` refuses damaged or foreign files.

## 5. What the numbers mean

- Fully ionised hydrogen. No bound states, although hydrogen is partially ionised at 4e5 K and 1.5e13 G.
- Coherent scattering, no conduction, no radiation pressure.
- Within 0.01 rad of the field axis the beam is narrow and the errors are larger (see the certificate). Within
  sin^2 < 2 |g| Im(eta) (1e-5 rad at 1 eV, 3e-3 rad at 28 eV) I_X and I_O may be exchanged; their sum is right.
- At the proton cyclotron line the labels X and O swap; the tables never interpolate across it.

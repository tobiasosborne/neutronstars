# ns-sky — API for consumers (lane `render`)

The sky at RX J1856.5-3754: every Gaia DR3 source, the bright stars Gaia
misses (Hipparcos), and the Sun, moved to the star's position.

## Frame, epoch, units

- Directions are unit vectors in ICRS axes, **towards** the source (the
  direction you look, not the photon's), as seen by an inertial observer at
  the position of RX J1856, far outside its gravity, **at rest with respect to
  the neutron star** (its 192 km/s tangential motion is a 2.2' aberration and
  is already applied, for points and diffuse light alike). Apply your camera
  tetrad, light bending and Doppler factor on top. That is the asymptotic
  static frame of the Schwarzschild spacetime.
- Camera event: on Earth's past light cone at J2016.0, i.e. the moment at
  which the light Gaia-era observers see left RX J1856. Light travel times
  from every star to the camera are solved for.
- CGS: `F_nu` erg s^-1 cm^-2 Hz^-1, `I_nu` erg s^-1 cm^-2 Hz^-1 sr^-1, nu in Hz.
- Interstellar extinction is what the Sun sees (PRD: changed extinction at the
  camera is out of scope).

## Data

`Sky::open(dir)` memory-maps a projected catalogue directory. Default:
`/home/tobias/neutronstars/refs/data/big/sky/catalogue/<name>/`

| name | content |
|------|---------|
| `tier0` | Hipparcos + Gaia G < 8.5 + the Sun, no diffuse light. First light. |
| `full`  | **use this**: 161 507 867 points (G < 17 at the camera) + diffuse light of 1 644 746 804 fainter sources, 3.2 GB |
| `dev`   | the first 60 of 3386 Gaia files: a patch of sky for testing the diffuse path |
| `tier0-sun` | observer at the Sun, for the identity test; not for pictures |

Not built yet, one pass of `sky_build --build ...` over the archive (command in the worklog):
`full-sun` (identity, deep), `full-s001`, `full-s002` (distances resampled from their
posteriors), `full-d108`, `full-d134` (the star nearer or farther).

Same format and same calls for all of them; switch by changing the directory.

## Calls

```rust
use ns_sky::{Sky, Star, Route};

let sky = Sky::open(dir)?;                       // checks magic, sizes, version

// Point sources ------------------------------------------------------------
// Every star within `radius` (rad) of unit vector `centre` whose G-band mean
// flux is >= `min_flux`. Order is unspecified. Cells are flux-sorted, so a
// high threshold touches almost no memory.
sky.for_each_in_cone(centre: [f64; 3], radius: f64, min_flux: f64, |s: Star| { .. });
sky.for_each(min_flux: f64, |s: Star| { .. });   // whole sky
sky.par_cells()                                  // rayon: split by sky cell
sky.sun() -> Option<Star>                        // the Sun, also in the catalogue

// Fast path: structure-of-arrays batches of up to 64 stars of one cell
sky.for_each_batch(cell, min_flux, |b: &Batch| { /* b.n, b.dx/dy/dz[i], b.recs[i].flux/.sed */ });
sky.cells_in_cone(centre, radius)                // the cells that can touch a cone

pub struct Star {
    pub dir: [f64; 3],     // unit vector, frame above
    pub flux_g: f64,       // <F_nu> through the Gaia G band, erg/s/cm^2/Hz, at RX J1856
    pub sed: u32,          // spectral shape id
    pub distance_pc: f64,  // from RX J1856
    pub route: Route,      // where the spectrum came from (see below)
}

// Spectrum: F_nu(nu) = flux_g * shape(sed, nu). Shapes have <shape>_G = 1.
sky.star_flux_nu(&s, nu) -> f64;                 // panics outside sky.nu_range()
sky.shape(sed) -> &[f32];                        // samples on sky.nu_grid()
sky.nu_grid() -> &[f64];                         // Hz, ascending, uniform in ln(nu)

// Diffuse light ------------------------------------------------------------
sky.diffuse_i_nu(dir: [f64; 3], nu: f64) -> f64; // I_nu; 0 for tier0
// Many frequencies per ray: 12 non-negative coefficients, bilinear between 3.4' pixels ...
sky.diffuse_spectrum(dir) -> [f32; DIFFUSE_K];   // I_nu = sum_k c[k] * basis_k(nu)
// ... times your own band integrals of the 12 basis spectra (or one frequency)
sky.diffuse_basis() -> (usize, &[f32]);          // (12, rows of nu_grid() samples)
sky.diffuse_at_nu(nu) -> [f32; DIFFUSE_K];
```

Diffuse light and points never overlap: a source is in exactly one of them. The
cut (G at the camera) is `sky.meta()["point_cut_g"]`.

Speed: build with `RUSTFLAGS="-C target-cpu=native"`. One thread (i7-1365U): on `full`,
8.6 ns of CPU time per star in batches = 1.17e8 stars/s, 13 ns star by star = 7.6e7/s;
`diffuse_spectrum` 145 ns per ray of a picture (measured at load average 76).

Fast path: bake your own colour table once per Doppler factor,
`table[sed] = integral shape(sed, nu') * response`, then multiply by `flux_g`.
Shapes are few (<= 65536) and stars are many. Shape 0 is the Sun.

Doppler: a star seen with `g = nu_obs/nu_sky` has
`F_nu_obs(nu) = g^3 * F_nu(nu/g) * dOmega_obs/dOmega_sky`; for a point source
moved by a pure boost that is `g * F_nu(nu/g)`. The magnification is yours.

`sky.nu_range()` covers 200 nm to 2000 nm so that visible light survives
Doppler factors 0.4 to 2.5. Each star's own data constrain 330 to 1050 nm.
Outside, a shape is the mean HST spectrum of stars of the same two colours (or,
where HST did not observe, a Planck tail).

## Routes (`Star::route`)

`XpOwn` reserved for a spectrum of the star's own from Gaia XP coefficients (no star
has it: our calibration did not beat `Bands`, see `oracle/xp_trial.py`);
`Bands` an HST-measured mean spectrum for the star's two colours, bent to its own
G, BP, RP; `HipBV` the same from Hipparcos Hp and V-I, through a relation measured
on common stars; `GOnly` only G is known (colour from the prior of its
sky neighbourhood); `SunMeasured` CALSPEC solar spectrum (measured to 960 nm, a
model atmosphere beyond).

How good a `Bands` spectrum is, from HST stars left out of the library: rms
2.4 % (median star) and 7 % (84th percentile) at 400-500 nm; 1.0 % and 2.6 % at
500-1000 nm; 8 % and 22 % at 330-400 nm.

## Not in the sky

Changed extinction: a cloud's dust shadow stays where the Sun sees it, although
the cloud itself is elsewhere in this sky (`oracle/extinction_shift.py`: median 36 deg
for the 8 clouds within 200 pc, 3 deg beyond 500 pc). It matters most towards
Corona Australis, 33 pc from the camera, and Ophiuchus, Lupus and Aquila (77-154 pc).

Solar-system bodies, diffuse galactic light (dust-scattered), zodiacal light,
nebular line emission, resolved galaxies beyond their Gaia-detected cores.

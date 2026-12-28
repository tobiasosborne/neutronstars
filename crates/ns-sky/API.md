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
| `full`  | deep point tier + diffuse light from every fainter Gaia source |
| `full-sNNN` | the same with distances resampled from their posteriors, seed NNN |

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
sky.sun() -> Star                                // the Sun, also in the catalogue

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
```

Fast path: bake your own colour table once per Doppler factor,
`table[sed] = integral shape(sed, nu') * response`, then multiply by `flux_g`.
Shapes are few (<= 65536) and stars are many.

Doppler: a star seen with `g = nu_obs/nu_sky` has
`F_nu_obs(nu) = g^3 * F_nu(nu/g) * dOmega_obs/dOmega_sky`; for a point source
moved by a pure boost that is `g * F_nu(nu/g)`. The magnification is yours.

`sky.nu_range()` covers 200 nm to 2000 nm so that visible light survives
Doppler factors 0.4 to 2.5. Data constrain 330 to 1050 nm; outside, the shapes
are model tails.

## Routes (`Star::route`)

`XpOwn` individual spectrum reconstructed by us from Gaia XP coefficients;
`Bands` our SED model solved for the star's own G, BP, RP; `HipBV` SED model
from Hipparcos Hp and B-V; `GOnly` only G is known (colour from the prior of its
sky neighbourhood); `SunMeasured` CALSPEC solar spectrum.

## Not in the sky

Solar-system bodies, diffuse galactic light (dust-scattered), zodiacal light,
nebular line emission, resolved galaxies beyond their Gaia-detected cores.

# ns-gr — API contract (v0.6, 2026-12-29, lane `gr`)

Everything geometric between an emitting point on the star and a pixel of a
free-falling camera. Written before the code so that `render` and `surf` can
start. Names below are frozen unless the log at the bottom says otherwise.

## Conventions

- **Units.** cm, s, rad, Hz at the boundary. `f64`.
- **World axes `W`.** A right-handed Cartesian triad centred on the star, axes
  parallel to ICRS at the star's position. Schwarzschild `(r, θ, φ)` maps to
  `W` as if flat: a point is `r · n` with `n` a unit `[f64; 3]`. Sky directions
  are unit vectors in `W` pointing **from the star toward the source**.
- **Static frame at a point.** The static-observer triad `(e_r, e_θ, e_φ)`
  (`gr.static-tetrad`) is identified with the Cartesian unit vectors
  `(r̂, θ̂, φ̂)` at that point, so a static-frame direction is a unit vector in `W`.
- **Camera axes.** `right = u_x`, `up = u_y`, `forward = a_cam`, with
  `right × up = -forward` (`gr.camera-projection-convention`). They are the
  spatial legs of the camera tetrad.
- **Sight direction** `N_cam` points toward the apparent source; the photon
  moves along `-N_cam`.
- **Pixels.** `(x, y)` are continuous pixel coordinates; the centre of pixel
  `(i, j)` is `(i + 0.5, j + 0.5)`; `x` grows to the right, `y` grows **down**
  (row order of the image files). `(cx, cy)` is where the optical axis pierces.
- **Body frame `B`.** Rotates with the star. `z_B` = spin axis. Longitude is
  measured from the body meridian which at Schwarzschild time `t = 0` lies along
  `Star::meridian`. `t = 0` and `tau = 0` at the camera's periastron.
- **Frequency ratio.** `g = nu_cam / nu_em` (star) or `nu_cam / nu_inf` (sky),
  always "camera over source". `I_cam(nu) = g³ I_em(nu / g)`.
- **Emission angle** is measured in the **co-rotating** surface frame from the
  outward normal. `cos_em ∈ [0, 1]`. That is the angle atmosphere models want.
- Out-of-domain input panics with the offending numbers (rule 5).
  Domain: `R > 1.5 r_g`, `r_cam > R`, `|v_surface| < c`. `Frame::new` needs
  `R >= 1.6 r_g`, and a star that turns by at most 1.2 rad during the light-time
  spread of its disc (1.4 solar masses, 12 km: 6.8e-5 s, so up to 1.75e4 rad/s; the
  equator reaches c at 2.0e4 rad/s).
- **Frame dragging is left out.** For moment of inertia `I = M R^2` it would move the
  image by 3.6e-5 / 2.5e-5 / 1.7e-5 / 1.0e-5 disc radii at `R = 1.6 / 2 / 2.7 / 4 r_g`
  for the 7.055 s spin, and change `g` by as much. Both grow in proportion to the spin.

## Star

```rust
pub struct Star { /* private */ }
impl Star {
    /// gm in cm^3 s^-2, radius in cm. No spin.
    pub fn new(gm: f64, radius: f64) -> Star;
    /// axis: unit vector in W; meridian: W direction of longitude 0 at t = 0
    /// (its component along axis is removed); omega in rad/s (coordinate time).
    pub fn with_spin(self, axis: [f64; 3], meridian: [f64; 3], omega: f64) -> Star;
    pub fn r_g(&self) -> f64;            // 2GM/c^2, cm
    pub fn radius(&self) -> f64;         // cm
    pub fn compactness(&self) -> f64;    // r_g / R
    pub fn one_plus_z(&self) -> f64;     // (1 - r_g/R)^(-1/2)
    pub fn b_max(&self) -> f64;          // R (1 - r_g/R)^(-1/2), cm
    pub fn axis(&self) -> [f64; 3];      // unit spin axis in W
    pub fn omega(&self) -> f64;          // rad/s
    pub fn psi_max(&self) -> f64;        // largest swept angle to infinity, rad
}
```

## Camera worldline

```rust
pub struct Orbit { /* private */ }
impl Orbit {
    /// Unbound geodesic. v_inf_over_c in (0,1); r_peri in cm (> R).
    /// peri_dir: W direction of periastron; normal: W direction of L
    /// (motion is counter-clockwise about it). normal is orthogonalised.
    pub fn new(star: &Star, v_inf_over_c: f64, r_peri: f64,
               peri_dir: [f64; 3], normal: [f64; 3]) -> Orbit;
    pub fn at_proper_time(&self, tau: f64) -> CameraEvent;   // s, 0 at periastron
    pub fn at_radius(&self, r: f64, outbound: bool) -> CameraEvent;
    pub fn proper_time_at_radius(&self, r: f64) -> f64;      // outbound leg, s
    pub fn asymptotic_directions(&self) -> ([f64; 3], [f64; 3]); // velocity in, out
}
pub struct CameraEvent {
    pub tau: f64, pub t: f64,       // s
    pub r: f64, pub phi: f64,       // cm, rad from periastron
    pub position: [f64; 3],         // unit vector r̂ in W
    pub velocity: [f64; 3],         // 3-velocity / c in the static frame, W axes
    pub gamma: f64,
    pub u: [f64; 4],                // u^t (1), u^r (cm/s), u^theta, u^phi (1/s)
    pub precession: f64,            // angle of the parallel-transported triad, rad
}
/// Cameras that are not on a geodesic (tests, Earth-distance renders).
impl CameraEvent { pub fn static_at(star: &Star, r: f64, position: [f64; 3]) -> CameraEvent; }
```

## Camera

```rust
pub enum Pointing {
    /// Optical axis on the aberrated image of the star's centre, up = orbit normal,
    /// then rolled by `roll` rad about the axis.
    TrackStar { roll: f64 },
    /// Gyroscope-fixed. The triad equals the TrackStar{roll} triad at proper
    /// time `tau_ref` and is parallel transported from there.
    Inertial { tau_ref: f64, roll: f64 },
}
pub enum Projection { Pinhole { f_px: f64 }, Equidistant { f_px: f64 } }
pub struct Camera { /* private */ }
impl Camera {
    pub fn new(star: &Star, orbit: &Orbit, tau: f64, pointing: Pointing,
               projection: Projection, width: u32, height: u32) -> Camera; // axis at image centre
    pub fn from_event(star: &Star, ev: CameraEvent, right: [f64; 3], up: [f64; 3],
               projection: Projection, width: u32, height: u32) -> Camera; // axes given as static-frame W vectors, boosted by the tetrad
    pub fn sight(&self, x: f64, y: f64) -> [f64; 3];      // N_cam in (right, up, forward)
    pub fn project(&self, n_cam: [f64; 3]) -> Option<(f64, f64)>;
    pub fn pixel_solid_angle(&self, x: f64, y: f64) -> f64; // sr of a unit pixel
    pub fn static_sight(&self, x: f64, y: f64) -> [f64; 3]; // static-frame sight direction, W axes
    pub fn sight_of_static(&self, k: [f64; 3]) -> ([f64; 3], f64); // inverse, and nu_cam/nu_static
    pub fn turned(self, n: [f64; 3]) -> Camera; // axis moved to the sight direction n (camera axes)
}
```

## Frame: the fast path

```rust
pub const RUN: usize = 128;          // write `RUN`, not the number
pub struct Frame { /* private: compiled certified 1-D maps + constant matrices */ }
impl Frame {
    pub fn new(star: &Star, cam: &Camera) -> Frame;        // well under 1 ms
    /// Trace `len <= RUN` pixels of row `j` starting at column `i0`.
    /// Pixel centres. `&self`, no allocation, no shared state: call it from any thread.
    pub fn trace_run(&self, i0: u32, j: u32, len: usize, out: &mut Run);
    /// The same in single precision, about twice as fast. Accuracy: what
    /// `certificate32` says, in typical frames 1e-5 rad for directions, 2e-6 in g and
    /// 2e-6 of the limb radius of sight-line displacement, 1e-3 pixel for a limb of 500.
    /// What f32 cannot hold is traced in f64 and rounded (same results, f64 speed):
    /// focal length < 696 px, field angle > 86 deg, equidistant images,
    /// gamma > 2, r > 1e12 R. `coverage` stays f64.
    pub fn trace_run32(&self, i0: u32, j: u32, len: usize, out: &mut Run32);
    /// Skip `k_body` and, on star pixels, `dir`: those entries are then
    /// meaningless. Everything else is written. Faster.
    pub fn without_vectors(self) -> Frame;
    /// The maps are compiled at first use. Call this (single = f32 tier) before
    /// handing the frame to a thread pool, or the first thread pays.
    pub fn warm_up(&self, single: bool);
    /// Same for arbitrary sub-pixel positions (adaptive antialiasing), inside the
    /// image or not. Equidistant: field angle <= pi. Pinhole: < 1e100 focal lengths.
    pub fn trace_points(&self, xs: &[f64], ys: &[f64], out: &mut Run);
    /// Same for unit sight directions in camera axes. A length within 1e-12 of 1
    /// is divided out, anything else is refused.
    pub fn trace_sights(&self, n: &[[f64; 3]], out: &mut Run);
    /// Rigorous bound on the error of every output of trace_run for this frame.
    pub fn certificate(&self) -> Certificate;
    /// The limb: a circle on the camera sky.
    pub fn limb(&self) -> Limb;                            // center: [f64;3], angular radius rad
    /// Fraction of pixel (i, j) covered by the star; 0 or 1 away from the limb.
    /// Error O((pixel/limb radius)^2). Panics below 8 pixels of limb radius: use `disc`.
    pub fn coverage(&self, i: u32, j: u32) -> f64;
    /// Same with `limb()` computed once by the caller. Use this in loops.
    pub fn coverage_with(&self, limb: &Limb, i: u32, j: u32) -> f64;
}

/// Structure of arrays, 32-byte aligned, valid for 0..len. Reuse one per thread
/// and do not write to it: the kernel remembers which fields are already zero.
/// `Run32` is the same with `f32` and `hit: [u32; RUN]`.
pub struct Run {
    pub len: usize,
    pub hits: usize,               // number of star pixels in the run
    pub hit: [u64; RUN],           // !0 = star, 0 = sky
    // star pixels: body-frame unit vector of the emitting point at the retarded
    // emission time. sky pixels: W unit vector of the asymptotic source direction.
    pub dir: [[f64; RUN]; 3],
    pub g: [f64; RUN],             // nu_cam/nu_em (star) or nu_cam/nu_inf (sky)
    // star pixels only (0 on sky pixels):
    pub colat: [f64; RUN],         // rad, from the spin axis
    pub lon: [f64; RUN],           // rad, body longitude, |lon| <= pi rounded to the format
                                   // (f32: 3.1415927, which is above pi); any value on the axis
    pub cos_em: [f64; RUN],        // co-rotating emission cosine, 0 <= cos_em <= 1
    pub k_body: [[f64; RUN]; 3],   // co-rotating photon direction at emission, B axes
    pub delay: [f64; RUN],         // t_cam - t_em, s (Schwarzschild time)
    pub pol: [[f64; RUN]; 2],      // (cos 2χ, sin 2χ), see Polarisation
}
```

**Polarisation.** At emission the reference axis `e_perp` is the unit vector
perpendicular to the plane (photon direction, surface normal) in the
co-rotating frame; `e_par` completes `(e_par, e_perp)` in that plane. Stokes
at emission: `Q_em > 0` along `e_perp`. After parallel transport `e_perp`
appears on the camera sky at angle `χ` from image-right toward image-up
(more exactly from the projection of `right` orthogonal to `N_cam`). So
`Q_cam = Q_em cos2χ - U_em sin2χ`, `U_cam = Q_em sin2χ + U_em cos2χ`, with `U`
positive at +45° from `e_perp` toward the axis that χ increases to, `V`
unchanged, then multiply all by `g³`. The angle of the surface field about the
ray is a surface question: use `k_body` and `dir`.

## Exact kernels (reference, any argument, any order)

```rust
pub mod exact {
    /// Swept azimuth from radius r_in (local ray angle alpha from outward radial)
    /// to r_out >= r_in, both in cm, no turning point between. r_out may be INFINITY.
    pub fn deflection(star_rg: f64, r_in: f64, alpha: f64, r_out: f64) -> f64;
    /// Inverse: emission angle that sweeps `psi` between the radii.
    pub fn emission_angle(star_rg: f64, r_in: f64, psi: f64, r_out: f64) -> f64;
    /// d(psi)/d(alpha) at fixed radii.
    pub fn deflection_jacobian(star_rg: f64, r_in: f64, alpha: f64, r_out: f64) -> f64;
    /// Swept azimuth from a camera at r to infinity for a ray whose sight line
    /// makes angle xi with the inward radial (through the turning point if xi < pi/2).
    pub fn sweep_to_infinity(star_rg: f64, r: f64, xi: f64) -> f64;
    /// Coordinate light time r_in -> r_out, s.
    pub fn light_time(star_rg: f64, r_in: f64, alpha: f64, r_out: f64) -> f64;
}
```

## Point sources

```rust
pub struct Image {
    pub order: u32,            // 0 primary, 1 secondary, 2.. relativistic
    pub sense: i8,             // +1 / -1: side of the star the light passes
    pub n_cam: [f64; 3],       // sight direction in camera axes
    pub pixel: Option<(f64, f64)>,
    pub magnification: f64,    // signed dΩ_cam/dΩ_source: flux gain at fixed g is |m|;
                               // unbounded for a source exactly behind the star
    pub g: f64,                // nu_cam / nu_inf
    pub occulted: bool,        // the star is in the way (position still returned)
}
impl Frame {
    /// All images with order <= max_order (at most images::MAX_ORDER = 10) of a source in W direction `s` at infinity.
    pub fn images(&self, s: [f64; 3], max_order: u32) -> Vec<Image>;
    /// Fast batch for catalogues: the primary and the secondary image only.
    /// Occulted entries have n_cam = 0, pixel = None, magnification = 0.
    pub fn images_batch(&self, s: &[[f64; 3]], out: &mut Vec<[Image; 2]>);
}
```
Point-source flux at the camera: `F_cam(nu) = |m| g³ F_inf(nu / g)`. (`dΩ` already
contains aberration, so there is no separate beaming factor.)

## Extended emission and the unresolved star

```rust
/// One node of an exact disc quadrature: evaluate the surface intensity there.
pub struct DiscNode {
    pub n_body: [f64; 3], pub colat: f64, pub lon: f64,
    pub cos_em: f64, pub k_body: [f64; 3],
    pub g: f64, pub pol: [f64; 2], pub delay: f64,
    pub weight: f64,           // sr on the camera sky
}
impl Frame {
    /// F_nu(nu) = Σ weight · g³ · I_em(nu/g, node). Spectrally convergent:
    /// Gauss-Legendre in cos(alpha) × trapezoid in azimuth.
    pub fn disc(&self, n_radial: usize, n_azimuth: usize) -> Vec<DiscNode>;
    /// dΩ_cam / dA (sr cm^-2) at a star pixel, dA = R² sin(colat) dcolat dlon of the
    /// rotating surface, retardation included. Negative on mirror images.
    pub fn surface_jacobian(&self, x: f64, y: f64) -> f64;
}
/// Static observer at infinity in W direction `obs`, for pulse profiles and
/// Earth-distance spectra. weights are in cm² (divide by D² for sr);
/// `delay` is relative to the radial ray from the sub-observer point;
/// `t` is the arrival time minus that ray's travel time; a node shines at t - delay.
/// Polarisation axes: up = spin axis projected on the sky, right = up x obs.
pub fn disc_at_infinity(star: &Star, obs: [f64; 3], t: f64,
                        n_radial: usize, n_azimuth: usize) -> Vec<DiscNode>;
```
Sum of the weights of `disc_at_infinity` is `π b_max²` to rounding.

## Certificate

```rust
pub struct Certificate {
    pub shift_star: f64, pub shift_sky: f64, // rad on the camera sky
    pub direction: f64,   // rad: `dir` (star and sky), `k_body`
    pub angles: f64,      // rad: `colat`, and `lon` x sin(colat)
    pub cos_em: f64,
    pub g_rel: f64,       // relative
    pub delay: f64,       // s
    pub pol: f64,         // divide by sqrt(1 - cos_em^2) sqrt(1 - n_right^2)
    pub truncation: f64,  // part of `direction` from the interpolation theorem
    pub coefficients: f64,// part of `direction` from the compiled coefficients
}
impl Frame {
    pub fn certificate(&self) -> Certificate;   // of trace_run, about 0.1 s
    pub fn certificate32(&self) -> Certificate; // of trace_run32
}
```
**Meaning.** For every sight line there is another one within `shift_*` of it
for which every output is the exact one up to the errors listed. The shift
is stated apart because at the limb the slope of the map is infinite: no kernel
in any precision can promise a flat error there.

- `certificate` holds for `trace_run`, `trace_points` and `trace_sights`, for any sight
  line, inside the image or not. `certificate32` holds for `trace_run32`.
- Sizes. Largest value in 120 random frames (`1.6 <= R/r_g <= 40`, `r - R` from `1e-6 R` to
  `1e6 R`, speeds to 0.6 c, equator to 0.3 c), f64 / f32: `direction` 4.5e-13 / 3.3e-5,
  `angles` 3.3e-13 / 3.4e-5, `cos_em` 6.8e-14 / 9.3e-6, `g_rel` 8.2e-14 / 1.3e-5,
  `delay` 1.1e-13 / 1.1e-5 of `r/c`, `pol` 4.1e-15 / 6.8e-7, `shift_sky`
  1.0e-13 / 1.8e-5 rad. Limits that a test keeps: `tests/certificate.rs`.
- `shift_*` grows like `gamma^3` (`shift_sky` 1.1e-4 rad at `gamma = 1e3`, f64). Near
  `gamma = 1e7` no digit is left and `certificate` panics instead of returning a number.
- The theorem and its proof are in `DERIVATION.md`, sections 6 and 7.

## Change log
- v0.1 first contract.
- v0.2 no name changed. Added `Star::axis/omega`, `Camera::static_sight/
  sight_of_static`, `Frame::trace_sights/coverage_with`, `disc::gauss_legendre`.
  Fixed the meaning of occulted entries in `images_batch`, of the area element
  in `surface_jacobian` and of the polarisation axes at infinity.
- v0.3 no name changed. Added the single-precision tier `Run32/trace_run32`,
  `without_vectors`, `warm_up`. A `Run` must be handed back unmodified.
- v0.4 `RUN` is 128 instead of 64 (5% faster). No name changed. The certified maps
  refuse `R < 1.6 r_g`.
- v0.5 `Certificate` has the fields above (`shift_star`, `shift_sky` and
  `coefficients` are new, `pol` has a denominator), `certificate32`,
  `Camera::turned`.
- v0.6 no name changed. The certificate covers every sight line, not only those of the
  image. `trace_sights` divides by the length. `cos_em <= 1` strictly. `Frame::new`
  refuses `R < 1.6 r_g` itself. `trace_run32` falls back to f64 in more cases (listed
  there). The accuracy of f32 is stated by the certificate; "1e-6" was too good.

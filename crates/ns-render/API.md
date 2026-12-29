# ns-render API (v1, 2026-12-29)

Turns (camera event, optics, star, sky) into spectral radiance. CGS, `nu` in Hz,
`I_nu` in erg s^-1 cm^-2 Hz^-1 sr^-1 in the camera frame. Vectors are
`[f64; 3]` along ICRS axes unless a comment says otherwise. Everything the
renderer consumes comes through four interfaces. Mocks carry the word `MOCK` in
their label, and the label goes into the frame manifest.

## What each lane plugs in

### `gr`: `trait Optics`

```rust
pub trait Optics: Sync {
    fn source(&self) -> Provenance;              // label + truth ids used
    fn star_radius_cm(&self) -> f64;
    fn r_g_cm(&self) -> f64;
    fn tau_range_s(&self) -> (f64, f64);
    fn event(&self, tau_s: f64) -> CameraEvent;  // tau = 0 at periastron
    fn lens(&self, r_cam_cm: f64) -> Box<dyn RadialLens + '_>;
}
pub struct CameraEvent {
    pub tau_s: f64, pub t_s: f64, pub r_cm: f64, pub phi_rad: f64,
    pub r_hat: [f64; 3],      // star centre -> camera
    pub orbit_normal: [f64; 3],
    pub beta: [f64; 3],       // velocity / c in the local static frame
    pub lapse: f64,           // sqrt(1 - r_g/r)
    pub gyro: [[f64; 3]; 3],  // parallel-transported triad, as components on the
                              // boosted static legs; identity at tau = 0
}
/// All angles in the local STATIC frame at the camera, measured from the
/// direction to the star's centre (-r_hat).
pub trait RadialLens: Sync {
    fn theta_limb(&self) -> f64;                 // apparent radius of the star
    fn sky_angle(&self, theta: f64) -> f64;      // theta >= theta_limb. Signed asymptotic
        // direction of the ray: pi at theta = pi, theta in flat space, < 0 once
        // the ray has crossed the axis behind the star (secondary images)
    fn swept_angle(&self, theta: f64) -> f64;    // theta <= theta_limb: psi_cam, from
        // the sub-camera point to the surface point hit
}
```
The renderer calls `lens` once per frame and `sky_angle` a few thousand times.
Magnification comes from the derivative of the renderer's own interpolant.

### `surf` / `atm`: `trait SurfaceRadiance`

```rust
pub trait SurfaceRadiance: Sync {
    fn source(&self) -> Provenance;
    /// n_hat, k_hat in star axes, mu = n.k in [0, 1]; Stokes on the basis
    /// s = n x k/|n x k| (Q > 0: E along s), p = s x k, as in ns-surf.
    fn radiance(&self, n_hat: [f64;3], k_hat: [f64;3], phi_rot: f64, nu: &[f64], out: &mut [[f64;4]]);
    /// Optional: an axisymmetric temperature map with a cusp at its equator.
    fn heat(&self, phi_rot: f64) -> Option<HeatMap<'_>> { None }
}
pub struct HeatMap<'a> { pub axis: [f64;3], pub t: Box<dyn Fn(f64) -> f64 + Sync + 'a> } // T(n.axis)
```
It is evaluated on a polar grid over the visible surface (a few thousand
points per frame), never per pixel, so it may cost tens of microseconds.
It must be smooth in (mu, position) on the grid scale. Temperature maps are
not (a dipole's heat conduction leaves a cold line at the magnetic equator):
return them from `heat`. The grid then holds `I/B_nu(T)` and the renderer
evaluates `B_nu(T)` for every pixel, averaged over the pixel.

### `sky`: `PointCatalogue` + `DiffuseSky`

```rust
/// Spectra on a common ln(nu) grid, rest frame of the star.
SpectralLibrary::new(nu_lo, nu_hi, n_nu, spectra: Vec<f32>, interp)     // never negative
SpectralLibrary::signed(..)                                            // basis functions
pub enum Interp { Linear, Cubic }   // Linear is carried exactly at every Doppler shift
PointCatalogue::build(dirs: &[[f64;3]], amplitude: &[f32], spectrum: &[u16], lib, source)
//  F_nu of source i at infinity [erg/s/cm^2/Hz] = amplitude[i] * lib[spectrum[i]](nu)
//  Stars are sorted in space, spectra by popularity.
pub trait DiffuseSky: Sync {              // component maps times component spectra
    fn source(&self) -> Provenance;
    fn components(&self) -> &SpectralLibrary;          // I_nu per unit weight
    /// Direction at infinity (ICRS) and the angle the ray stands for, rad.
    fn weights(&self, dir: [f64;3], width_rad: f64, out: &mut [f32]);
}
```
The grid must cover [nu_min/D_max, nu_max/D_min]; outside it the renderer raises.
Sums of diffuse components may dip below zero by 1e-2 of their terms (counted in
the report, set to zero); more raises.

### `phot` / `ns-display`: the consumer

`render_frame` gives a `Frame` (below); `SpectralFrame::from_interleaved` takes
its `i` as it is. For video, `render_tiles` streams finished tiles. Up to 4
bands run a path of their own, which costs about two thirds of 8 bands: give the
renderer the four nodes of `ns_display::Projector`.
**Point sources are already in the frame, through the core PSF. Do not add them
again with `deposit_point`.**

## The frame

```rust
pub fn render_frame(scene: &Scene, cam: &Camera, tau_s: f64, nu: &[f64]) -> Frame;

pub struct Frame {
    pub width: usize, pub height: usize, pub nu: Vec<f64>,
    pub i: Vec<f32>,        // [(y*width + x)*nb + b], row 0 at the top
    pub quv: Option<Patch>, // Q,U,V in the star's bounding box; exactly 0 elsewhere
    pub report: FrameReport,
}
```

- **Pixel value** = mean of `I_nu` over the pixel's solid angle, after
  convolution with the core PSF. Sum of `I_nu * Omega_pix` is flux.
- **Omega_pix**: `cos^3(theta)/f^2` pinhole, `sin(theta)/(theta f^2)` equidistant
  (`f` in pixels). Use `Camera::omega_pix`.
- **Core PSF**: the cubic B-spline on the pixel grid (4 x 4 pixels, variance
  1/3 px^2 per axis): unit sum, exact centroid, never negative. It is a band
  limit, not the optics: diffraction and glare belong to `ns-display`.
- **Q reference**: image up projected perpendicular to the pixel's line of
  sight; the angle grows counter-clockwise as seen on screen.
- **V > 0**: the electric vector turns counter-clockwise as the viewer sees it
  (IAU, `pipeline.stokes-iau`). `ns-surf`'s V has the opposite sign; the
  renderer turns it. Frames made before 2026-12-29 07:00 carry the old sign.
- **Diffuse light loses structure**: rms error 9.5 % of the rms signal on
  `shots/video.toml` (cube map 5.3 %, 8 px blocks 6.8 %), sum right to 1.2e-3.
- Stokes Q, U, V of all sky light are zero by assumption, and the manifest says so.

## Time

`Clock` maps proper time to video time, `tau = tau_0 sinh(k s)`, exactly
invertible, with `FrameTime { index, video_s, tau_s, t_s, r_cm, speed_beta, slow_motion }`
per frame, where `slow_motion = d(video)/d(tau)`.

## Files

`fits::write(path, &frame, manifest)` and `fits::read(path)` round-trip a `Frame` bit by bit: primary HDU
`I_NU` (f32, axes x, y, band, BUNIT in the header), `STOKES_QUV` for the
star's box, `NU` (f64) and `MANIFEST` (JSON).

## How it works

| part | scheme | error, measured |
|---|---|---|
| point sources | every star transformed; chunks of 64 share a quintic for the lens map; stars near the lens axis one by one | flux < 2e-7 of a frame's total, summed differences to an f64 star-by-star reference 3e-5 |
| crowds of images below 0.05 px | a chunk's summed spectrum at its flux centroid | flux 4e-8 |
| star, limb radius < 20 px (64 px with a heat map) | quadrature nodes through the PSF | flux 7e-8 |
| star, larger | polar grid (t, azimuth), mu = ((1 - t^2)/(1 + t^2))^2, cubic; limb in closed form | flux 4e-7, pixels 1.6e-5 of the peak |
| star with a heat map | the same for the emissivity, temperature per pixel | flux 4e-7 on both sides of the switch for black bodies, 5.2e-6 for condensed iron above it (open, bar 1e-6), pixels 2e-6 of the peak |
| condensed iron, grid [65,128] / [129,256] | emissivity changes fast at the magnetic equator | pixels there 2e-3 / 3e-4 of the peak (free ions), 6e-3 / 2e-3 (fixed ions) |
| diffuse light | exact rays on 8 px blocks, bilinear | invariance of I/nu^3 to 1e-6 |

The grid is `disc_grid = [n_t, n_azimuth]` in the shot file: [33, 64] by default,
[65, 128] for the video, [513, 1024] for an iron hero that must beat 256 samples
per pixel everywhere.

Every sum runs in a fixed order: frames are bit-identical for any number of threads.

`flyby` (the binary) reads a shot, plugs in `ns-gr`, `ns-sky` and a surface, and
writes frames with manifests: `flyby` without arguments prints its commands.

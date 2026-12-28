# ns-render API (v0, 2026-12-28)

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
}
```
It is evaluated on a polar grid over the visible surface (a few thousand
points per frame), never per pixel, so it may cost tens of microseconds.
It must be smooth in (mu, position) on the grid scale; the renderer measures
the interpolation residual and writes it in the manifest.

### `sky`: `PointCatalogue` + `DiffuseSky`

```rust
/// Spectra on a common ln(nu) grid, F_nu/F_nu(ref) or absolute, in the star's rest frame.
pub struct SpectralLibrary { pub ln_nu0: f64, pub dln_nu: f64, pub n_nu: usize, pub spectra: Vec<f32> }
PointCatalogue::build(dirs: &[[f64;3]], amplitude: &[f32], spectrum: &[u16], lib: SpectralLibrary, source: Provenance)
//  F_nu of source i at infinity [erg/s/cm^2/Hz] = amplitude[i] * lib[spectrum[i]](nu)
pub trait DiffuseSky: Sync {              // component maps times component spectra
    fn source(&self) -> Provenance;
    fn components(&self) -> &SpectralLibrary;          // I_nu per unit weight
    fn weights(&self, dir: [f64;3], out: &mut [f32]);  // direction at infinity, ICRS
}
```
The grid must cover [nu_min/D_max, nu_max/D_min]; outside it the renderer raises.

### `phot` / `ns-display`: the consumer

`render_frame` gives a `Frame` (below). `Frame::plane(p)` fills one
`SpectralFrame` plane. For video, `render_tiles` streams finished tiles so that
the consumer can integrate to XYZ without a full spectral frame in memory.

## The frame

```rust
pub struct Shot { /* serde: every parameter of a render, TOML or JSON */ }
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
- **Core PSF**: unit-sum pixel-integrated Gaussian, `sigma` in pixels, a stated
  camera parameter (default 0.5). It is a band limit, not the optics:
  diffraction and glare belong to `ns-display`.
- **Q reference**: image up projected perpendicular to the pixel's line of
  sight; the angle grows counter-clockwise as seen on screen.
- Stokes Q, U, V of all sky light are zero by assumption, and the manifest says so.

## Time

`Clock` maps proper time to video time, `tau = tau_0 sinh(k s)`, exactly
invertible, with `FrameTime { index, video_s, tau_s, t_s, r_cm, speed_beta, slow_motion }`
per frame, where `slow_motion = d(video)/d(tau)`.

## Files

`.fits` through our writer: primary HDU = I_nu cube (f32, BUNIT in the
header), extensions for the Stokes patch, the nu grid and the JSON manifest.

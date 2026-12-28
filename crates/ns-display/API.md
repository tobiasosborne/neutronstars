# ns-display: API

The instrument between spectral radiance and a screen.
Status words: **frozen** = code against it; **draft** = names may still move.

## What the renderer hands over (frozen)

A `SpectralFrame`: `P` planes of specific intensity, one per spectral node.

```rust
let proj = ns_display::Projector::standard(&refs_dir)?;
let nu: &[f64] = proj.nodes_hz();              // P frequencies, camera frame, Hz
let mut f = SpectralFrame::new(width, height, nu)?;
f.plane_mut(p)[y * width + x] = i_nu as f32;   // erg s^-1 cm^-2 Hz^-1 sr^-1
```

- Row 0 is the top row, `x` runs right. Values are pixel **means** of `I_nu` as
  received in the camera tetrad: Doppler, redshift and lensing are applied.
- No RGB, no exposure, no PSF, no clamping on your side.
- A spectrum is sampled at the nodes and nowhere else. `P` is small because the
  colour-matching integral over smooth spectra needs few nodes; the bound for
  Planckian mixtures is `proj.certified_error()`.
- **Point sources** (stars, or the neutron star far away): do not draw a PSF.
  `f.deposit_point(x, y, &f_nu_nodes, omega_px_sr)` with `x, y` in fractional pixel
  coordinates (pixel centres at integers + 0.5) and the source flux density
  `F_nu` [erg s^-1 cm^-2 Hz^-1]. It adds `F_nu / omega_px` split over the
  neighbouring pixels. The glare stage then gives every source the same PSF.
- **Stokes**: optional `StokesFrame { q, u, v }`, with the same planes, units and
  sign convention as `truth/NOTATION_DECISIONS.md`. The reference direction for Q > 0 is
  the frame's **+y (up)** axis and the angle grows counter-clockwise as seen on screen.

## The chain (frozen order, draft names)

```rust
let cam   = Camera { aperture_cm, focal_cm, exposure_s, pixel_cm, ..};
let glare = Glare::build(&cam, &proj, width, height)?;  // once per camera
let xyz: XyzFrame = glare.apply(&frame)?;   // absolute CIE XYZ, Y in cd m^-2
write_exr(path, &xyz, Some(&frame), &meta)?;            // scene-referred, linear
let expo  = ExposurePolicy::..;             // one scalar per frame, logged
let sdr   = DisplayTransform::srgb(expo);
let img   = sdr.encode(&xyz)?;              // u16 image + mask + sidecar
let back  = sdr.decode(&img)?;              // absolute XYZ again
let hdr   = DisplayTransform::hdr10(expo, peak_nits);
```

- `proj.xyz(&i_nu_nodes) -> [f64; 3]` for one spectrum without glare.
- `XyzFrame`: three `f32` planes. `Y` in cd m^-2; `X`, `Z` on the same scale.
- Colour is kept, not clipped: the tone curve acts on the largest channel and
  scales all three together, so chromaticity on screen equals chromaticity in
  the scene, for the infinite-temperature blue-white as well.
- `img.mask`: one byte per pixel; bit 0 clipped high, bit 1 clipped low, bit 2 gamut
  compressed, bit 3 overlay text. Nothing is clipped without its bit.

## Polarisation (draft)

`polar::encode(&xyz, &stokes) -> PolarPanels`: linear polarisation as hue (angle)
and saturation (degree) with a printed wheel, tick marks along the electric vector,
and `V/I` on a diverging scale. `polar::decode` reads Q/I, U/I, V/I back.

## Video (draft)

```rust
let mut v = VideoWriter::hdr10(path, w, h, fps, &mastering)?;  // or ::sdr
v.push(&img, &FrameInfo { tau_s, r_cm, beta, slowdown })?;     // draws the time remap
v.finish()?;
```

## Failure

NaN, infinite or negative intensity, a size mismatch and a node mismatch are errors
that name the pixel and the value.

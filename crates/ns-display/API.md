# ns-display: API

The instrument between spectral radiance and a screen. Status: **working**, all names below exist.

## In: spectral radiance

```rust
let proj = Projector::standard(&refs_dir)?;    // 435.3, 491.1, 551.0, 625.1 nm in the camera frame
let mut f = SpectralFrame::new(w, h, proj.nodes_hz())?;
f.plane_mut(p)[y * w + x] = i_nu as f32;       // erg s^-1 cm^-2 Hz^-1 sr^-1, pixel mean
let f = SpectralFrame::from_interleaved(w, h, proj.nodes_hz(), &frame.i)?;   // ns-render's layout
f.deposit_point(x, y, &f_nu_nodes, omega_px_sr)?;                            // flux density at a point
let nodes = proj.represent(|nu| spectrum(nu))?;                              // spectra with lines
```

- Row 0 is the top row. Pixel centres lie at integers + 1/2. No RGB, exposure or glare on your side.
- `P = 4`. Sums of blackbodies of 2000 K and hotter: XYZ right to `proj.certified_error()` = 9.2e-5.
- **Stars with lines, or cooler than 2000 K:** do not sample the spectrum at the nodes. `represent` returns
  node values with exactly the XYZ of the full spectrum. A deep line on a node costs 7 % otherwise.
- `StokesFrame { q, u, v }`: same planes. `Q > 0` is an electric vector along image up; the
  angle grows counter-clockwise on the screen.

From files: `fits::read_scene(path)?` reads a frame of `ns-render` into `Scene { frame, stokes, manifest }`,
and `FrameInfo::from_manifest(&manifest)?` its clock. Other wavelengths than the four above work through
`Projector::on_nodes`; `from_interleaved` and `read_scene` keep the renderer's bits.

## Camera and glare

```rust
let cam   = Camera::standard(w);               // f/2.8, 3.5 cm, 3.6 cm sensor, 1/50 s; all fields public
let glare = Glare::build(&cam, &proj, w, h)?;  // seconds; once per camera and frame size
let mut ws = glare.workspace();
glare.apply_into(&frame, &mut ws, &mut xyz)?;  // absolute CIE XYZ, Y in cd m^-2
let ideal = proj.image(&frame)?;               // no diffraction, no scattering; say so on the shot
let c = glare.certify();                       // about 10 s at 4k; c.total() bounds every pixel
```

- `XyzFrame` holds what the sensor saw as scene luminance. `cam.lux_seconds(y)` and
  `cam.electrons(y)` give exposure and signal.
- Light from outside the frame is not there. Render a margin if a bright star sits just outside.

## Exposure, screen, and the way back

```rust
let mut meter = Meter::default();
for x in frames { meter.add(x, &gamut::SRGB); }                    // the whole shot, not one frame
let e   = ExposurePolicy::metered(&meter, decades)?;               // or ::new(toe, peak) in cd m^-2
let sdr = DisplayTransform::srgb(e);
let hdr = DisplayTransform::hdr10(e, 1000.0)?;                     // meter with gamut::BT2020
let img = sdr.encode(&xyz)?;                                       // code, residual, shortening, mask
let xyz = sdr.decode(&img)?;                                       // 1e-6 where the mask is clean
write_png_with_sidecar(path, &img, &meta)?;  read_png_with_sidecar(path)?;
write_exr(path, &xyz, Some(&frame), Some(&stokes), &[("key", text)])?;
```

- One exposure per shot. The curve is linear below `toe` and logarithmic above it.
- `decades` is the look: 5 to 7 shows the star's halo falling off; 15 or more lifts everything and flattens it.
- Mask bits: 1 clipped high, 2 below `toe/4`, 4 brought into gamut (still invertible), 8 text or legend.
- `decode` returns the image on the sensor, glare included, not the scene in front of the lens. The scene is in the EXR.

## Polarisation

```rust
let s = StokesImage::luminous(&proj, &frame, &stokes)?;
let mut p = polar::linear_panel(&s, p_max, floor)?.into_image();   // hue 2 chi, saturation p/p_max
polar::linear_legend(&mut p, cx, cy, radius, scale, p_max);
let mut v = polar::circular_panel(&s, v_max, floor)?.into_image(); // red V > 0, blue V < 0
polar::ticks(&mut img, &s, cell, p_max, floor)?;                   // electric vectors on a picture
polar::linear_value(code, p_max);  polar::circular_value(code, v_max);
```

## Video

```rust
let mut level = LightLevel::default();
for (img, info) in shot { level.add(&info.drawn(img)?); }          // HDR10 metadata needs the whole shot first
let mut v = VideoWriter::hdr10(path, w, h, (30, 1), 16, 1000.0, level)?;   // or ::sdr(path, w, h, fps, crf)
v.push(&img, &FrameInfo { tau_s, r_cm, beta, slowdown })?;         // clock and time remapping on the frame
v.finish()?;                                                       // fails if a frame exceeded `level`
```

`slowdown` is `slow_motion` of `ns-render`: video time per proper time.

## Command

```sh
develop --refs refs --out DIR [--decades 6] [--exposure TOE,PEAK] [--ideal] [--fps 60] FRAME.fits...
```

Per frame: EXR, SDR and HDR10 PNG with sidecars, and the two polarisation panels when the file has Q, U, V. Several
frames also give `sdr.mp4` and `hdr10.mp4` with one exposure for the shot. The focal length follows `camera.f_px`
of the manifest. A 4k frame takes 60 MB of EXR and some 10 s, so a film of thousands of frames should
call the library from the renderer instead: `from_interleaved`, `apply_into`, `encode`, `push`.

## Failure

NaN, infinite or negative light, a size or node mismatch, a missing sidecar and false metadata are errors
that name the pixel and the value. `ffmpeg` with libx264, libx265 and zscale must be on the `PATH`.

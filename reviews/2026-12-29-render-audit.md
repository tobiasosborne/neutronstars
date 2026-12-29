# Audit of lane render: `ns-core`, `ns-render`, `flyby`

2026-12-29, branch `audit/render`, code at `4d5fc11`. The auditor wrote none of
the lane's code and changed none of it. Scripts are in
`reviews/2026-12-29-render-audit/`, probes and red tests in
`crates/flyby/tests/audit.rs`.

## Verdict

The radiometry, the kinematics and the transport of I, Q and U are right. I
derived them again in other formulations and they agree to rounding, or to the
errors the lane states. No finding moves a pixel of the hero's star by more
than 2e-4 of its peak.

What is wrong is around the numbers: the hero's sky is a test patch and the
manifest does not say so, the flux bar at the switch is missed by the star that
is actually rendered, one ignored test is red, the sign of V is undefined, and
seven deliberate faults pass the whole test suite.

## Findings, most severe first

Every command runs from the repository root. `AUDIT` stands for
`cargo test --release -p flyby --test audit -- --ignored --nocapture`.

### 1. The hero and the video show a test patch of sky; the manifest says `mocks: []`

- Where: `shots/hero.toml:45`, `shots/video.toml:46` (catalogue `dev`),
  `crates/flyby/src/sky.rs:40` (label), `crates/flyby/src/session.rs:154-155`
  (`mocks`, `assumptions`).
- `crates/ns-sky/API.md:31`: "the first 60 of 3386 Gaia files: a patch of sky
  for testing the diffuse path".
- Reproduce: `python3 -I reviews/2026-12-29-render-audit/skycov.py`, and
  `AUDIT red_manifest`.
- Expected: `mocks` or `assumptions` name the missing sky. Observed: neither
  does. 4.5 % of the sky holds 3,945,898 of the 4,058,714 stars. In `hero.fits`
  at band 5, 98.56 % of the pixels outside the star are exactly 0, and 7,697
  star images are drawn.
- The worklog's miss (3) says "Sky is `dev`" but not that `dev` is a patch.
  Somebody who has only the FITS file and its manifest will take the black
  background for a result.

### 2. Flux through the point/disc switch: 5.2e-6 for the video's star, claimed 3.9e-7, bar 1e-6

- Where: raster path of `crates/ns-render/src/disc.rs` (`limb_cell`, line 451,
  and the grid lookup). `star_flux`, `star_flux_image` and `disc_grid_residual`
  are filled in at `frame.rs:308-310` and compared nowhere.
- Reproduce: `python3 -I reviews/2026-12-29-render-audit/videoflux.py` reads the
  lane's own 360 manifests in `output/flyby_iron_dev/`; `AUDIT red_iron`
  renders the frames again.
- Observed: 32 of the 360 frames break the bar, all of them in raster mode. The
  worst is frame 1280 at 67.7 px, +5.2e-6. The cloud side of the switch is good
  to 7.5e-8, so the star's light steps by 4e-6 to 5e-6 there. With 768
  quadrature nodes in place of 192 the error at 64 px is still 4.4e-6: it is the
  image that is off, not the reference.
- The claim holds for what the lane tested. `mapped_star_flux_through_the_transition`
  (`crates/flyby/tests/surface.rs:212`) runs caps, slab and flux tube, all three
  as black bodies, and I get its 3.9e-7 too. It never tries iron. Worklog line
  52, "The 4e-6 flux error at the switch is gone", is not true for condensed
  iron on the video's grid [65, 128].
- The step is invisible to the eye. It is a missed bar that the program had in
  its own output.

### 3. An `#[ignore]`d test is red

- Where: `crates/flyby/tests/surface.rs:62`, reason given: "Slow".
- Reproduce: `cargo test --release -p flyby --test surface -- --ignored --nocapture thin_hydrogen`
  (166 s here).
- Expected: rms error of I below 1e-2, the test's own limit and worklog line 41.
  Observed: 2.9e-2 for I, 2.1e-2 over all four Stokes parameters, largest 0.28
  at mu = 1e-4. The assertion at line 116 fails.
- "60 pass, 2 ignored" is therefore 60 pass, 1 fails, 1 not run. No current
  output is affected: neither the shots nor the 36 members of
  `crates/ns-surf/data/ensemble.tsv` use `thin-hydrogen`. The shot format offers
  it, with no warning.

### 4. The sign of V is stated nowhere, and it is not the one the Q, U basis suggests

- Where: `crates/ns-render/src/disc.rs:238`, `crates/flyby/src/trace.rs:124`,
  `crates/flyby/src/session.rs:166` (the manifest's `stokes` line),
  `crates/ns-render/API.md:115-116`.
- `ns-surf` defines V = -2 Im C_sp in the pair (s, p), which is left-handed
  about the photon's direction. The frame's pair (up, left) is right-handed. The
  code reflects U for that change and passes V on. That keeps the physical sense
  of rotation, but the same definition evaluated in the frame's own basis gives
  -V.
- Reproduce: `AUDIT probe_disc > log`, then
  `python3 reviews/2026-12-29-render-audit/disc.py log > out` and
  `python3 reviews/2026-12-29-render-audit/discsum.py out`. The script boosts E
  and B of an explicit wave.
- Observed on 24 pixels of the iron star at two times: I, Q, U agree with the
  trace to 2.3e-15 of the pixel's I, V(trace)/V(script) = -1.0 on every pixel.
- In words: V > 0 in our files is an electric vector that turns clockwise as
  the viewer sees it. The IAU convention has the opposite sign, while our Q and
  U do turn the IAU way. `ns-display` already paints "red V > 0, blue V < 0".
- The lane's oracle makes the same choice, so no test can notice. V is up to
  1.3 % of I on the sampled pixels. A sentence in the manifest and the API
  settles it.

### 5. Blind spots: seven faults that no test catches

22 faults, built into a copy of the workspace
(`reviews/2026-12-29-render-audit/mutate.py`, `mutants.sh`). Thirteen
are caught. One (a wider Doppler range) changes no result. Eight pass every
test: seven change the picture, one silences a diagnostic.

| fault | caught by |
|---|---|
| point source without lapse^-3, in the f64 path or in the SIMD path | `radiometry`, 3 tests each |
| g^3 to g^2; sign of V; sign of U; lapse at the surface left out | `oracle`, 4 tests each |
| diffuse light without the lapse | `radiometry` |
| diffuse nodes shifted by 8 px | `radiometry` |
| pinhole solid angle cos^3 to cos^2 | `geometry`, `radiometry` |
| quadrature weight D_b^2 to D_b | `radiometry` |
| handedness of the position angle | `session` |
| frequency ratio in the heat map left out | `heat`, `hero` |
| emission cosine floored at 0.02 in the table | `surface` |
| **light delay with the wrong sign** (`session.rs`, `pose`) | nothing |
| **star spins backwards** (same place) | nothing |
| **diffuse light at the limb weighted by the hidden share instead of the open one** (`frame.rs`) | nothing |
| **no diffuse light in the limb pixels** (`frame.rs`) | nothing |
| **diffuse light always read from the finest cube map** (`frame.rs`) | nothing |
| **every catalogue star twice as bright** (`flyby/src/sky.rs:46`) | nothing |
| **diffuse light dropped on loading** (`flyby/src/sky.rs:60`) | nothing |
| `disc_grid_residual` always 0 (`disc.rs:393`) | nothing |

The causes: `flyby`'s tests compare the renderer with a trace that uses the same
`pose`, `radiometry` skips the limb, and no test calls `sky::load`. In the slow
file `surface` I ran only the tests that reach the faulty code; none of its
tests has a sky.

Delay, spin and catalogue flux are right today: I checked them in another way
(see "Physics derived again"). The limb is finding 8. Nothing guards any of it
tomorrow.

### 6. Speed at 4k: CPU time reproduced, "117-161 ms" is a quotient and not a measurement

- Where: `worklog/2026-12-28-render.md:9`.
- Reproduce: `flyby bench shots/video.toml --threads 1 --repeat 2 --hash 1 --mock-stars 30000000 --jobs 1`.
- Observed, frames 0/900/1620/1800, one thread, load 31: CPU 1.08, 1.34, 1.69,
  1.72 s (claimed 1.40 to 1.93 s on 12 threads); wall 2.23, 2.51, 2.37, 2.08 s.
- The 12-thread figure divides CPU time by 12. The machine is an i7-1365U with
  10 cores and 12 hardware threads of two kinds. Frame 1800 takes 3.0e9 cycles
  of a fast core, so 117 to 161 ms needs 19 to 26e9 cycles per second from the
  whole chip, sustained. Nobody has shown that. The only 12-thread wall times on
  record are the lane's 842 to 1100 ms. The lane says "never measured on a quiet
  machine"; any summary that quotes the 117 ms should say so too.

### 7. Diffuse light loses structure: 9.5 % rms, not stated

- Where: `crates/flyby/src/sky.rs:57` (cube of 1024 texels per face),
  `crates/ns-render/src/frame.rs:41` (`BLOCK` = 8 px), error table at
  `crates/ns-render/API.md:141`.
- Reproduce: `AUDIT probe_diffuse_map`.
- Observed at 4k, 60 degrees, 21,717 lit pixels against `ns-sky` on each pixel's
  exact ray: rms error over rms signal 0.095, of which the cube map 0.053 and
  the 8 px blocks 0.068. Median error of a pixel 11 %. The summed light is right
  to 1.2e-3.
- The map has cells of 0.057 degrees (level 10, 3.3 px). A cube texel is 0.112
  degrees across at a face centre and a block 0.138, so both are coarser than
  the data. The only error the API gives for diffuse light is "invariance of
  I/nu^3 to 1e-6". Resolution may well be worth trading for speed, but then the
  table should say so.

### 8. At the limb the sky is cut by the pixel and the star by the core PSF

- Where: `crates/ns-render/src/frame.rs:763-790`. `radiometry.rs:135` skips
  "the star and its limb pixels".
- Reproduce: `AUDIT red_star`. A black star with T_star lapse(R) = T_sky is in
  equilibrium with an isotropic sky and must be invisible.
- Observed: on the disc 2.1e-6, off it 7.2e-5, within 4 px of the limb 1.8e-1.
  The summed light of the limb is right to 3.9e-6.
- No consequence for the hero, whose star outshines the diffuse sky by many
  orders. It also means the manifest's `units` line, "after the core PSF", is
  not true of diffuse light.

### 9. The manifest's list of assumptions is incomplete

Missing from `ASSUMPTIONS` in `crates/flyby/src/session.rs`, beside findings 1,
4 and 8:

- Frames are instantaneous. At periastron the line of sight turns by 21.6 px of
  sky between two video frames, and nothing is blurred.
- Emission cosines below 1e-9, or below 0.004 for solved hydrogen layers, take
  the value at that cosine (`crates/flyby/src/surface.rs:21,25,268`).
- The radial velocity of RX J1856.5-3754 is taken as 0. Only the catalogue's
  `meta.txt` says so.
- Mass and radius come from a published atmosphere fit (finding 12).

### 10. "Shares no table" is not true of the trace

- Where: `crates/flyby/src/trace.rs:3-5`.
- The trace takes the emissivity of a magnetised star from the renderer's own
  table (`Magnetised::radiance`) and diffuse light from the renderer's cube map
  (`s.weights`). It also shares `View`, `Camera::ray` and `pose`. The "exact ray
  chain" is a check of the interpolation over the disc and not of those parts.
  The hero test against 256 samples per pixel rests on the same trace.
- For the hero this does no harm. `AUDIT probe_emissivity` compares the table
  with `ns-surf` on 400 hero pixels: rms 1.0e-5 of the peak, largest 2.0e-4.
- "Every number" is generous as well. A trace leaves out the point stars, the
  surface temperature and field, the light delay and the polarisation angle.

### 11. Rule 5: four weak guards

- `crates/ns-render/src/spectra.rs:185,200` and `lens.rs:163,215` guard their
  ranges with `debug_assert!`, while tests and renders run in release. Out of
  range they clamp to a neighbouring row or extrapolate. I found no input that
  gets there.
- `crates/flyby/src/main.rs:132-135`: `--step 0`, `--overlap 0` and
  `--png-every 0` silently become 1.
- `crates/flyby/src/session.rs:33,77`: without a sky the direction of the Sun
  comes from a constant copied out of `meta.txt`, and the manifest does not say
  so.
- `crates/flyby/src/sky.rs:36`: a catalogue without a name gets an empty one.

### 12. Rules 3 and 7

- The transport of the polarisation plane from the surface to the camera
  (`disc.rs:218-238`, `trace.rs:108-125`) cites no entry, and `truth/` has none.
  The argument in the comment is sound and I confirmed it numerically, but rule
  3 asks for a source.
- The surface's list of ids leaves out the entry for the flux-tube temperature
  map that the hero uses.
- Mass and radius of the hero rest on `obs.rxj1856-ho2007-rinf` and
  `-redshift`, which are stubs: a published fit used as input. The shot file
  says so, the manifest's assumptions do not.

## Claims checked

| claim | lane | mine |
|---|---|---|
| tests | 60 pass, 2 ignored | 60 pass; of the 2 ignored 1 fails, 1 not run |
| flux at the switch, three black-body heat maps | 3.9e-7 | 3.9e-7 (caps), 4.6e-8 (slab), 2.6e-7 (tube) |
| flux at the switch, video's iron star | not given | **5.2e-6** |
| frame against the ray chain, I Q U V over peak | 3e-5 | 1.6e-5 periastron, 1.5e-5 inertial, 1.2e-5 outbound, 1.7e-5 at 1.96 r_g (patterned mock, 12 px or more inside the limb) |
| the same, hero's iron star at 1080p, 24 pixel centres | not given | 1.2e-4 (Q, at the magnetic equator, where the API warns of 3e-4) |
| 4k hero better than 256 samples per pixel | every Stokes parameter | yes in all regions; least in V inside the iron star, 5.7e-7 against 8.0e-7 |
| same bits on 1, 2, 5, 12 threads | yes | yes, 1,843,200 values |
| hero renders again bit for bit | yes | yes, sha256 34e71208...bffa9a from `flyby verify`, at a later commit |
| FITS round trip | exact | 0 differing bits in 480,000 values |
| inverse of the time map | 7e-15 s | 7.1e-15 s |
| cold line along pixel rows | 3e-4 | 3.0e-4 |
| 4k frame, 30 M mock stars, CPU | 1.40 to 1.93 s | 1.08 to 1.72 s on one thread |
| 4k frame, 12 free threads | 117 to 161 ms | not measurable here (finding 6) |
| 4k hero | 5.1 s on 2 threads | 7.0 s of CPU on 1 thread, consistent |
| every step of a trace has a truth id | yes | yes, 19 steps on the star, 14 on the sky; but see finding 10 |

## Physics derived again

No lane code is involved, except to produce the numbers under test.

| what | how | agreement |
|---|---|---|
| (a) flux of an unresolved star, F = D/lapse (dA_inf/dA_cam) F_inf(nu lapse/D) | area of a bundle followed from the star to the camera, mpmath quadrature of the sweep; 64 images, both projections, D 0.86 to 1.22, magnification 2e-4 to 1.22 (`points.py`) | flux 6.4e-7, place 5.6e-4 px |
| (b) solid angle of a pixel | spherical quadrilaterals (`omega.py`) | 2.3e-8 |
| (b) energy through the PSF | sum over 9 x 9 pixels in (a) | contained in 6.4e-7 |
| (c) surface point, photon direction, g, rotation phase | 36 pixels at tau = 0, +5e-4, -4e-4 s (`disc.py`) | 5.1e-15, 1.0e-15, 2.9e-16, 1.1e-15 |
| (c) I, Q, U at the camera | E and B of a wave, boosted explicitly | 2.3e-15 |
| (c) V | the same | same size, opposite sign (finding 4) |
| (d) r_g, E, L, lapse, speed, gamma, b_max, 1+z, f_px, tau_end, tau_0, k, slow motion | four-velocity norm and quadrature in r = r_p + s^2, against `hero.json` (`kin.py`) | 4e-16 relative or better |
| whole chain | invisible star in equilibrium with the sky (finding 8) | 2.1e-6 on the disc |
| absolute flux of the catalogue in the renderer | the Sun against a 5772 K black body at 123 pc (`probe_sun`) | ratio 0.997, 1.016, 1.063 at 750, 652, 545 nm; the Sun is not a black body, so a few percent is all this can show |

## Rule 5 survey

Every `clamp`, `max(0.`, `min(1.`, `unwrap_or` in the three crates was read.

- Rounding guards, legitimate: arguments of `sqrt`, `acos` and `asin` in
  `limb.rs`, `disc.rs`, `stars.rs`, `frame.rs`, `gr.rs`, `trace.rs`.
- Index clamps behind an assertion in release, legitimate:
  `SpectralLibrary::stencil`, the shifted frequency range in `ShiftTable::new`.
- Culling, legitimate: quadrature points behind the camera go to (-1e6, -1e6).
- Choices that change a value: negative sums of diffuse light are set to 0 but
  counted, and raise beyond 1e-2; the two emission-cosine floors (finding 9);
  the preview's clipping, which is reported for highlights but not for colours
  outside sRGB. The FITS file is not touched by the preview.
- NaN and negative intensities of the surface raise in `disc.rs` and again per
  tile.
- Weak: finding 11.

## Rules 3 and 7, sample

`truth/check.py`: 551 entries, 0 errors, 0 warnings. All 58 ids in the hero's
manifest and all 97 cited in the three crates exist (`gr.emission-angle-*` in a
comment is a wildcard). None of the 97 has provenance `fit` or `table`. Four are
still `proposed`: `pipeline.time-remapping`,
`rt.cond-damping-rates-golden-rule`, `rt.cond-isothermal-layer`,
`rt.cond-surface-density-ion-sphere`.

The code computes what the entry says for these 18, by the numbers above:
`gr.frequency-ratio-general`, `gr.doppler-factor-sr`, `gr.camera-aberration`,
`gr.intensity-g-cubed`, `gr.observer-sky-angle`, `gr.impact-parameter-max`,
`gr.emission-angle-impact-parameter`, `gr.bending-integral-finite-radius`,
`gr.timelike-radial-equation-schwarzschild`,
`gr.timelike-proper-time-quadrature`, `gr.timelike-dt-dtau-schwarzschild`,
`gr.timelike-constants-schwarzschild`, `gr.timelike-speed-at-infinity`,
`gr.timelike-angular-momentum-from-periastron`, `gr.schwarzschild-radius`,
`gr.camera-projection-convention`, `pipeline.time-remapping`,
`rt.planck-function-bnu`.

## Not checked, and why

- Speed on a quiet 12-thread machine: the load was 31 to 54 all night and I was
  held to 3 threads.
- `emissivity_table_matches_ns_surf_hydrogen_layers`: needs `FLYBY_LAYERS`, a
  directory of solved layers. I found none on this disk.
- The physics inside `ns-surf`, `ns-sky`, `ns-gr` (other lanes). My geodesics
  are independent of `ns-gr`, the emitted Stokes parameters are not independent
  of `ns-surf`.
- The lane's mutation run (60 of 67 caught): not repeated, I used my own faults.
- Stars drawn close to the limb and the third image below 1.75 r_g: only the
  refusal was seen to work.
- Video frames between the every-tenth ones, and the 24 posterior stills.

# PRD — Neutron Star Flyby

**Status:** draft v0.1, 2026-10-23. Owner: Tobias Osborne.

## Goal

A video and stills of a free-fall flyby of a real neutron star, RX J1856.5-3754,
against the real galactic sky, that are indistinguishable from what a camera on
that trajectory would record, to the limit of current knowledge. Every pixel is
radiance computed from exact general relativity, measured sky data, and
validated surface physics. Where knowledge runs out, the uncertainty is shown,
not hidden.

## The shot

- **Camera:** on a hyperbolic timelike geodesic of the Schwarzschild spacetime of
  RX J1856. Periastron distance is a parameter, default about 100 km. The camera
  starts and ends far enough out that the star is an unresolved point.
- **Frame:** the camera's local tetrad. Aberration, Doppler, and gravitational
  shifts of the star and the sky follow from that one transformation.
- **Pointing:** parameter, either tracking the star or fixed inertial.
- **Time:** rendered in camera proper time. The close passage lasts milliseconds,
  so a documented time remapping is applied for display and stated on screen.
- **Primary output:** HDR spectral radiance per pixel in absolute units, with
  Stokes parameters. Display images and video are derived with a stated camera,
  exposure, glare, and tone model. Realism lives in the radiance, not the LUT.

## Scope

**In:** exact Schwarzschild geodesics from a finite-radius moving camera;
surface emission as spectral, angular, and polarised radiance from (a)
blackbody, (b) hydrogen atmosphere, (c) thin hydrogen layer over a condensed
surface; surface temperature and field maps constrained by the observed pulse
profile; scale-adaptive star rendering (point with PSF to resolved disc);
background sky from Gaia DR3 re-projected to the star's location plus a
starless diffuse Milky Way; explicit exposure and veiling-glare model.

**Out (for now):** planets, accretion, magnetospheric emission, Kerr or oblate
geometry (the star spins once per 7 s), interstellar extinction at the camera,
anything decorative that is not in the data.

## Requirements

| # | Requirement | Acceptance |
|---|-------------|------------|
| R1 | Exact null geodesics and tetrads | Flat-space limit exact; deflection and visible fraction match Pechenick+1983 and Beloborodov 2002 to stated tolerance |
| R2 | Relativistic camera | Aberration and Doppler reduce to special relativity far from the star; invariance of I_ν/ν³ verified numerically |
| R3 | Real sky | Re-projected Gaia positions and colours match the catalogue within stated tolerance; diffuse map provenance recorded |
| R4 | Star radiance, three surface models | Each model passes an analytic limit and a published-figure comparison; models are interchangeable behind one interface |
| R5 | Earth-distance photometry | A render from 123 pc reproduces the HST optical/UV magnitudes of RX J1856 within published errors, for at least one surface model |
| R6 | HDR output and display model | Absolute units round-trip; exposure, glare, and tone transforms documented and reversible |
| R7 | Provenance | Every equation and constant carries a byte-identical quote from `refs/` |
| R8 | Deliverables | One 4k still at periastron, one video of at least 60 s, and the HDR radiance behind both |

## Success criteria

The Earth-distance render passes R5. A reviewer with the refs can trace every
number in the periastron frame to a source. The periastron still shows the
lensed star ring, limb darkening, and the pole-to-equator gradient with no
element that is not in the data. The surface-state uncertainty is presented
as an ensemble of labelled renders, not a single picture.

## Milestones

1. Spacetime, camera, blackbody disc, real sky. First honest image.
2. Earth-distance photometry harness. Blackbody will fail R5; that failure
   defines the surface-model work.
3. Surface models: audit and salvage the v1 atmosphere solver; add the
   condensed-surface model; pass R5 with at least one model.
4. Flyby video with time remapping, exposure policy, and glare.
5. Uncertainty ensemble and release.

## Open decisions

- Language. Recommendation: Julia, to salvage the v1 microphysics after audit.
- Periastron distance and pointing rule for the hero render.
- Which starless diffuse sky map to use, and its licence.

## Risks

Condensed-surface emissivity needs sources not yet in `refs/` (van Adelsberg
2005, Potekhin 2012, Ho 2007). The 15-decade dynamic range makes the display
model a scientific choice. Gaia re-projection and spectral colours are a data
engineering task that must not swallow the physics time.

---

# Clean-sheet build contract (2026-12-28)

Everything above stays byte-for-byte, because `truth/` entries anchor to it.
Where this section disagrees with the text above, this section wins.

## Decisions (these close "Open decisions")

- **Language: Rust.** One workspace, `crates/*`, edition 2024. Python is for
  tools, data fetching and independent high-precision oracles (mpmath) only.
- **Nothing is salvaged from `archive/v1`.** Milestone 3 becomes: write the
  surface physics from first principles. v1 is reading material.
- **Numerical kernels are ours.** Special functions, quadrature, ODE and root
  solvers, interpolation, linear algebra and transforms on the physics path
  are written here and tested against an independent oracle. Third-party
  crates are allowed for threads (rayon), CLI and config parsing, file
  containers and encoders (PNG, EXR, FITS, video through ffmpeg), and in
  tests and benches (proptest, criterion).
- **Camera projection:** pinhole and equidistant are both implemented. Each
  render states which it used.
- **Diffuse sky:** our own route from Gaia DR3 (the integrated light of every
  source not drawn as a point). Mellinger is not used.
- **Review this session:** Claude agents only. No Codex, no Gemini, no Fable
  subagents. New `truth/` entries are `proposed` with byte-identical anchors.
  Blessing waits for a later cross-model round.

## Conventions every crate obeys

- Units: CGS-Gaussian, `f64`. At crate boundaries the spectral variable is
  frequency nu in Hz and specific intensity is I_nu in
  erg s^-1 cm^-2 Hz^-1 sr^-1. Lengths cm, angles rad, temperatures K, B in G.
- Radiation is carried as Stokes (I, Q, U, V), or as the two normal-mode
  intensities (X, O) where the physics is mode-diagonal. Signs, bases and
  symbols follow `truth/NOTATION_DECISIONS.md`, which is binding. A lane that
  needs a convention the dictionary lacks adds it there with its entry.
- Frames: Schwarzschild (t, r, theta, phi) centred on the star; sky
  directions in ICRS axes at the star's position; the camera tetrad of the
  `gr.*` and `camera.*` entries.
- Every physical equation or constant in code names its `truth/` entry id in a
  comment. The entry holds the byte-identical quote (rule 3).
- Every crate boundary asserts its domain and raises with the offending
  values (rule 5). Every verification prints expected value with source,
  computed value, error and tolerance (rule 6).

## Lanes

Each lane is one Opus lead on branch `lane/<name>` in its own worktree. It
owns its crates and its `truth/entries` files, and nobody else edits them.

| Lane | Crates | Owns | `truth/entries` | Pace floor |
|------|--------|------|-----------------|-----------|
| `gr` | `ns-gr` | Exact Schwarzschild optics, camera worldline and tetrad, lens map, point-source images | `gr*.toml`, `camera.toml` | 2.0 |
| `render` | `ns-core`, `ns-render`, bin `flyby` | Constants and units, frame assembly, camera path, performance, stills and video frames, ensemble | `const*.toml`, `pipeline.toml` | 2.0 |
| `phot` | `ns-phot`, `ns-display` | Passbands, synthetic photometry, extinction, the R5 harness, colour, exposure, glare, tone, HDR files, video encoding | `obs.toml`, `colour*.toml`, `display_psf.toml`, `radiance_display.toml` | 2.5 |
| `sky` | `ns-sky` | Gaia DR3 and Hipparcos fetch, 3-D re-projection to the star, source spectra, diffuse light | `sky*.toml` | 3.0 |
| `micro` | `ns-micro` | Matter and radiation in a strong field: Gaunt factors, hydrogen in a strong field, ionisation and EOS, opacities, dielectric tensor, normal modes, vacuum polarisation | `opacity.toml`, `eos.toml` | 3.5 |
| `atm` | `ns-atm` | Two-mode radiative transfer, radiative equilibrium, mode conversion, emergent-intensity grids | `rt.toml` | 3.5 |
| `surf` | `ns-surf` | Condensed-surface emission, thin-layer model, temperature and field maps, pulse profile, Earth-distance spectrum, parameter inference | `surface*.toml`, `condensed.toml` | 3.5 |

## Protocol

1. First action: `git switch -c lane/<name>`. Commit only green states. Never
   push. Never touch `master`, `cleansheet`, another lane's crates or
   `HANDOFF.md`.
2. Within your first half hour commit `crates/<crate>/API.md`: the calls you
   will offer, with units and frames. Consumers code against it and read it
   with `git show lane/<name>:crates/<crate>/API.md`. To use another lane's
   code, `git merge lane/<name>`.
3. Keep `worklog/2026-12-28-<name>.md`: a `## State` block on top (what is
   green, the headline numbers, the next step, how to resume) rewritten at
   every commit, and an append-only log below it. If you are stopped
   mid-flight, that file is how the next agent picks up.
4. Gate before every commit: `python3 -I truth/check.py --render` and
   `python3 -I truth/tools/red_tests.py` clean, and
   `cargo nextest run -p <crate>` green. Turn `truth/` nodes green by adding
   `impl` and `verified_by` to the entries you implement.
5. Large data goes to `/home/tobias/neutronstars/refs/data/big/` (shared by
   all worktrees, not in git) through a committed fetch script, with a
   sha256 line in `refs/CHECKSUMS`. Final renders go to
   `/home/tobias/neutronstars/output/`.

## Pace (the owner's hard rule: never over pace)

`python3 -I tools/pace.py gate --floor <your floor>` prints GO or HOLD from
the live Claude weekly quota. Run it before you spawn any worker, before any
step you expect to be expensive, and at least every 20 minutes of work.
On HOLD: finish the step in hand, commit, then wait. Run the gate with
`--max-wait 3300` as a background command, keep the thread waiting on it, and
end your turn. If you cannot wait in the background, run it in the foreground
with a 600000 ms timeout and `--max-wait 540`, and repeat. A gate error is a
HOLD. Workers are Opus 5.6, Sonnet 5.6 or Haiku 5.5 through the Agent tool, at
most two at a time per lane, and they never spawn workers of their own.

## Honesty

Ambition is unlimited and a miss is fine. Report it with numbers. A number
that was not computed, a test that was weakened, an input special-cased to
pass, or a check reported but not run is the only failure that counts.

## Machine

One CPU-only box, 12 cores and 30 GB, shared by all seven lanes. Keep cargo
at `-j 4`, run mutation testing under `nice`, and never assume an idle
machine. Report performance as single-thread time per item plus measured
thread scaling, with the load average at the time. Python environments are
per worktree (`uv venv .venv`). Rust 1.99, cargo-nextest and cargo-mutants are
installed; cargo-fuzz is not, so use proptest or install what you need.

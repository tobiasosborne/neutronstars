# 2026-12-29, audit of lane render

- Branch `audit/render` from `4d5fc11`. No code of the lane changed. Findings: `reviews/2026-12-29-render-audit.md`.
- Added `crates/flyby/tests/audit.rs`: three red tests (`red_*`, ignored with the finding as the reason, so that the suite stays green) and six probes. Scripts for the independent derivations in `reviews/2026-12-29-render-audit/`.
- Suite: 60 pass. Of the two ignored tests, thin hydrogen fails its own limit (2.9e-2 against 1e-2); the hydrogen layers need data that is not on this disk.
- Independent derivations agree: point-source flux 6.4e-7, pixel solid angle 2.3e-8, I Q U 2.3e-15, kinematics 4e-16. V comes out with the opposite sign in the frame's basis, and no file states its convention.
- 22 faults of my own in a copy of the workspace: 13 caught, 1 without effect, 8 missed.
- Not done: timing on a quiet machine, `FLYBY_LAYERS` test.

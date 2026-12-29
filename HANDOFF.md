# HANDOFF — 2026-12-29 (clean-sheet blitz stopped and landed)

## State

The owner called time at 07:10 CET. All seven lanes are stopped, merged and
pushed; nothing is running. The parts exist. The film and the final hero do not.

- `master` = `cleansheet`: ten crates, 54 049 lines of Rust. Contract and
  conventions: `PRD.md`, last section. Interfaces: `crates/<crate>/API.md`.
- Per-lane truth is the `## State` block on top of
  `worklog/2026-12-28-<lane>.md`: numbers, misses, resume commands, doubts.
- Gates on the merged tree: truth 553 entries, 0 errors; red tests all caught;
  pace tests 10 of 10; `cargo nextest run --workspace --cargo-profile release`
  494 passed, 0 failed, 16 ignored (2 known to fail: `render` findings 2, 3).
- One fix at the merge: `ns-surf/src/atmos.rs`, call of `ns-atm`'s `newton`.

## Lanes (`wip/<lane>` = pushed, not merged, not green)

- `gr`: green. Open: 4K frame time, mutation run (`MUTANTS.md`).
- `sky`: green; all of Gaia DR3 is in `catalogue/full` (161.5 M points). Open:
  `full-sun`, ensemble members, starlight check, false near parallaxes.
- `phot` (`ns-phot`, `ns-display`): green. Open: glare timing, mutants.
- `micro`: green for ionised matter. `Matter::Partial` absorption has three
  known defects: do not trust it. Fixes are on `wip/micro`, suite never run.
- `atm`: green. `wip/atm`: four rays at a time. The 2244-model grid is not built.
- `surf`: green; R5 verdict in its State. The layer table has no finished
  node and `Formal` needs a fix first. Hydrogen on a dipole star is untested.
- `render` (`ns-core`, `ns-render`, `flyby`): green, audited. Findings 2 (iron
  flux at the point/disc switch), 3 (thin hydrogen), 5 (six untested mutants)
  are open: `reviews/2026-12-29-render-audit.md`. `wip/render`: one probe.

## Warnings

- Every render in `output/` is stale: old sign of V, old limb error, and the
  `dev` sky (60 of 3386 Gaia files). The renderer has never loaded `full`.
- Only `render` was audited, and the audit found real defects. Expect the
  same in the other six. The 61 `proposed` truth entries are unreviewed.
- No speed bar was shown on a quiet machine: every timing is CPU time or
  wall time under load.
- Not in git: `refs/data/big/` (130 GB: raw Gaia, catalogues, X-ray data,
  per-lane artefacts) and `output/`. The worktrees hold nothing unsaved.
- Pace: `python3 -I tools/pace.py status`, never `quota` directly (its
  endpoint refuses polls closer than 5 minutes). 07:16 CET: 87.0 % used,
  headroom +7.2 points; reset 17:00 CET, then headroom restarts from zero.
- 12 cores, 30 GB: seven leads reached load 116 and filled swap. Give each
  lane 3 threads and `nice`, cap memory, never kill processes by name.

## Next steps

1. Run the suites on `wip/micro`, `wip/atm`, `wip/render`; merge when green.
2. Audit `gr`, `sky`, `phot`, `micro`, `atm`, `surf` with independent agents.
3. `render`: findings 2, 3, 5; load `full`; render everything again.
4. Physics chain: `micro` partial opacity, `atm` grid, `surf` layer table,
   hydrogen at the spin-down field, new ensemble.
5. Timings on a quiet machine, one lane at a time.
6. Final cut: hero 4K still, the 60 s video, R5 table, labelled ensemble.

Gate before any commit: `python3 -I truth/check.py --render`,
`python3 -I truth/tools/red_tests.py`, `python3 -I tools/test_pace.py` clean.

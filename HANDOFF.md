# HANDOFF — 2026-12-28 (night session, clean-sheet blitz in flight)

## State

Owner's instruction: clean-sheet the project and finish it in one session,
with Fable as advisor and one Opus 5.6 lead per parallel lane. Claude agents
only. Never over pace on the Claude weekly quota.

- Branch `cleansheet` (from `master` 355bacf) is the integration branch. Not
  pushed. Lanes work on `lane/<name>` in their own worktrees and are merged
  into `cleansheet` by the advisor.
- Contract: `PRD.md`, section "Clean-sheet build contract (2026-12-28)". It
  is appended, not rewritten, because `truth/` entries anchor to the PRD text.
- Seven lanes: `gr`, `render`, `phot`, `sky`, `micro`, `atm`, `surf`. Crates,
  ownership of `truth/entries` files and pace floors are in the PRD table.
- Each lane keeps `worklog/2026-12-28-<name>.md` with a `## State` block on
  top. Read those for per-lane truth; this file is the advisor's summary.
- `truth/`: 493 entries (395 blessed, 97 rejected, 1 proposed), 0 errors,
  tree 177 green / 316 yellow at session start. Kept as the provenance spine.
- `archive/v1`: reading material only. Nothing is salvaged.

## Pace

- `python3 -I tools/pace.py status` reads the owner's `quota` CLI. Headroom is
  the elapsed share of the weekly window minus the used share, in points.
- At 23:16 CET on 2026-12-28: used 80.0%, pace 89.45%, headroom +9.45 points.
  The window resets 2026-12-29 17:00 CET. Headroom accrues 0.595 points/hour,
  and starts from zero again after the reset.
- Lanes gate themselves at their floor (2.0 to 3.5 points). The advisor's
  watchdog trips at 1.0 point and cancels lanes, lowest priority first:
  `sky`, then `micro`, `atm`, `surf`, then `phot`, then `render`, `gr`.
- Codex was 2 points ahead of pace and is not used. Gemini is not used.

## Decisions taken tonight

Rust workspace; own numerical kernels; both camera projections; diffuse sky
from Gaia itself; no v1 salvage; new truth entries stay `proposed` until a
cross-model review round. Details in the PRD contract.

## Next steps

1. Merge lanes into `cleansheet` as they report green: `gr` first, then
   `render`, `phot`, `sky`, then the physics chain `micro` -> `atm` -> `surf`.
   Regenerate `Cargo.lock` on merge instead of resolving it by hand.
2. Final cut (one more Opus lead): hero 4k still at periastron, the 60 s
   video, the HDR radiance behind both, the labelled ensemble, the R5 table.
3. Cross-model review round on the `proposed` truth entries once Codex is
   behind pace and the owner allows it.

Gate before any commit: `python3 -I truth/check.py --render`,
`python3 -I truth/tools/red_tests.py` and `python3 -I tools/test_pace.py`
clean.

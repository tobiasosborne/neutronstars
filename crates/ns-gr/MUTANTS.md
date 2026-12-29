# Mutants of ns-gr

`cargo mutants --list` names the mutants. Compiling the crate once per mutant would take
nine hours here, so a scratch script writes all mutants of a batch into one build, each
as an arm of a run-time switch inside its function, and runs the tests once per
mutant. "Timeout" is a mutant whose loop no longer ends; it counts as caught. "Does not
compile" is a mutant that the type checker rejects.

What survived is explained below, by place. Mutants that pointed at a missing test are
not in the list: the test was written (`guards`, `edges`, `orbits`, `camera`,
`double_double`, unit tests of `maps`, `pixel` and `bound`), or the code they showed to be
superfluous was removed (the bracket in `emission_angle`, a cancellation branch in
`late_rg`, `LogMap::is_empty`).

**This run is not finished.** The owner called time on 2026-12-29 07:10. State per file:

| file | mutants | does not compile | caught | timeout | survived | status |
|---|---|---|---|---|---|---|
| `kernel` | 321 | 26 | 251 | 8 | 36 | all explained below |
| `exact` | 275 | 46 | 214 | 0 | 15 | all explained below |
| `setup` | 95 | 20 | 70 | 2 | 3 | all explained below |
| `orbit` | 283 | 26 | 236 | 2 | 19 | all explained below |
| `camera` | 183 | 7 | 169 | 4 | 3 | all explained below |
| `images` | 203 of 266 | 2 | 162 | 0 | 39 | 4 have a new test, 35 explained; 63 not run |
| `pixel` | 156 of 284 | 66 | 80 | 4 | 6 | 2 explained, 1 has a new test, **3 open**; 128 not run |
| `pixel`, `maps`: method calls | 145 of 262 | 5 dropped | 140 | 1 | 4 | 2 explained, **2 open**; 117 not run |
| `maps` | 300 of 340, older run | | 179 | | 116 | survivors led to new unit tests, **not rerun** |
| `frame`, `simd`, `limb`, `disc`, `vec3`, `star`, `real`, `reference`, `audit`, `bound` | 0 | | | | | **not run** |

"Survived" means against the fast part of the tests (no `proof_*`, no random frames, no
row-by-row comparison with the reference except where a file needs it). The second pass
of the survivors against all tests was not started. New tests have not been
rerun against the mutants they were written for.

`cargo mutants` changes operators only. The vector kernels are written as method calls, so
their mutants (`.mul` for `.add`, `.fma` for `.fnma` and so on) come from a list of our own.

**Open**, neither killed nor explained:
- `pixel` 387:19 and 387:41, sign of the two highest terms in the `f32` series of `|n|`. A
  test at the shortest focal length the `f32` rows accept (696 px) should see them.
- `pixel` 703:62 `== -> !=` in `sky_group`, 728:12 `<< -> >>` in `full`, 754:34 `- -> +` in `kernel`.

## Reasons

**E, equality.** `<` against `<=` (or `>` against `>=`) where both sides give the same
number at equality, or where equality is a single floating-point value that no
argument reaches. `kernel` 97, 136, 148, 235, 241; `exact` 62, 79, 80, 91, 110, 185, 194; `orbit`
207, 221, 251; `camera` 109, 155, 174; `setup` 33; `images` 73, 82, 86, 89, 109, 128, 129.

**S, start of an iteration.** The first guess, the stopping rule or the bracket of a
Newton iteration whose result is checked or polished afterwards. Another start
gives the same root in another number of steps.
- `exact` 180, 185 (`emission_angle_dd`): three more steps in double-double follow, and
  an assertion that the last one is below 1e-24. `psi` increases with `alpha`: one root.
- `kernel` 241, 246 (`negative_root`): `y^2 (1 + y)` is increasing and convex for `y > 0`, so
  Newton converges from every positive start; two double-double steps follow.
- `orbit` 205, 207, 221 (`at_proper_time`): `tau(s)` is increasing and convex; the loop
  ends only when a step is below 1e-18 of the result.
- `images` 67, 73, 78 to 92 (`invert_sweep`): every return asserts the residual of
  `Phi(xi) = phi` to 1e-18, and `Phi` decreases with `xi`: one root.

**R, redundant thresholds.** `kernel` 97, 136, 146 to 148, 228 and 152.
- An arc is halved until `size/w <= 4e-4`, `w = V - 1/3`; the series is cut after the
  11th power of that. Over 200,000 random rays the largest `size/w` at the end of the
  halving, and the first omitted term, are

  | mutant | `size/w` | omitted |
  |---|---|---|
  | none | 4.0e-4 | 1.3e-37 |
  | `V + 1/3`, `V - 3`, `V - 1` | 4.0e-4 | 1.3e-37 |
  | `null_size`: `y - 1/3` | 8.6e-4 | 5.5e-34 |
  | `null_size`: `y/3` | 1.4e-3 | 1.3e-31 |
  | `null_size -> 1` | 2.4e-3 | 4.4e-29 |

  All are below what a double-double test at 1e-28 can see, and 13 digits below `f64`. (Large
  `y` means small `beta`, and then `V` is large by itself.)
- In `arc_integrals` one bound is for the size of the cubic (`big`), one for the farthest
  pole (`far`). Every caller has the pole at `v = 1`, so `far >= 2500`, and `big >= 1443`.
  Without `big` the table's last row applies, without `far` the pole is 4.6e-4 of `w`.
- `rx < 0` marks an arc beyond the half period. In `arc` it comes with `V <= 2`, which is
  halved anyway; in `arc_integrals` `rx` is a square root.
- `m += 1` counts for a guard against an endless loop.

**N, factors of one.** `orbit` 160 to 181: `x * sign` against `x / sign`, `sign = +-1`.

**P, only slower.** `pixel` 555: the short series for slow spin is an
approximation of the general branch, exact to rounding; without it the general branch
runs. `pixel` 616: `close_by -> false` always takes the full arc tangent.

**G, guards behind guards.** `setup` 96: the upper end of the sky argument is clamped,
and the map has a guard piece beyond its end; either is enough for the few ulp by which
`Y` can exceed 2.

**Q, the nudge.** `pixel` 304:61 and 412:85: `q_1` is moved off zero by 1e-30 so that a ray
through the exact centre has a plane. The sign of 1e-30 does not matter.

**Killed by a test written since, not rerun.** `pixel` 533 (`time_dilation_series_at_the_ends_
of_their_ranges`), `images` 128 and 160 (`images_on_the_axis`, `images_return_*`).

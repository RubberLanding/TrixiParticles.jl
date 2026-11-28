# Error at the refinement transition: hypotheses

Written only by the coordinator session (`experiments-02`, worktree `~/experiments`).
The investigating sessions write `FINDINGS_E1.md` and `FINDINGS_E2.md`. They propose changes to
this table in their findings or by message.

Started 2026-11-28. Goal of the investigation (see the briefs): find out whether the error that
the refinement adds at the transition is a bug or inherent to the method, and whether it
converges. Fixing an inherent error is not the goal.

Status: **open** (not tested), **measured** (shown by a run, with numbers), **refuted**,
**partial** (explains a part, the rest is open).

## Main hypothesis

| ID | Hypothesis | E1 (Taylor-Green) | E2 (Poiseuille box) | Status |
|---|---|---|---|---|
| H1 | **Crossing error.** Fluid that crosses the transition (split on the way in, merge on the way out) gets an error that the time steps then spread out. In E2 the flow passes once and leaves through the outlet, so the error is bounded. In E1 the box is periodic, the same fluid crosses again and again, and the error grows linearly with time. | Box along the separatrices (no crossing): no growth, no drift. Interval 50 instead of 10: same error. 70% of the smooth error builds up in the time steps, 10-12% each in merge, split and shift. | The error jumps where the flow enters the box (0.14 for 0.1 < x < 0.2, then 0.28 for 0.3 < x < 0.4) and stays flat behind it. It doesn't grow in time (0.260 for t = 2 to 6). | open |

How to test H1: measure the error that one crossing adds, at two or three resolutions. If it doesn't
shrink with resolution, that points to an inconsistency (a bug or a missing correction). If it
shrinks but the number of crossings grows faster, the error is inherent. Separate the entry (split)
from the exit (merge).

## Candidate parts of the crossing error

| ID | Hypothesis | E1 | E2 | Status |
|---|---|---|---|---|
| H2 | **Copied child velocity.** The new particles of a split copy the velocity of their parent, an error of (∇v)δ at every split. Fix: `ParticleRefinement(split_velocity_gradient=true)` (`ace7011`, opt-in). | not tested (the E1 sweep ran without it, and the option exists only on `debug-poiseuille`) | about half of the box excess over uniform 0.01. Box 0.270 → 0.208 / 0.203 with the prototype gradient. Fine walls: 0.330 → 0.287 at 0.02 / 0.01. | partial (E2), open (E1) |
| H3 | **Refinement shifting setting** (θ, iterations, `pst_equilibrium`) changes the transition error. **The experiments differ:** E1 and E3 use θ = 1 and 20 iterations, E2 the defaults (θ = 0.5, 100 iterations). Both use `pst_equilibrium=true`. | with the drift removed, 5 / 20 / 100 iterations give 2.02 / 1.73 / 1.60% at t = 1 (n = 30). **Cross-test 2026-11-28:** the E2 setting gives the same error and the same growth (see below). | with the gradient: 100 it. 0.208, 30 it. 0.263, 10 it. 0.268. Without the gradient: 10 it. 0.360, no refinement shifting 0.361. **Cross-test 2026-11-28:** the E1 setting is 11-15% worse (see below). | **measured: not the mechanism; changes the size in E2 only** |
| H4 | **Momentum is not conserved at the transition.** (a) The velocity correction of the refinement shifting (Eq. 37) isn't antisymmetric in a and b. (b) The average-pressure term subtracts p̄_a, which differs between particles. Fix for (a): `ShiftingHaftu(conserve_momentum=true)` (`7f80207`, opt-in). | measured: the drift is about half of the error at t = 1 (n = 20: 4.80 → 2.46% with all drift removed). `conserve`: 4.80 → 2.85% (n = 20), 2.69 → 1.96% (n = 30). | possibly the same: upstream of the box, the mass flux of the particle velocities is 1.2% too low, and the refinement shifting carries the difference. `conserve_momentum` not tested. | measured (E1), open (E2) |
| H5 | **Refinement shifting without splits adds error.** | not tested (refined run at ratio 1) | ratio 1 (no splits): 0.182 / 0.188 / 0.180 against uniform 0.130. Without refinement shifting 0.128, with `pst_equilibrium=false` 0.129, with 10 iterations 0.129. Doesn't carry over to the box (there these settings make it worse). | partial (E2), open (E1) |
| H6 | **Arrangement after the split.** Light, closely spaced particles at the entrance: 20% of the core particles at 0.2 < x < 0.3 have less than half of the reference mass, and the mean spacing in the box is 0.0043 instead of 0.005. The time steps relax them, and the velocity error this creates is spatially organized (E1's "likely mechanism, not shown"). | not shown | the churn of splits and merges is refuted (`max_mass_factor` 1.2: 0.291). The arrangement itself is not tested. | open |

## Cross-test of the shifting setting (H3), 2026-11-28

Run by the coordinator, 4 threads per run, `SerialUpdate()`. Before the reproducibility framework,
so no run records (evidence **reconstructed**). Logs, the runner script `cross_shift.sh` and the
environment of the E2 runs (`env_e2/`) are archived in
`~/archive/legacy-scratch/experiments/9b122cc0-8ee5-4b14-b1c9-463c724f822f/`.

**E1**, `dev/debug_tgv/drift_test.jl n=30 refined=true` on `refinement/debug-tgv` (`e51953d` plus the
uncommitted worktree; `theta` option added by the coordinator, default 1.0 = old behaviour).
L2 global / box:

| Run | Shifting | t = 0.25 | t = 1 | mean [0.25, 1] |
|---|---|---|---|---|
| `drift=none` (old log `r30_none`) | θ = 1, 20 it. | – | 2.69 / 2.59% | 1.78 / 1.56% |
| `drift=none` | θ = 0.5, 100 it. | 1.20 / 0.72% | 2.78 / 2.86% | 1.84 / 1.70% |
| `drift=all` (repeat) | θ = 1, 20 it. | 0.95 / 0.67% | 1.73 / 1.87% | 1.32 / 1.16% |
| `drift=all` | θ = 0.5, 100 it. | 1.06 / 0.66% | 1.71 / 1.83% | 1.38 / 1.22% |

The repeat of `drift=all` gives 1.73% against 1.70% in the old log `r30_all`. That's probably from
`e51953d` (EDAC) between the two runs, not checked, so differences under about 0.05 points are noise
here. Result: **the E2 setting changes neither the error nor its growth in E1.**

**E2**, `dev/debug_poiseuille/variants.jl` (committed version) on `refinement/debug-poiseuille`
(`1a17df5`), box `dx=0.005 coarsebc=true split=hex visc=morris eps=1e-6 psteq=true`. L2 of the
script's log line (not the "total" of `LIMITATIONS.md`, which is evaluated differently: base 0.262
here, 0.270 there):

| Run | Shifting | L2 | change |
|---|---|---|---|
| base | θ = 0.5, 100 it. | 0.262 | (reproduces the old log `box_0.005` exactly) |
| base | θ = 1, 20 it. | 0.291 | +11% |
| prototype gradient `splitgrad=1` | θ = 0.5, 100 it. | 0.204 | (old: 0.203 / 0.208) |
| prototype gradient `splitgrad=1` | θ = 1, 20 it. | 0.234 | +15% |

Result: **in the box, the E1 and E3 setting makes the error 11-15% larger**, with and without the
gradient. It's the same direction as the iteration tests before (fewer iterations, larger error).

Conclusion: the shifting setting is not the mechanism in either experiment. Each session keeps its
own setting. The setting changes the size of the error where fluid flows through the transition (E2)
and not in E1. For the thesis runs this is a freeze decision: E3 uses θ = 1 and 20 iterations and
has flow through the transition like E2 (see `experiments/PLAN.md`, section 5).

## Refuted (do not test again without a new reason)

| Experiment | Not the cause | Evidence |
|---|---|---|
| E1 | the number of refinement calls | interval 50 instead of 10: 1.63% vs 1.73% |
| E1 | PST and the average pressure (for the second cause, i.e. with the drift removed) | `pst=off`: 1.73% |
| E1 | a local error at the transition | error at t = 1 is similar for fine (1.9%), graded (1.7%) and coarse (1.6%) particles; 71% is smooth (|k| <= 2) |
| E1 | a larger static force error of the refined arrangement | static test: smooth part 0.17 refined n = 30, 0.33 uniform 30 |
| E2 | the momentum term of the particle shifting | gradient form worse (0.298), no PST 0.280 / 0.323 |
| E2 | the churn of splits and merges, light new particles | `max_mass_factor = 1.2`: 0.291 (32-76% fewer new particles) |
| E2 | the grading | spacing ratio 2: 0.272 |
| E2 | the splitting pattern | symmetric triangle: 0.263 |
| E2 | the walls | box with coarse walls and open boundaries still 2.1x uniform 0.01 |

## Sources

- E1: `dev/debug_tgv/README.md` on `refinement/debug-tgv` (worktree `~/debug-tgv`), sections
  "Momentum drift in E1", "Fixes", "Second cause: flow through the transition", "E1 full sweep".
- E2: `experiments/e2_pipe_flow/LIMITATIONS.md` on `refinement/debug-poiseuille` (worktree
  `~/debug-poiseuille`), sections "Velocity of the new particles" and "Refined box with coarse walls
  and open boundaries".

## Log of changes to this table

- 2026-11-28: created from the E1 README and E2 LIMITATIONS.md.
- 2026-11-28: H3 cross-test added. The cross-check tasks were removed from both briefs.

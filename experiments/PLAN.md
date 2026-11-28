# Plan of the thesis experiments

Central plan of the experiments E1 to E3. Branch `refinement/experiments` (worktree `~/experiments`).
The benchmarks have their own plan (`benchmarks/PLAN.md` in `~/benchmark`). Started 2026-11-28.
**Draft:** points marked OPEN are still to be decided.

## 1. Goal

The thesis implements particle refinement in TrixiParticles. The experiments **quantify the error
the refinement adds, and show whether it converges.** Where the error doesn't converge, the
experiments characterize it (size, scaling with resolution and time, where it arises, the causes
that are excluded) and the thesis reports it as a limitation.

Not the goal: showing that refinement beats uniform runs, or a convergence order. A refined run that
is as accurate as the uniform fine run at a lower cost would be welcome (most likely in E3), but it
isn't required. The cost of the refinement is measured by the benchmarks, not here.

How the added error is measured: section 2, "Added error".

## 2. Common rules

- **Bounds.** Each refined run is compared with the uniform runs at its coarse spacing (what you'd
  get without refinement) and at its fine spacing (the best the refinement could do).
- **Added error (reported): the net error against uniform coarse.** E_refined − E_uniform,coarse
  over the whole evaluated domain (E1: global L2; E2: the evaluated channel; E3: Cd, Cl amplitude and
  St against the D/Δx = 80 reference). A correct refinement gives ≤ 0, since adding resolution
  shouldn't make the solution worse, so a positive value is an error the refinement added. The
  refinement converges if the net error goes to zero with resolution.
  - It is a net value (the gain from the fine region minus the error of the transition), so it is a
    lower bound: at coarse levels a large gain can hide the transition error. It is therefore always
    reported **with its time evolution** (E1: refined grows linearly while uniform stays flat, already
    at n = 20, where the net value at t = 1 is −1.49 points).
  - The fine bound (uniform at the fine spacing) is context only: where the run exists, otherwise
    estimated from the uniform convergence and marked as an estimate. No uniform runs are added only
    for it (e.g. no uniform 1/160 in E1).
  - Not the region alone: the added error spreads out of the refined region (E1: global smooth mode;
    E2: carried downstream of the box), so a measure inside the box would miss part of it.
- **Isolated error (diagnosis only).** The transition error alone, from a control run that has the
  refinement but not the error under test (E1: box along the separatrices, no crossing; E2: ratio 1,
  exact or gradient child velocity). Errors and fractions per region (fine, graded, coarse) also
  belong here. Used to find and explain causes, and in the limitation sections of the thesis, labelled
  as a diagnosis ("about half of the excess comes from X"). Not the reported measure: the controls
  differ between the experiments and don't exist for every case (E3).
- **One numerical setup** for all experiments, where the case allows it: `SummationDensity`,
  `ViscosityMorris` with `epsilon=1e-6`, `ShiftingHaftu(pst_equilibrium=true)`, hexagonal splitting.
  The refinement shifting differs: E1 and E3 use θ = 1 and 20 iterations, E2 θ = 0.5 and 100
  iterations. Cross-test 2026-11-28 (`transition/HYPOTHESES.md`, H3): it isn't the mechanism of the
  transition error in either experiment, and the investigations keep their own settings. It changes
  the size of the error with flow through the transition (E2 box: +11-15% with θ = 1, 20 it.), not in
  E1. The setting of the thesis runs is decided at the freeze (section 5).
- **Fair start.** Uniform and refined runs start from equivalent states (E1: relaxation, then the exact
  solution at t = 0; E2: fine start).
- **Explain, don't tune.** No parameter is chosen by the smallest L2 error, since errors cancel.
  Budgets (energy, momentum) explain a change.
- **Accuracy against speed:** (1) a bug or instability is fixed at any cost; (2) does it matter for
  what is reported, over the longest run needed; (3) does it vanish with resolution; (4) is the fix
  cheaper than a finer spacing; (5) otherwise an opt-in option, off by default, reported as a
  limitation with its cost.
- **Code changes** in `src` are opt-in options, off by default, bit for bit identical when off,
  with a test.
- **Runs:** `SerialUpdate()` for every run that is compared or reported (`ParallelUpdate()` is allowed
  for debugging). Exception: large runs where the serial update dominates the step (the E3
  reference). Such runs state the update strategy, and their differences are only interpreted
  above the run-to-run spread. The grid NHS until the benchmarks are done. PointNeighbors `4842a89`, which raises an
  error on a cell capacity overflow.
- **Repeats:** 2 to 3 seeds where a difference is small. Otherwise one run per point, stated.

## 3. Branches and integration

| Branch | Worktree | Contents | Merged into this branch |
|---|---|---|---|
| `refinement/experiments` | `~/experiments` | shared code (`experiments/common/`), E1-E3 with the old settings, this plan, `transition/` | – |
| `refinement/debug-tgv` | `~/debug-tgv` | E1 analysis (`dev/debug_tgv/`), `conserve_momentum` (`7f80207`), pairwise EDAC (`e51953d`, worse); the E1 rewrite to the thesis plan is uncommitted | no |
| `refinement/debug-poiseuille` | `~/debug-poiseuille` | E2 settings, `split_velocity_gradient` (`ace7011`), `LIMITATIONS.md`, results | no |
| `refinement/debug-vortex-street` | `~/debug-vortex-street` | E3 with the E2 settings (`561de4a`); uncommitted: St detector, load balancing port, `reference_run.jl` | no |
| `refinement/benchmark` | `~/benchmark` | benchmarks; correctness fixes of the experiments also go there | – |

OPEN: when and how the debug branches come back into this branch (now per experiment, or at the
code freeze), and which opt-in fixes come along.

## 4. Experiments

### E1: Taylor-Green vortex

- **Question:** the added error in a flow with an exact solution, without walls.
- **Setup:** `experiments/e1_tgv/run.jl` on `refinement/debug-tgv` (uncommitted): box
  [0.25, 0.65] x [0.20, 0.60], ratio 2, grading 1.2, n = 20, 30, 40, 80 (refined n / 2n), t = 1,
  fair start.
- **Status:** full sweep done. Ratio refined / uniform coarse at t = 1: 0.76, 1.13, 1.11, 2.42. The
  refined error grows linearly with time (fluid crossing the transition) and hardly converges.
  Evidence: `dev/debug_tgv/README.md`.
- **Now:** time box of 1 to 2 days, `transition/BRIEF_E1.md`: limitation note, then
  `split_velocity_gradient`, the shifting setting, ratio 1, the mechanism. Then the user decides.
- **In the thesis:** OPEN (depends on the time box).

### E2: Poiseuille flow

- **Question:** the added error with walls and open boundaries.
- **Setup:** `experiments/e2_pipe_flow/run.jl` on `refinement/debug-poiseuille`, settings `fixed`
  (hexagonal, fine start), optional `--gradient`.
- **Status:** the series refined at the walls is closed, with three levels (0.577 / 0.330 / 0.166,
  uniform fine 0.428 / 0.128 / 0.071). Its error mixes the coarse core with the refinement. The
  refined box (the clean measurement) exists at one level only: 0.270, uniform coarse 0.130.
  Report: `experiments/e2_pipe_flow/LIMITATIONS.md`.
- **Now:** time box of 1 to 2 days, `transition/BRIEF_E2.md`: box at three levels with the gradient
  from `src`, the shifting setting, `conserve_momentum`, the mechanism.
- **In the thesis:** the bounds figure of the series refined at the walls, the box convergence (from
  the time box), the limitations. OPEN: confirm after the time box.

### E3: Vortex street

- **Question:** the added error in an unsteady flow with forces and a vorticity criterion. The only
  case with a local feature, so the only one where refinement can pay off.
- **Setup:** `experiments/e3_vortex_street/run.jl` on `refinement/debug-vortex-street`, Re = 100,
  domain 30D x 20D, E2 settings (`--settings=example` for the settings of the example), rings around
  the cylinder.
- **Judged by:** Cd, Cl amplitude and St against the uniform D/Δx = 80 reference, and each refined run
  between its uniform coarse and fine bounds. Literature values only as a sanity check.
- **Status:**
  - Gate, part 1 (uniform D/Δx = 10, t = 20): example and adapted settings agree within 0.5%.
    The Cl amplitude is far too low at this resolution.
  - The St detector counted a noise crossing. A fix is in the worktree, uncommitted.
  - The reference (uniform D/Δx = 80, t = 30) has been running since 2026-11-28, from the frozen
    code in `~/e3_reference` (`README.md` there), 64 threads, about 4.2 days. It uses
    `ParallelUpdate()` (user's choice, 2026-11-28): `SerialUpdate()` took 5.3 s/step at this size
    (about 9.8 days), and a restart already differs at the integrator tolerance.
  - Gate, part 2 (short refined runs at D/Δx_min = 40, t = 3, stability only) not run. It covers
    every ratio of study B and can run before the freeze.
- **Runs** (decided 2026-11-28). Levels are named by D/Δx_min, the spacing at the cylinder.
  Everything runs after the reference has finished (about 2026-12-02) and after the freeze; part 2
  of the gate only after the reference.

  | Study | Refined | Compared with | Measure |
  |---|---|---|---|
  | A: convergence | D20, D30, D40, D60 at ratio 2, from coarse to fine, evaluated after each level | coarse bounds uniform D10 (exists), D15, D20, D30; reference D80 | net error, as E1 and E2 |
  | B: payoff | ratios at D/Δx_min = 40 (ratio 2 = the D40 run of study A) | uniform D40 (same resolution at the cylinder), reference D80, particle count | distance to uniform D40; **exception** to the net measure, since the coarse bound of ratio 8 (uniform D5) isn't informative |
  | Criteria | spatial only at D40, ratio 2 | the vorticity run D40, ratio 2 | St, Cl amplitude, particle count; also a test of the crossing error (the moving refined region crosses much more) |

  - Uniform D20, D40 and D80 also estimate the reference's own error. D60 is decided after D40:
    only if the D40 differences stand out from that uncertainty.
  - No D50: 0.6-1 day for little information between D40 and D60. No refined D80: about as
    expensive as the reference (3-5 days, `ParallelUpdate()`), more than twice that with
    `SerialUpdate()`.
  - Ratios of study B: 2, 3, 4, 6, 8 (decided 2026-11-28; evenly spaced on a log scale, 3 and 6 add
    about 10-20 h, 5 and 7 left out). 8 is the cheapest run and the case where refinement should pay
    off. Cell capacity per ratio as in the benchmarks (`cell_capacity` in
    `benchmarks/setups.jl`: 100 up to ratio 3, 200 up to 4, 700 up to 8); PointNeighbors raises an
    error on an overflow, so a wrong capacity can't go unnoticed.
  - Integral quantities over the same window in every run, and over successive windows (e.g. 5 time
    units) as the time evolution.
  - Cost estimates (not measured; refined about 0.6 to 1.0 times the uniform run at its fine spacing,
    reference about 4.2 days on 64 threads): D20 1-2 h, D30 3-5 h, D40 8-13 h, D60 1.1-1.8 days;
    uniform coarse bounds together less than half a day, uniform D40 about 13 h. Each run is timed for a
    few steps before it is started.
- **In the thesis:** study A as the convergence result (net error), study B as the payoff result,
  the criteria comparison.

## 5. Code freeze and final runs

One frozen commit for all thesis runs of the experiments, shared with stage 2 of the benchmarks
(`benchmarks/PLAN.md`, "Stage 2"). Condition there: E1 and E2 done, E3 passed its gate, no `src`
change open.

To decide before the freeze (OPEN):
- `split_velocity_gradient` and `conserve_momentum`: on or off in the thesis runs;
- θ and the iterations of the refinement shifting (H3). E3 has flow through the transition like the
  E2 box, where θ = 1 with 20 iterations (the E3 setting, chosen for speed: `shifting=fast` of the
  benchmarks) was 11-15% worse. Weigh this against its cost with the accuracy-against-speed order;
  the benchmarks measure the cost;
- `ee083ac` (average pressure over the pairs in support, only on `refinement/benchmark` so far);
- the load balancing (`0d0d1cc`), already on `refinement/benchmark` and `main`.

## 6. Reproducibility

See `REPRODUCIBILITY.md` (agreed 2026-11-28): tiers (thesis numbers, evidence for a decision,
exploration), one layout on all branches, run records written automatically by
`common/provenance.jl` (the harness does it for every run), short reports with one section per
decision, `PROVENANCE.md` for the thesis numbers. The old scratchpads are copied to
`~/archive/legacy-scratch/`.

## 7. Open points

1. (decided 2026-11-28, see section 2)
2. The refinement shifting setting of the thesis runs: at the freeze (section 5).
3. Integration of the debug branches (section 3).
4. E1 and E2 in the thesis: after the time box.
5. E3: `run.jl` still has the old full profile (D20, D40, D80; ratios 2, 4, 8) and has to be changed
   to the decided runs (section 4, E3).
6. (decided 2026-11-28, see section 6)

## 8. Decision log

One line per decision, with its evidence (`REPRODUCIBILITY.md`). "Choice" means a decision without
runs. **Reconstructed** means evidence from before the framework: commit and command are inferred,
not recorded. Branches: `tgv` = `refinement/debug-tgv`, `pois` = `refinement/debug-poiseuille`,
`vs` = `refinement/debug-vortex-street`. `legacy` = `~/archive/legacy-scratch/`.

| Date | Decision | Evidence |
|---|---|---|
| 2026-11-23 | `SummationDensity` in all experiments (`960af49`) | choice (after the supervisor meeting) |
| 2026-11-23 | the grid NHS in the experiments until the benchmarks are done | choice |
| 2026-11-23 | Poiseuille with Lastiwka open boundaries first, `average_inflow_velocity=false` | trial E2 at 0.02, t = 3: uniform 0.4%, refined 0.9%; with the default `true` 9%. **Reconstructed**, from Claude's notes only; logs possibly in `legacy/debug-poiseuille/` |
| 2026-11-24 | E1 plan: spacings, off-center box, t = 1, stop rule, fair start | choice; fair start from `tgv`: `dev/debug_tgv/README.md` "Grading and fair start", `results/fair_start` (reconstructed) |
| 2026-11-24 | `ViscosityMorris` instead of `ViscosityAdami` | `tgv`: README "Viscosity (cause 1)", `results/viscosity_static`, `results/energy_adami`, `results/energy_morris` (reconstructed) |
| 2026-11-24 | `pst_equilibrium=true` in the refinement shifting | `tgv`: README "Refinement shifting and the PST term (cause 2)" (reconstructed) |
| 2026-11-24 | `epsilon=1e-6` in all runs | `tgv`: README "`epsilon` (cause 3)", `results/energy_eps` (reconstructed) |
| 2026-11-25 | E2 goal "refinement doesn't break the simulation" | choice (replaced 2026-11-28, see below) |
| 2026-11-25 | E2 settings `fixed`: hexagonal splitting, fine start; no `TriangularSplitting` | `pois`: `LIMITATIONS.md` "Splitting pattern", "Layer of fine particles at the wall"; results `d612979`, scripts `f9dfc5e`; runs in `legacy/debug-poiseuille/cd1ac5d8-.../logs` (reconstructed) |
| 2026-11-25 | the wall velocity extrapolation is a limitation, not fixed (also in uniform runs) | `pois`: `LIMITATIONS.md` "Wall velocity extrapolation", `dev/debug_poiseuille/swap.py` (reconstructed) |
| 2026-11-26 | `split_velocity_gradient` as an opt-in option (`ace7011`) | `pois`: `LIMITATIONS.md` "Velocity of the new particles"; prototype runs `legacy/debug-poiseuille/7d20113e-.../logs` (`y_*`, `z_*`); fine-wall runs in `results/full` (`1a17df5`) (reconstructed) |
| 2026-11-26 | E2 closed with `LIMITATIONS.md` (`f6f066c`) | `pois`: `LIMITATIONS.md`, bounds figure from `results/full` |
| 2026-11-26 | E3 uses the E2 settings (Morris, `epsilon=1e-6`, `pst_equilibrium`), the gradient off | `vs`: `561de4a`; gate part 1: `results/gate` (example and adapted agree within 0.5%) (reconstructed) |
| 2026-11-26 | `conserve_momentum` (`7f80207`) and pairwise EDAC (`e51953d`) opt-in, not for `main` | `tgv`: README "Momentum drift in E1", "Fixes", `results/drift_test` (reconstructed) |
| 2026-11-28 | E3 reference: uniform D80, t = 30, `ParallelUpdate()` | `~/e3_reference/README.md` (timing of `SerialUpdate()`: 5.3 s/step) |
| 2026-11-28 | goal: quantify the error the refinement adds, and show whether it converges | choice (this plan, section 1) |
| 2026-11-28 | E1: limitation note, then a time box of 1-2 days; E1 and E2 time boxes in separate sessions via `transition/` | choice; E1 sweep in `tgv` README "E1 full sweep" |
| 2026-11-28 | reported measure: net error against uniform coarse with its time evolution; fine bound as context; isolated error as diagnosis | choice; E1 global and box errors in `tgv` README "E1 full sweep" |
| 2026-11-28 | shifting setting not treated as a cause; each experiment keeps its own, checked at the end | `transition/HYPOTHESES.md`, "Cross-test of the shifting setting" (reconstructed) |
| 2026-11-28 | large runs may use `ParallelUpdate()` if they say so | choice |
| 2026-11-28 | E3 runs: study A D20, D30, D40, D60 (D60 after D40), no D50, no refined D80; study B against uniform D40 and the reference, ratios 2, 3, 4, 6, 8; the comparison of the criteria kept | choice; cost estimates in section 4 (not measured) |
| 2026-11-28 | reproducibility framework (`REPRODUCIBILITY.md`), set up before the E1 and E2 sessions start | choice |
| 2026-11-28 | integration of the debug branches: later | choice |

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
  `ViscosityMorris` with `epsilon=1e-6`, hexagonal splitting, and (changed 2026-11-30, S1) the
  refinement shifting `ShiftingHaftu(pst_equilibrium=false)` (the operator of Eq. 15 of Haftu et
  al.) with the PST of the time integration without its momentum term
  (`momentum_equation_term=nothing`, as in the code of Haftu et al.). `pst_equilibrium=true` is the
  source of the non-converging transition error of E1 and E2 and is no longer used. Which PST operator
  goes with it is open (section 5). The refinement shifting differs: E1 and E3 use θ = 1 and 20
  iterations, E2 θ = 0.5 and 100 iterations. Cross-test 2026-11-28 (`transition/HYPOTHESES.md`, H3): it isn't the mechanism of the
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
| `refinement/interface-robustness` | `~/interface` | interface study: different spacings of fluid, walls and open boundaries (`dev/interface/INTERFACE.md`); based on `refinement/debug-shift` (`ac1140a`) for its E2 driver | no |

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
  - The reference (uniform D/Δx = 80, t = 30) ended 2026-12-02 17:32 (seg02, retcode Success),
    from the frozen code in `~/refinement/investigations/e3_reference` (`README.md` there),
    64 threads; output in `experiments/e3_vortex_street/results/reference/uniform_D80_rings/` of
    `~/refinement/investigations/debug-vortex-street`. It uses `ParallelUpdate()` (user's
    choice, 2026-11-28: `SerialUpdate()` took 5.3 s/step, about 9.8 days, and a restart already
    differs at the integrator tolerance) and `SortingCallback(dt=0.05)` from t = 1.5 (patched
    for `PolyesterBackend`). S1 already compares its D20 runs with it over t in [10, 20].
    Uniform runs keep the default PST with its momentum term, as in E2, so setting I doesn't make
    the reference invalid.
  - Gate, part 2 (short refined runs at D/Δx_min = 40, t = 3, stability only) not run. It covers
    every ratio of study B and can run before the freeze.
  - **Road to F2 (2026-12-03).** E3 and benchmark stage 2 run from the second frozen commit F2
    (section 5). In order, by `debug_vortex_street` unless noted:
    1. Records `dev/debug_vortex_street/` (plan, log, report) and the end entry of the reference
       run folder; commit the St detector fix.
    2. E3 code on the current settings: rebase or merge `refinement/experiments` (setting I,
       θ = 1 / 20, `conserve_momentum` off, `split_velocity_gradient`, factor 7 in `src`); check
       whether the cell capacity per ratio in `run.jl` is still needed with factor 7; count the
       light particles in the metrics (item 8).
    3. `src` needs of E3 for F2, each opt-in or a bug fix, with a test: the `SortingCallback`
       fix for `PolyesterBackend` (uncommitted on `refinement/debug-vortex-street`; does
       sorting work with refinement?); the restart code of `refinement/restart` only if a run
       is longer than about a day (D60).
    4. `postprocess.jl`: reference loader, net error, reference uncertainty (uniform D20 / D40
       against D80), study B, criteria, common and successive time windows.
    5. Gate part 2 (D40, t = 3, ratios 2, 3, 4, 6, 8) and the timing estimates with the threads
       of the planned runs; check the interface note (grading inside the boundary layer of the
       cylinder, `NOTE_from_interface_study.md`).
    6. Coordinator: merge back, decide with `benchmarks` which performance changes go into F2,
       freeze F2, E1/E2 `--profile=check` on F2, export, then studies A, B and the criteria.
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
  - Update strategy (user, 2026-11-28): `ParallelUpdate()` for the long runs (D/Δx_min ≥ 40, as the
    reference), `SerialUpdate()` for the shorter ones. The serial update makes large runs about
    2.3 times slower (uniform D80: 5.31 against 2.29 s/step). The run-to-run spread of
    `ParallelUpdate()` isn't measured.
  - Cost estimates (not measured; refined about 0.6 to 1.0 times the uniform run at its fine spacing,
    reference about 4.2 days on 64 threads): D20 1-2 h, D30 3-5 h, D40 8-13 h, D60 1.1-1.8 days;
    uniform coarse bounds together less than half a day, uniform D40 about 13 h. Each run is timed for a
    few steps before it is started.
- **In the thesis:** study A as the convergence result (net error), study B as the payoff result,
  the criteria comparison.

## 5. Code freeze and final runs

**Two frozen commits (user, 2026-12-03; replaces "one frozen commit for all thesis runs").**
F1 for the final E1 and E2 runs, frozen now, so that they don't wait for E3. F2 later for E3 and
stage 2 of the benchmarks (`benchmarks/PLAN.md`, "Stage 2"; condition there: E1 and E2 done, E3
passed its gate, no `src` change open). F2 can add what E3 and the benchmarks need (the
`SortingCallback` fix for `PolyesterBackend`, the restart code, performance changes). F2 is valid
for the thesis only if E1's and E2's `--profile=check` runs reproduce on it: bit for bit, or
within the run-to-run noise where a change alters rounding (then stated in the thesis). The
published repository (item 10) is exported from F2 and contains the E1/E2 drivers of F1.
Run folder of F1: `~/refinement/investigations/e12_final` (`README.md` there).

To decide before the freeze (OPEN):
- `split_velocity_gradient` and `conserve_momentum`: on or off in the thesis runs;
  the time boxes recommend (2026-11-29, `transition/FINDINGS_E1.md` 03:32, `FINDINGS_E2.md` 01:41):
  `split_velocity_gradient` on in both; `conserve_momentum` on for E1 (periodic, to confirm with
  recorded runs), off for E2 and E3 (open boundaries, no effect in E2);
- **The shifting operators (S1, 2026-11-30; replaces the `pst_equilibrium=true` recommendation
  below).** Log: `dev/debug_shift/SHIFT_AMOUNT.md` on `refinement/debug-shift`. The non-converging
  error of E1 and E2 comes from the equilibrium of the `pst_equilibrium` operator, not from how far
  the shift moves the particles (a nudge as in the paper's code doesn't help). The converged
  refinement shift with Eq. 15 (`pst_equilibrium=false`) removes it: E1 refined converges at about
  order 1.7 (n = 80: 0.24% against 0.90%), and E2's net keeps converging at the third box level
  (+0.028 against +0.051). Decided: Eq. 15 in the refinement shift, the momentum term of the PST off.
  Open: the PST operator. Goal: a robust default for all flows, not the best setting for one flow.
  Candidates (refined runs about equal at n = 80):
  - I: PST with Eq. 15's weights and Sun's tensile term, default strength (two equilibria; worse
    with a stronger PST);
  - F ×1: Eq. 15 in both shiftings at the default strength (one equilibrium; its uniform TGV run is
    poorly ordered, so the net error needs a well-ordered reference);
  - F ×3: F with `sound_speed_factor=0.3` in the TGV (best uniform TGV run, but ×3 is too strong in
    E2: uniform 55% worse, ×5 fails, so it needs tuning per flow);
  - I′: the package's default PST with only its momentum term off (smallest change; tests running).
  **Update 2026-12-01:** I and F ×1 are kept for now; F ×3 and I′ are dropped (I′ 1.22 times I in
  E2's box at 0.01), and so is a Haftu-like strong PST with the nudge (ties with I at n = 40). In E3
  (refined D20, one run each) I is closer to the D80 reference than `pst_equilibrium=true` (Cd / Cl
  amplitude / St +3.6 / +2.4 / −0.7 % against +4.6 / +9.7 / −1.3 %); F crashed at t ≈ 18 (full cell
  list after splitting, cause open). Report: `dev/debug_shift/README.md` on `refinement/debug-shift`.
  Code on this branch (opt-in, default unchanged bit for bit):
  `ParticleShiftingTechnique(; haftu_density=ρ_0, haftu_tensile_term=false)` (I) or `=true` (F),
  with `momentum_equation_term=nothing` and `ShiftingHaftu(pst_equilibrium=false)`.
  E3 consequence: `run.jl` and `reference_run.jl` on `refinement/debug-vortex-street` still set
  `pst_equilibrium=true` (only refined runs use it), and the uniform reference runs the default PST
  with the momentum term on. Whether the reference stays valid depends on the chosen PST.
- **Decided 2026-12-02 (item 6): θ = 0.5 / 100 in E1 and E2, θ = 1 / 20 in E3.** θ and the
  iterations of the refinement shifting (H3). Superseded part: both time boxes recommended
  `pst_equilibrium=true`, as the smaller of two known errors (clarified 2026-11-29, see
  `transition/HYPOTHESES.md`, "Common"): it was added (`4f0a8d6` on `server/pst-equilibrium`,
  2026-11-17, density next to walls with `ContinuityDensity`; ported as `b8a4e7f`/`b689757`,
  2026-11-24) because with `false` the PST term in the momentum equation adds energy (TGV +10% at
  t = 1). With `false`, no run crashed: E1 gets that energy gain back (L2 3.79 / 5.60%, energy +7.1 /
  +9.5% at t = 1, n = 40 / 80), the E2 box at the third level a larger error (net +0.33 against
  +0.05). With `true`, the shift of every particle in every call adds its own error (E1 density
  pattern, E2 per-call error near walls). E1 recommends θ = 1, 20 iterations, E2 θ = 0.5,
  100 iterations. E3 has flow through the transition like the
  E2 box, where θ = 1 with 20 iterations (the E3 setting, chosen for speed: `shifting=fast` of the
  benchmarks) was 11-15% worse. Weigh this against its cost with the accuracy-against-speed order;
  the benchmarks measure the cost;
- `ee083ac` (average pressure over the pairs in support, only on `refinement/benchmark` so far);
- the load balancing (`0d0d1cc`), already on `refinement/benchmark` and `main`.

**Pre-freeze to-do list (2026-12-01, state 17:15).** Decided (user): shifting setting I (F
dropped from the runs; 2026-12-02: F is presented in the thesis as a valid alternative with its own
caveats, not run in E3's studies); both E2 series in the thesis (refined at the walls and the box);
θ = 0.5 with 100 iterations (the package defaults) in E1 and E2, θ = 1 with 20 in E3 (2026-12-02,
item 6); the cell capacity covers a full split, factor 4 -> 7 (2026-12-02, item 11);
`conserve_momentum` on in E1 only, off in E2 and E3 (default off), the remaining drift reported
as a limitation; `split_velocity_gradient` on; load balancing in the frozen code, not on
`refinement/main` (`996fff6` removed there, never pushed); `ee083ac` out (reverted, item 4).
Commits here: `77ad198` (`ace7011`, gradient), `d529379` (`0d0d1cc`, load balancing; conflict: no
`search_radius` keyword here), `04887cf` + revert `d0a92c9` (`ee083ac`), `a9a93d9` (`7f80207`,
`conserve_momentum`). Checks from `refinement/debug-shift` (S1 drivers, scratch worktrees) or
`run.jl --profile=check` here. Numbers: I, n = 40 (E1) or box 0.01 / 0.005 (E2), one run each
unless seeds are given.
1. **Done.** Unit tests of this branch (before the revert and the `conserve_momentum` port) against
   its base `25c7823`, local PointNeighbors `4842a89`: the same 11 failures in both (TLSPH rotation,
   surface normals, signed distance of the point cloud), so older than the ports; 37 more passes
   (the new tests). `conserve_momentum`'s port: refinement shifting tests 109/109.
2. **Done.** E1 `run.jl` (uncommitted): the thesis-plan rewrite `0fe492b` of `refinement/debug-tgv`
   with I, the gradient (`--gradient=off`: prefix `nograd_`) and a profile `check` (n = 40). With
   the same output interval it reproduces S1's driver bit for bit (base `src`, gradient off); the
   output interval alone (0.025 against 0.05) changes L2 at t = 1 by 0.03 pp and the box by 0.09
   pp (tstops), which is the noise of one run. The uniform run reproduces the old E1 run bit for
   bit.
3. **Momentum drift with I (decided: limitation).** All refined S1 TGV runs removed the drift by
   hand (`drift=all` of `drift_test.jl`), so S1's E1 numbers hide it; S1's choice of I stands (same
   treatment for all settings). Without it, L2 / box at t = 1: 1.068 / 1.361% (removed by hand
   0.749 / 0.809%, uniform 1.184 / 0.970%), mean velocity at the end 0.39% of the rms velocity.
   `conserve_momentum`: 0.950 / 1.187%, 0.29%. It is a global correction (subtracts the net
   momentum of Eq. 37 evenly from all particles), not a local fix; a conservative form of Eq. 37
   would be the fix of the cause. The rest of the drift is the average pressure term of EDAC.
4. **Done: `ee083ac` reverted.** E1: no effect beyond the noise (1.041 / 1.268 without, 1.058 /
   1.215% with). E2 box, S1 driver, seeds 0-2: 0.2104% (spread 0.003) without, 0.2318% (spread
   0.041) with. Gradient in E1: box 1.215 -> 1.067% (a bit above the noise). TODO on
   `refinement/benchmark` (user): revert it there too (note in `benchmarks/PLAN.md`, `a8c863c` of
   the benchmarks repository).
5. **Done.** E2 `run.jl` (uncommitted): both series, I, the gradient, uniform runs with the default
   PST, the box series from `variants.jl` (`coarsebc=true`), `x_profile.csv` per run (with v_x-only
   column); the example has its own variable for the PST (`trixi_include` replaces every keyword
   `shifting_technique`); `postprocess.jl --case=box`. Deterministic (repeat bit for bit). Box
   0.01 / 0.005: S1 driver 0.2118%, `run.jl` on S1's `src` 0.2182% (v_x only, pooled; +3%, time
   stepping), on this branch with `ee083ac` 0.2289%. `v_l2` (with v_y, per sample) is about 0.008 pp
   above the v_x-only measure.
6. **Decided (user, 2026-12-02): E3 uses θ = 1 with 20 iterations; E1 and E2 keep 0.5 / 100.**
   E3 result (`refinement/debug-shift` at `f060eff`: `dev/debug_shift/README.md`, "Is θ = 0.5 with 100
   iterations worth its cost in E3?"; log `SHIFT_AMOUNT.md` 2026-12-02 12:40): at D20, ratio 2,
   I100 is not more accurate than I (Cd / Cl amplitude / St +3.9 / +4.0 / −0.9 % against +3.6 /
   +2.4 / −0.8 %) and costs 22 % more wall time; one run each. The measurement:
   θ / iterations. E2 box, I, θ = 1 with 20 against 0.5 with 100 (S1): at 0.01 0.2282% (seeds
   0.2317 / 0.2283 / 0.2246) against 0.2104%, +8.5%, no faster (wall 893-944 against 922-1071 s);
   at 0.005 running (seeds 0, 1). Decided for E1 and E2: 0.5 / 100. E3: cost and accuracy of 0.5 /
   100 against 1 / 20 measured with refined D20 to t = 20 (`~/e3_shift/theta`, I and I100
   concurrently, running since about 17:05, about 5 h); then the user decides.
7. **Decided (user, 2026-12-01): E2 measure unchanged.** The velocity L2 over 0.2 < x < 0.8 stays
   the main number, plus one sentence in the thesis text that the refined runs' excess error builds
   up along the channel. Reason: the growth along x in uniform runs is weak compressibility
   (correction of the interface study, `INTERFACE.md` 16:30) and is in all runs alike; the faster
   growth of the refined runs (long box 2.7 times, fine walls about 6 times, cause open) is part of
   the error the refinement adds, which the L2 measures; all runs share the channel and the region,
   so the comparison is fair. `x_profile.csv` is written anyway; no figure planned.
8. **Done: E3 crash of F.** F builds up light particles (below half the fine mass) and lets them
   cluster: 1602 at the crash, 155 in one cell; I 78 and psteq 157 at t = 20, worst cell 52 in both.
   No sign for I at D20 (`refinement/debug-shift` `SHIFT_AMOUNT.md`, 2026-12-01 16:45). Proposed: log
   the number of light particles in the E3 metrics, for the longer and finer runs.
   F's runs: the original transfer run crashed at t ≈ 17.97 (its numbers up to t = 17.9 are in
   `SHIFT_AMOUNT.md`, 2026-12-01 11:45); the diagnostic rerun (`~/e3_shift/debugF`) reproduced the
   crash bit for bit and ended at 16:45 (exit code 1 in `logs/launcher.log`). F is dropped, so it was
   not run again; no F run is going.
   **Corrected 2026-12-02** (`refinement/debug-shift` at `f060eff`: `SHIFT_AMOUNT.md`, "Correction
   of 16:45"; `f_crash_check.py`): the
   crash is a burst, not a build-up. One refinement call split 22 of a cell's 27 particles into 7
   each, 155 particles against a capacity of about 152. I and psteq carry the same worst case at
   t = 20. Fix: item 11.
9. **Done: E1 check with the final settings** (θ 0.5 / 100, `conserve_momentum`, gradient;
   `run.jl --profile=check`, refined n = 40, run `20261201-173852`, folder `cap4_refined_n40_80`):
   at t = 1 v_l2 1.005 % (box 1.275 %), p_l2 11.2 % (box 8.1 %); uniform n = 40 1.184 %
   (0.970 %), 23.4 % (18.8 %). Two A/B copies ran at the same time (untracked folders
   `e1_tgv_ab_*`, same `src`, one run each), evaluated only on 2026-12-03:
   `conserve_momentum=false` 1.104 % (1.309 %), p 10.3 % (6.8 %); θ = 1 / 20 with
   `conserve_momentum` 0.919 % (1.094 %), p 13.9 % (9.0 %), wall 1022 against 1052 s. So in E1,
   θ = 1 / 20 is lower in velocity (box −0.18 pp, above the noise of about 0.05 pp of item 4) and
   higher in pressure (box +0.8 pp): a mixed result, not a reason by itself to reopen item 6
   ("explain, don't tune"). Both `run.jl` committed 2026-12-03. Then freeze and the final E1/E2
   runs (from the export of item 10).
10. **Reproduction repository (decided by the user, 2026-12-02).** What other people get to
    reproduce the main results: a new public repository, not a branch of the public fork,
    generated from the frozen commit. **The export comes before the thesis runs**, because
    they run from the exported files (`REPRODUCIBILITY.md` rule 4), so the code that ran and the
    published code can't differ. To-dos:
    - **Done for F1 (2026-12-03): `experiments/export_reproduction.sh <commit> <folder>`**:
      a fresh git repository with one commit (the message names the source commits; also in
      `EXPORT.toml`), explicit path list (package code, `examples/`, `experiments/common/`, the
      E1/E2 drivers), the run environment with the PointNeighbors path changed to the copy
      (`project_hash` updated, nothing else changes), a short README. Runs from the export
      record its commit, clean. F1 = `6294d22`, exported as `b3a6a13` to
      `~/refinement/investigations/e12_final/code`. For F2: add the E3 drivers and the
      benchmark scripts, `PROVENANCE.md` and the small tier 1 results;
    - export script (internal, on this branch), with an explicit list of included paths: the
      TrixiParticles source at the frozen commit (including the refinement code that doesn't go
      upstream), the refinement examples, `experiments/common/`, `run.jl` and `postprocess.jl`
      of E1-E3, the benchmark scripts behind the numbers of the performance chapter (user,
      2026-12-02), the run environment (`Project.toml`, `Manifest.toml`), `PROVENANCE.md`, the
      small results of the tier 1 runs, a README on how to reproduce. Left out: `dev/`, plans,
      logs, reports, `transition/`, `AGENTS.md`, the development history;
    - fresh history: one commit per release (a tag for the thesis version); the commit message
      names the internal commit it was exported from;
    - PointNeighbors `4842a89` is only on upstream's `ef/tree-parallel`: **decided (user,
      2026-12-03): a copy** in the export;
    - large data (the E3 reference) to Zenodo, linked from the README;
    - check: clone the published repository into an empty folder, run `--profile=check`,
      compare the numbers;
    - LATER (user): the run records contain absolute paths, the host name and the username;
      decide whether the export removes them;
    - name and host of the repository: open.
11. **Cell capacity for a full split (decided by the user, 2026-12-02; to implement here).**
    `REFINEMENT_POINTS_PER_CELL_FACTOR` 4 -> 7 (`src/refinement/refinement.jl:148`), for every
    setting: 7 is the number of particles a 2D hexagonal split makes. At E3's ratio 2 a fluid cell
    then holds about 265 particles instead of 152. To-dos:
    - **Done: check run `~/e3_shift/capF`** (F, E3 D20 ratio 2, factor 7): reached t = 20 at
      17:53 (exit code 0); identical to the original F on all 1798 metrics rows up to t = 17.97;
      against D80 over t in [10, 20]: Cd +3.8 %, Cl amplitude +5.2 %, St −0.6 % (I: +3.6 / +2.4 /
      −0.8 %); no clustering at t = 20 (as I: 78 light particles, at most 51 in a 0.03 × 0.03
      cell); peak memory 1460 MB (I: 1517 MB). One run each. Source: `refinement/debug-shift`,
      `dev/debug_shift/README.md` "Does F run through with the cell capacity factor 7?", `LOG.md`
      2026-12-02 17:58, run `runs/e3_capF_refined_D20_ratio2_vorticity_rings_shiftF`
      (uncommitted at 17:58; pin the commit once committed);
    - constant changed here (2026-12-02 17:43, uncommitted), docstring and
      `test/refinement/cell_capacity.jl` with it (15/15 pass, run in the `run/` environment);
    - **Done: bit for bit unchanged** (`--profile=check`, factor 4 against 7; metrics without
      wall time and memory, `summary.json`, every other output CSV): E1 refined n = 40
      `20261201-173852` (factor 4, `cap4_refined_n40_80`) against `20261202-174345`
      (`refined_n40_80`), 49 rows; E2 box 0.01 / 0.005 `20261202-173609` (factor 4,
      `cap4_box_max0.01_min0.005`) against `20261202-174740` (`box_max0.01_min0.005`), 301 rows.
      Same `src` otherwise (`a9a93d9` = `7d9eadb`), same `run.jl`. The E2 run with factor 4 is
      also E2's check with the final settings (item 9);
    - **Done: committed** as `febfd14` (2026-12-03);
    - a correctness fix, so it also goes to `refinement/benchmark`
      (`src/refinement/refinement.jl:137` there): postponed by the user (2026-12-03);
    - E3 runs started before the change still have factor 4: runs past t ≈ 18, or at finer
      resolutions, can hit the same crash.

## 6. Reproducibility

See `~/shared-rules/REPRODUCIBILITY.md` (agreed 2026-11-28, shared by all workspaces since
2026-12-02): tiers (thesis numbers, evidence for a decision,
exploration), one layout on all branches, run records written automatically by
`common/provenance.jl` (the harness does it for every run), short reports with one section per
decision, `PROVENANCE.md` for the thesis numbers. The old scratchpads are copied to
`~/archive/legacy-scratch/`.

## 7. Open points

1. (decided 2026-11-28, see section 2)
2. The refinement shifting setting of the thesis runs: at the freeze (section 5).
3. Integration of the debug branches (section 3).
4. E1 and E2 in the thesis: the time boxes are closed (2026-11-29; final reports `transition/FINDINGS_E1.md`
   03:32, `FINDINGS_E2.md` 01:41/01:42, summary in `transition/HYPOTHESES.md`). Both: no bug, an
   operator error on the arrangement the converged psteq refinement shift leaves. To decide: how they go
   into the thesis (limitation), and whether to test the common remedy (a local or density-targeted
   refinement shift, a `src` change). Follow-up started 2026-11-29: S1, nudging the regular calls as in
   the code of Haftu et al. with a converged startup (`startup_shifting_technique`), on branch
   `refinement/debug-shift` (worktree `~/debug-shift`), plan and log in
   `dev/debug_shift/SHIFT_AMOUNT.md` there. Result (2026-11-30): the nudge doesn't help; the error
   comes from the `pst_equilibrium` operator and is gone with Eq. 15 in the refinement shift (section
   5, "The shifting operators"). The PST operator is being decided there.
5. E3: `run.jl` on `refinement/debug-vortex-street` has the decided runs (`bded861`), with
   `--level`, `--update`, the cell capacity per ratio and `--profile=estimate` for the timing.
   Still to do: the estimates with the threads of the planned runs, after the reference;
   `postprocess.jl` (reference loader, net error, reference uncertainty, study B, criteria, time
   windows), handed to the session in `~/debug-vortex-street` on 2026-11-28.
6. (decided 2026-11-28, see section 6)
7. Interface robustness (started 2026-11-30): does the refinement work when the fluid, the walls and
   the open boundaries have different spacings? The examples and Haftu et al. give the boundaries
   `min_spacing`; the intended use is coarse walls and open boundaries, the spatial criterion at the
   interface and a solution criterion where needed (E3 already does this). Tests the current
   capabilities; only serious, easy limitations are fixed. Case: the E2 box with setting I,
   about 14 variants with predictions (e.g. a boundary spacing above `max_spacing` is expected to fail
   silently). Branch `refinement/interface-robustness` (worktree `~/interface`), plan and log in
   `dev/interface/INTERFACE.md`. Runs possibly on the user's laptop while the server is booked.
8. What `conserve_momentum` is (2026-12-01, for the thesis text; used in E1 only). It fixes the
   symptom, not the cause. Physical part: in a periodic box without forces the total momentum must
   not change, and the option enforces this constraint. Symptom part: the error is created locally;
   near the transition the velocity correction of Eq. 37 (v + ∇v · δx after the refinement shift)
   is biased in one direction, since its pair terms `V_b (v_b - v_a) ∇W_ab ⋅ δr_a` are not
   antisymmetric. The option measures the net momentum of the correction and subtracts it evenly
   from every particle of the system: the particles near the transition keep their biased
   correction, all others get an equal and opposite nudge they shouldn't get, and only the global
   sum is right. With inflow, outflow or moving walls the total momentum isn't constant, so it is
   wrong there (off in E2 and E3). Thesis wording: "a global correction that removes the net
   momentum of Eq. 37 in the periodic case". Future work (fix of the cause): a conservative form of
   Eq. 37, e.g. an antisymmetric pair form in which whatever one particle gains its neighbor loses,
   as in the momentum equation; a new formulation that needs its own consistency check, not before
   the freeze. The remaining drift (the average pressure term of EDAC, also not antisymmetric) is
   reported as a limitation of E1.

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
| 2026-11-28 | E3 update strategy: `ParallelUpdate()` for the long runs (D/Δx_min ≥ 40), `SerialUpdate()` otherwise (`bded861`) | timing of the reference (5.31 against 2.29 s/step, message of the `debug-vortex-street` session; `~/e3_reference/README.md`) |
| 2026-11-28 | E3 `postprocess.jl` done by the session in `~/debug-vortex-street` | choice |
| 2026-11-30 | refinement shifting `pst_equilibrium=false` (Eq. 15 of Haftu et al.), converged; PST without momentum term; replaces `pst_equilibrium=true` of 2026-11-24. PST operator open (section 5) | `refinement/debug-shift`: `dev/debug_shift/SHIFT_AMOUNT.md`, entries 2026-11-29 14:20 (nudge refuted) to 2026-11-30 04:00 (E2 three levels) |
| 2026-11-30 | interface robustness study on `refinement/interface-robustness`, based on `refinement/debug-shift` (`ac1140a`, its E2 driver with the box and the shift options) | choice; `dev/interface/INTERFACE.md` there |
| 2026-11-30 | interface study measures: robustness pass/fail and accuracy relative to the E2 box with coarse boundaries; not "between uniform coarse and fine" (too strict: the box is already 1.4-1.8 times uniform coarse; no uniform run has mixed spacings) | choice; `INTERFACE.md`, "Measures" |
| 2026-11-30 | interface study with shift setting I (I or F ×3 both acceptable) | choice |
| 2026-11-30 | a check that throws only for setups that fail silently today is a bug fix, not an opt-in option (exception to section 2, "Code changes"); with a test, also on `refinement/benchmark` | choice |
| 2026-12-01 | PST operator: I and F ×1 kept for now (section 5); F ×3, I′ and the Haftu-like strong PST with the nudge dropped; S1 closed. Ported here as `27aaa3e`, `88524dc`, `2005c0f` (opt-in, default unchanged bit for bit), not to `refinement/benchmark` | `refinement/debug-shift`: `dev/debug_shift/README.md` (report, run IDs), `f479d40` (run records, E3 runs psteq/I/F); E3's F crash under diagnosis (`~/e3_shift/debugF`) |
| 2026-12-01 | pre-freeze: setting I only (F dropped), both E2 series in the thesis, `ee083ac` + `split_velocity_gradient` + load balancing ported here (`04887cf`, `77ad198`, `d529379`); load balancing not for `refinement/main` | user; to-do list in section 5 |
| 2026-12-01 | `ee083ac` out (reverted, `d0a92c9`); to be reverted on `refinement/benchmark` too (user) | E2 box seeds 0-2: +10%, spread 13 times larger; E1 no effect; section 5, item 4 |
| 2026-12-01 | `conserve_momentum` (`a9a93d9`) on in E1 only, off in E2/E3; remaining drift reported as a limitation | user; section 5, item 3 |
| 2026-12-01 | θ = 0.5, 100 iterations in E1 and E2 (most accurate result); E3 after its cost measurement | user; E2 box at 0.01: θ = 1 with 20 is 8.5% worse; section 5, item 6 |
| 2026-12-01 | E2 measure: L2 over 0.2 < x < 0.8 unchanged, the build-up along x as a caveat in the text, no figure | user; section 5, item 7 |
| 2026-12-02 | Records (plans, logs, reports, run records) are committed on the development branches but never pushed to a public remote; `refinement/main` gets package code only, by cherry-pick | user, choice; `~/shared-rules/AGENTS.md`, "Git" |
| 2026-12-02 | Reproduction repository: new public repo exported from the frozen commit, thesis runs from the export, benchmark scripts of the performance chapter included | user, choice; section 5, item 10 |
| 2026-12-02 | E3 uses θ = 1 with 20 iterations; E1 and E2 keep θ = 0.5 with 100 (closes section 5, item 6) | user; `refinement/debug-shift` at `f060eff`: `dev/debug_shift/README.md` "Is θ = 0.5 with 100 iterations worth its cost in E3?", log `SHIFT_AMOUNT.md` 2026-12-02 12:40. E3 D20 ratio 2: I100 is not more accurate (Cd / Cl amplitude / St +3.9 / +4.0 / −0.9 % against +3.6 / +2.4 / −0.8 %) and costs 22 % more wall time; one run each |
| 2026-12-02 | E3 runs use setting I. F is presented in the thesis as a valid alternative with its own caveats, not run in E3's studies (refines "F dropped" of 2026-12-01) | user; `refinement/debug-shift` at `f060eff`: `dev/debug_shift/README.md` "Transfer to E3" (justification and caveats) |
| 2026-12-02 | Cell capacity covers a full split: `REFINEMENT_POINTS_PER_CELL_FACTOR` 4 -> 7 (`src/refinement/refinement.jl:148`), for every setting | user; `refinement/debug-shift` at `f060eff`: log `SHIFT_AMOUNT.md` 2026-12-02 (correction of 16:45), `f_crash_check.py`. F's E3 crash at t ≈ 17.97 was one call splitting 22 of a cell's 27 particles into 7 each (155 particles against a capacity of about 152); I and psteq carry the same worst case at t = 20. Check run `~/e3_shift/capF` (factor 7) reached t = 20, identical before the crash point; section 5, item 11 |
| 2026-12-03 | Two frozen commits: F1 for E1 and E2 now, F2 later for E3 and benchmark stage 2; F2 is valid for the thesis only if E1's and E2's `--profile=check` reproduce on it (bit for bit, or within the noise where rounding changes) | user, choice (so that the final E1/E2 runs don't wait for E3's `src` needs); section 5 |
| 2026-12-03 | PointNeighbors `4842a89` goes into the export and the run folders as a copy (`git archive`), not as a tagged upstream commit | user, choice; section 5, item 10 |

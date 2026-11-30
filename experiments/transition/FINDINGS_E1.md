# Findings of the E1 session (Taylor-Green vortex)

Session: `debug-tgv-a8`, worktree `~/debug-tgv`, branch `refinement/debug-tgv`. Started 2026-11-28.
Continued from 2026-11-28 22:40 by session `debug-tgv-a2` (same worktree and branch).
Entries are added at the end; older entries are corrected by a new entry, not rewritten.

Measure: velocity L2 of `dev/debug_tgv/drift_test.jl` (particle error against the exact solution,
mass weighted, global or in the refined box, in percent of the exact velocity norm), at t = 1.
"Net" is E_refined − E_uniform,coarse (global, percentage points) with the uniform run at the outside
spacing from the same script (`u20`: 6.33%, `u30`: 2.39%). "Rate" is (L2(1) − L2(0.25)) / 0.75, in %
per unit time. dE is E/E_exact − 1 at t = 1. All runs: 4 threads (8 for the check), `SerialUpdate()`,
seed `Xoshiro(1)` (the fixed lattice perturbation; the runs are deterministic), environment `run/`
with local PointNeighbors `4842a89`, E1 setting (θ = 1, 20 iterations, `pst_equilibrium`).

## 2026-11-28 18:21: Do the run records and the cherry-pick of `ace7011` change the results?
Setup: 20261128-180112_r30_all_check; commit `cf98198` (= `e51953d` + E1 rewrite `0fe492b` +
framework `8a35f16` + `ace7011` as `cf98198`) + uncommitted `drift_test.jl` (patch in the record);
`drift_test.jl name=r30_all_check n=30 refined=true drift=all`, 8 threads.
Result: `metrics.csv` is identical in all 25 rows and all columns to the coordinator's repeat
`results/drift_test/r30_all_rep` (L2 1.728 / box 1.867%).
Conclusion: the run record and `split_velocity_gradient=false` change nothing, bit for bit
(measured). Note: the old logs `r20_all` (2.46%) and `r30_all` (1.70%) don't reproduce
(new: 2.70%, 1.73%), while `r20_none` reproduces exactly (4.795 / 4.697%). Probably the change of the
callback order of the reset in the script (README), not checked. Only the new runs are used below.
Relevant to E2: none

## 2026-11-28 18:21: Does the copied child velocity (H2) cause the growth in E1?
Setup: 20261128-180732_r20_none, 20261128-180732_r20_all, 20261128-181130_r30_none,
20261128-180112_r30_all_check (copied velocity); 20261128-180318_r20_none_sg,
20261128-180318_r20_all_sg, 20261128-180732_r30_none_sg, 20261128-180732_r30_all_sg (`splitgrad=true`,
i.e. `ParticleRefinement(split_velocity_gradient=true)`); uniform 20261128-181140_u20,
20261128-181223_u30. Commit `cf98198` + uncommitted `drift_test.jl` (patch in the records);
`drift_test.jl n=<n> refined=true drift=none|all [splitgrad=true]`.
Result (L2 global / box at t = 1, rate, net, dE):

| Run | copied velocity | gradient |
|---|---|---|
| n = 20, drift kept | 4.80 / 4.70%, rate 4.03, net −1.54, dE −3.09% | 4.39 / 3.76%, rate 3.76, net −1.94, dE −2.28% |
| n = 20, drift removed | 2.70 / 2.00%, rate 1.34, net −3.63, dE −3.76% | 2.11 / 1.96%, rate 0.91, net −4.22, dE −2.34% |
| n = 30, drift kept | 2.69 / 2.59%, rate 2.23, net +0.30, dE −1.67% | 2.58 / 2.56%, rate 2.10, net +0.19, dE −1.18% |
| n = 30, drift removed | 1.73 / 1.87%, rate 1.04, net −0.66, dE −1.65% | 1.57 / 1.60%, rate 0.89, net −0.82, dE −1.26% |

Energy: copying the velocity conserves momentum and kinetic energy of the split particle, but it
drops the kinetic energy of the velocity variation within it (about m |(∇v) δ|² per split), so each
split dissipates. The gradient reduces the energy loss by 1.4 points (n = 20) and 0.4 points (n = 30),
in line with the smaller error.
Conclusion: the copied velocity is a part of the error in E1, smaller than in E2: with the drift
removed, the growth rate drops by 32% (n = 20) and 14% (n = 30), and the error at t = 1 by 0.6 and 0.16
points. The growth stays (0.9%/t at both resolutions), and the remaining rate hardly changes between
n = 20 and 30 (0.91 → 0.89), so the non-converging part is not the copied velocity (measured).
E1 doesn't need the gradient to stay under the stop rule at n = 30, but it helps a little
everywhere and doesn't hurt.
Relevant to E2: the gradient is a smaller part in the Taylor-Green vortex (14-32% of the growth
rate with the drift removed) than in E2 (about half of the box excess); what remains grows at a
rate that doesn't converge between n = 20 and 30.

## 2026-11-28 18:21: Does the refinement shifting without splits (H5, ratio 1) add error in E1?
Setup: 20261128-181332_r20_ratio1, 20261128-181442_r30_ratio1 (drift kept),
20261128-181627_r20_ratio1_all, 20261128-181738_r30_ratio1_all (drift removed); uniform as above.
Commit `cf98198` + uncommitted `drift_test.jl`; `drift_test.jl n=<n> refined=true ratio=1
drift=none|all` (refinement on with `min_spacing = max_spacing = 1/n`: nothing is split or
merged, the refinement shifting moves all particles every 10 steps; time step as uniform).
Result: L2 global / box at t = 1, rate, dE:
n = 20: 1.95 / 1.97%, rate 1.06, dE +3.46% (uniform 6.33%, rate 1.03, dE −9.34%);
n = 30: 0.99 / 1.00%, rate 0.50, dE +1.61% (uniform 2.39%, rate 0.06, dE −3.51%).
With the drift removed the same (1.97%, 1.04%): no drift without a transition.
Conclusion: in E1 the refinement shifting alone lowers the error well below uniform (net −4.4 and
−1.4 points), since most of the uniform error comes from the disordered lattice (5.6% already at
t = 0.25), which the shifting keeps ordered. It adds a growing part with an energy gain, but this
converges at about second order (rate 1.06 → 0.50, dE 3.46 → 1.61% for n 20 → 30). So the refinement
shifting without splits is not the non-converging part of the growth (measured). Opposite to E2
(ratio 1 worse than uniform), because the uniform reference is limited by different errors.
Relevant to E2: in E1, ratio 1 is far better than uniform (1.95 vs 6.33% at n = 20), with an energy
gain of +3.5% / +1.6% that converges at second order; the H5 effect doesn't carry over.

## 2026-11-28 19:10: Does the error that the split and the refinement shift inject cause the growth (H1)?
Setup: 20261128-184739_r20_all_ev, 20261128-184809_r30_all_ev, 20261128-182419_r40_all_ev (copied
velocity), 20261128-184903_r20_all_sg_ev, 20261128-184916_r30_all_sg_ev,
20261128-182419_r40_all_sg_ev (gradient), 20261128-185220_r20_or_split, 20261128-185359_r30_or_split,
20261128-182419_r40_or_split, 20261128-185611_r20_or_shift, 20261128-185836_r30_or_shift,
20261128-190001_r20_or_both, 20261128-190002_r30_or_both, 20261128-182419_r40_or_both; uniform
20261128-184739_u40. Commit `082f9ed` (some runs from the uncommitted oracle version before it,
patch in the records); `drift_test.jl n=<n> refined=true drift=all events=true [splitgrad=true]
[oracle=split|shift|split,shift]`, `jobs_crossing.txt`.
Oracle: right after the split, the new particles get v + v_e(x_new) − v_e(x_parent) and the same
for p (instead of copying v, p); right after the refinement shift, every particle gets
v + v_e(x_new) − v_e(x_old) and the same for p (instead of Eq. 37). The error a particle had before
the event stays; only the error of the event is removed. Merging needs no oracle: center of mass and
mass-weighted v, p are exact for a linear field. `events=true` doesn't change the run (identical L2
in all printed digits to the runs without it).
Result: drift removed, L2 at t = 0.25 → 1, rate in %/t:

| n | copied | gradient | oracle split | oracle shift | oracle both | uniform |
|---|---|---|---|---|---|---|
| 20 | 1.69 → 2.70, 1.34 | 1.42 → 2.11, 0.91 | 1.51 → 2.80, 1.72 | 1.63 → 2.13, 0.66 | 1.45 → 2.23, 1.03 | 6.33 |
| 30 | 0.95 → 1.73, 1.04 | 0.91 → 1.57, 0.89 | 0.89 → 1.70, 1.08 | 1.03 → 1.76, 0.97 | 0.97 → 1.69, 0.96 | 2.39 |
| 40 | 0.73 → 1.16, 0.57 | 0.68 → 1.10, 0.56 | 0.71 → 1.17, 0.61 | – | 0.68 → 1.14, 0.61 | 1.18 (net −0.02) |

The injected errors themselves converge at first order: rms velocity / pressure error of a new
particle against the oracle (copied) 14.5 / 7.8% (n = 20), 10.1 / 5.3% (30), 7.6 / 4.1% (40) of the rms
values; Eq. 37 against the exact correction 0.04% / 0.12% (n = 40). The split mass per unit time
doesn't converge: new particles with 1.62 / 1.31 / 1.32 times the fluid mass per unit time
(n = 20 / 30 / 40), about 10 times the inflow into the box (0.135 per unit time, mean over [0, 1]):
particles in the transition are split and merged many times (churn).
Conclusion: at n = 30 and 40, removing the error of the split and of the refinement shift changes
the growth by less than 10% (n = 20: −23% with both oracles, the single oracles go in opposite
directions, so errors cancel there). The growth is not caused by the velocity or pressure that the
events give the particles (measured). It builds up in the time steps (the phase attribution gave 70%
there), so it comes from the arrangement that the events leave (positions, masses, smoothing
lengths) or from the time steps in the transition in general. Next: term attribution of the time
steps, churn (`max_mass_factor`), n = 80.
Also: the growth rate with the drift removed is 1.34 / 1.04 / 0.57 %/t (copied) and
0.91 / 0.89 / 0.56 (gradient) at n = 20 / 30 / 40, so between 30 and 40 it does decrease (order
about 2 copied, 1.6 gradient), unlike between 20 and 30. n = 80 with the drift removed is running;
the sweep's 0.67%/t at n = 80 includes the drift.
Relevant to E2: an exact split (exact gradient of v and p) and an exact Eq. 37 correction don't
change the growth in E1 at n = 30 and 40; the split mass per unit time is about 10 times the inflow
and doesn't depend on the resolution.

## 2026-11-28 21:04: Does the growth converge with the drift removed (n = 80)?
Setup: 20261128-190608_r80_all (copied velocity), 20261128-193606_r80_all_sg (`splitgrad=true`),
both `drift_test.jl n=80 refined=true drift=all events=true`, 8 threads, commit `082f9ed` +
uncommitted `drift_test.jl` (patch in the records; the diagnostics added since don't run with these
options); `jobs_mechanism.txt` / `jobs_mechanism3.txt`. Lower levels from the entries 18:21 and 19:10.
Uniform n = 80: 0.35% from the E1 sweep (`experiments/e1_tgv/results/full/uniform_n80`,
**reconstructed**; at n = 20 / 30 / 40 the sweep's uniform runs agree with `drift_test.jl` within
0.1 points); `u80` from `drift_test.jl` is queued.
Result: drift removed, L2 global at t = 0.25 / 0.5 / 0.75 / 1 and rate over [0.25, 1]:
n = 80 copied 0.365 / 0.530 / 0.715 / 0.903%, rate 0.72%/t, dE +0.14%;
n = 80 gradient 0.352 / … / 0.840%, rate 0.65%/t, dE +0.15%.
Rates over all levels (copied / gradient), n = 20, 30, 40, 80: 1.34 / 0.91, 1.04 / 0.89,
0.57 / 0.56, 0.72 / 0.65 %/t. Net against uniform at t = 1: n = 40 −0.02, n = 80 +0.55 points
(2.6 times uniform), growing linearly.
Split mass per unit time 1.09 at n = 80 (1.3-1.6 at the lower levels); injected rms errors of a new
particle 3.8% (v, copied) / 2.2% (p), first order as before.
Conclusion: the growth rate doesn't converge from n = 40 to 80 (0.57 → 0.72 copied), so the refined
error in E1 is not consistent: with every crossing of the transition, the error grows by an amount
that doesn't shrink with the resolution (measured, one run per level, the runs are deterministic;
n = 60 queued to check that n = 40 is not an outlier). The drift is not part of this (removed), nor
the copied velocity (gradient: same rate). At n = 80 the energy error is positive (+0.15%), so the
error is not extra dissipation; it is a change of the shape or phase of the flow.
Relevant to E2: in E1 the growth rate with the drift removed doesn't converge (0.57 → 0.72%/t from
n = 40 to 80, with and without the gradient), so a crossing of the transition adds an error that
doesn't shrink with the resolution.

## 2026-11-28 22:42: Does the churn at the transition (split mass ~10 times the inflow) cause the growth?
Setup: 20261128-220933_r20_maxmass12, 20261128-221314_r20_maxmass15, 20261128-220953_r30_maxmass12,
20261128-221636_r30_maxmass15 against 20261128-184739_r20_all_ev, 20261128-184809_r30_all_ev
(default `max_mass_factor=1.05`); commit `082f9ed` + uncommitted `drift_test.jl` (patch in the
records); `drift_test.jl n=<n> refined=true drift=all events=true maxmass=1.2|1.5`, 4 threads,
`jobs_mechanism6.txt`. Uniform u20 6.33%, u30 2.39% as before.
Result (drift removed; L2 global at t = 0.25 → 1, rate %/t, net at t = 1, dE, split mass per unit time):

| n | maxmass 1.05 (default) | 1.2 | 1.5 |
|---|---|---|---|
| 20 | 1.69 → 2.70, 1.34, net −3.63, dE −3.76%, 1.62 | 1.83 → 2.66, 1.11, −3.67, −3.22%, 1.23 | 1.89 → 2.84, 1.27, −3.49, −3.60%, 1.11 |
| 30 | 0.95 → 1.73, 1.04, net −0.66, dE −1.65%, 1.31 | 1.10 → 1.88, 1.03, −0.51, −1.74%, 1.36 | 1.11 → 1.95, 1.12, −0.44, −1.59%, 1.24 |

`max_mass_factor` is not a clean churn knob: it raises the split threshold and also the mass limit
of the merge before splitting (`merging.jl:47`), so it lets heavier particles stay and merges more.
At n = 30 it hardly changes the split mass (+4% / −5%).
Conclusion: at n = 20, where the split mass drops by 24% / 31%, the rate drops by 17% / 5%, i.e. it
doesn't follow the split mass; at n = 30 the error gets worse by 0.15 / 0.22 points (noise 0.05)
with about the same split mass, probably from the larger mass ratio between neighbours. The amount
of split mass is not what sets the growth (refuted at n = 20; at n = 30 the option doesn't change the
churn, so no test there). Keep the default 1.05.
Relevant to E2: none

## 2026-11-28 22:43: Which term of the time steps builds up the growth (term attribution, H1)?
Setup: 20261128-203353_r20_terms_t, 20261128-205308_r30_terms_s, 20261128-205831_r40_terms_s,
20261128-210706_r30_aligned_terms_s (box along the separatrices [0.25, 0.75]², no crossing),
uniform 20261128-210324_u30_terms_s, 20261128-221656_u40_terms_s, 20261128-221918_u80_terms_s
(the `_t` runs at n = 30 give the same numbers as the `_s` runs; the earlier `r20_terms`,
`r30_terms`, `r30_aligned_terms` lack the transport term and are not used). Commit `082f9ed` +
uncommitted `drift_test.jl` (patch in the records); `drift_test.jl n=<n> refined=true|false
drift=all phases=true terms=true [box=...]`, 4 threads, `jobs_mechanism4.txt` / `6.txt`;
evaluated with `python3 dev/debug_tgv/compare_terms.py [--late] <run dirs>`.
Method (`drift_test.jl`, "Term attribution"): the rate of the error along the particle paths
is split into the SPH terms with the exact v, p minus their exact value ("op", operator error on the
current arrangement) and with the actual minus the exact v, p ("field"), plus the physical
stretching −(e·∇)v_e and the transport of the fit; these, and the refinement phases, are projected
on the solenoidal smooth error (modes |k| ≤ 2). The parts add up to the growth of its size within
0.015 (over [0, 1]) and 0.05 (over [0.25, 1]). The terms don't change the run (L2 identical to the
`_ev` runs and `u80` in all digits).
Result: growth of the solenoidal smooth error and its parts, % of rms per unit time, over
[0.25, 1] (in brackets over [0, 1]); "phases" = merge 1 + split + merge 2 + refinement shift:

| Run | growth | phases | pressure op | pressure field | viscosity | stretching | PST + transport + drift |
|---|---|---|---|---|---|---|---|
| r30 | +0.94 (+1.45) | +0.33 (+0.43) | **+0.80 (+0.92)** | +0.83 (+0.83) | −1.62 (−1.45) | +0.53 (+0.56) | +0.12 (+0.18) |
| r40 | +0.51 (+0.93) | +0.23 (+0.29) | **+0.58 (+0.74)** | +0.66 (+0.67) | −1.27 (−1.16) | +0.39 (+0.39) | −0.05 (+0.01) |
| r30 aligned | +0.30 (+0.90) | +0.88 (+1.24) | −0.07 (−0.21) | +1.17 (+1.30) | −1.92 (−1.76) | +0.14 (+0.15) | +0.10 (+0.19) |
| u30 | +1.04 (+1.83) | 0 | −1.98 (−1.97) | +4.82 (+5.25) | −2.58 (−2.53) | +0.30 (+0.36) | +0.50 (+0.72) |
| u40 | +0.29 (+0.81) | 0 | −1.00 (−1.11) | +2.21 (+2.55) | −1.39 (−1.32) | +0.19 (+0.22) | +0.29 (+0.48) |
| u80 | +0.12 (+0.23) | 0 | −0.18 (−0.28) | +0.50 (+0.61) | −0.30 (−0.29) | +0.08 (+0.07) | +0.04 (+0.13) |

r20 (only [0, 1]): growth +2.28, phases +2.91, pressure op +0.33, pressure field +1.75, viscosity
−2.98: at n = 20 the phases dominate (another regime).
Crossing minus aligned at n = 30, over [0.25, 1]: growth +0.64 = pressure op +0.87, stretching +0.39,
viscosity +0.29, pressure field −0.34, phases −0.55, rest +0.02.
Conclusion: with crossing, the growth in the time steps is carried by the operator error of the
pressure term with the exact pressure on the current arrangement (+0.80 of +0.94 %/t at n = 30,
+0.58 of +0.51 at n = 40). Without crossing it is about zero (−0.07), and in uniform runs it works
against the error (−1.98 / −1.00 / −0.18, second order). It is the largest part of the difference
between the crossing and the aligned box; the stretching amplifies the error that is there, and the
phases contribute *less* with crossing (measured, attribution, one run each, deterministic). That
this pressure operator error is the cause is a hypothesis: the arrangement that the crossing leaves
(mass and smoothing-length jumps of split and merged particles in `pressure_acceleration_variable_h`,
or the arrangement after the refinement shift) gives a pressure-gradient error that is coherent
with the smooth error. The static test at t = 0 (README) didn't show it, so the arrangement forms
during the run. From n = 30 to 40 the pressure op part drops at about first order (0.80 → 0.58),
which doesn't fit the non-converging L2 rate from n = 40 to 80; `r80_terms_s` (running) decides.
Bug or inherent: open.
Relevant to E2: in E1 the growth is carried by the pressure operator error (exact p) on the
arrangement that the crossing fluid leaves (+0.80 %/t at n = 30, −0.07 without crossing); E2's
pressure is linear, so this term is not expected there (E2 entry 21:05 agrees).

## 2026-11-28 22:44: Is n = 40 an outlier of the growth rate (n = 60), and does u80 confirm the sweep?
Setup: 20261128-213057_r60_all (`drift_test.jl name=r60_all n=60 refined=true drift=all
events=true`, 8 threads, `jobs_mechanism6.txt`), uniform 20261128-224146_u60 (`n=60
refined=false`, 4 threads, `jobs_mechanism7.txt`), 20261128-212535_u80 (`n=80 refined=false`, 4
threads); against 20261128-182419_r40_all_ev, 20261128-184739_u40, 20261128-190608_r80_all. Commit
`082f9ed` + uncommitted `drift_test.jl` (patch in the records). Copied velocity (no gradient).
Result: drift removed. L2 global at t = 0.25 / 0.5 / 0.75 / 1, rate over [0.25, 1], dE at t = 1:

| n | refined | rate | dE | uniform | net at t = 0.25 / 0.5 / 0.75 / 1 |
|---|---|---|---|---|---|
| 40 | 0.733 / – / – / 1.162% | 0.57 | −1.15% | 1.265 / – / – / 1.184% | −0.53 / – / – / −0.02 |
| 60 | 0.440 / 0.580 / 0.748 / 0.904% | 0.62 | −0.22% | 0.570 / 0.565 / 0.604 / 0.605% | −0.13 / +0.02 / +0.14 / +0.30 |
| 80 | 0.365 / 0.530 / 0.715 / 0.903% | 0.72 | +0.14% | 0.339 / 0.350 / 0.352 / 0.353% | +0.03 / +0.18 / +0.36 / +0.55 |

u80 at t = 1 is 0.353% (the reconstructed 0.35 of entry 21:04 holds; net at n = 80 +0.55 as given
there). Uniform order 1.7 (40 → 60) and 1.9 (60 → 80); flat in time. Refined: ratio to uniform at
t = 1 0.98 / 1.49 / 2.56. Injected rms error of a new particle 7.6 / 5.1 / 3.8% (v), split mass per
unit time 1.32 / 1.2 / 1.09, both as before.
Conclusion: n = 40 is not an outlier. The growth rate with the drift removed rises with the
resolution from n = 40 on (0.57 → 0.62 → 0.72 %/t), and the refined error at t = 1 stops converging
(0.904 → 0.903% from n = 60 to 80), while the error at t = 0.25 still converges (0.73 → 0.44 →
0.37%) and so does the energy error (−1.15 → −0.22 → +0.14%). The net error grows linearly in time
at every level, and its slope grows with the resolution (measured, one deterministic run per level).
Relevant to E2: in E1 the refined error at t = 1 is the same at n = 60 and 80 (0.904 / 0.903%,
uniform 0.605 / 0.353%): the transition error has a floor that doesn't shrink with the resolution.

## 2026-11-28 23:40: Does the pressure operator part converge at n = 80 (term attribution, H1)?
Setup: 20261128-210444_r80_terms_s (`drift_test.jl name=r80_terms_s n=80 refined=true drift=all
phases=true terms=true`, 8 threads, `jobs_mechanism6.txt`) with 20261128-205308_r30_terms_s,
20261128-205831_r40_terms_s, 20261128-221918_u80_terms_s from 22:43; commit `082f9ed` + uncommitted
`drift_test.jl` (patch in the records); `python3 dev/debug_tgv/compare_terms.py [--late] <run dirs>`.
L2 at t = 1 identical to `r80_all` (0.9028%) in all digits, so the terms don't change the run.
Result: growth of the solenoidal smooth error and its parts, % of rms per unit time, over
[0.25, 1] (in brackets over [0, 1]); parts as in 22:43, the sums close within 0.035:

| Run | growth | phases | pressure op | pressure field | viscosity | stretching | PST + transport + drift |
|---|---|---|---|---|---|---|---|
| r30 | +0.94 (+1.45) | +0.33 (+0.43) | +0.80 (+0.92) | +0.83 (+0.83) | −1.62 (−1.45) | +0.53 (+0.56) | +0.12 (+0.18) |
| r40 | +0.51 (+0.93) | +0.23 (+0.29) | +0.58 (+0.74) | +0.66 (+0.67) | −1.27 (−1.16) | +0.39 (+0.39) | −0.05 (+0.01) |
| r80 | +0.50 (+0.86) | −0.02 (−0.02) | **+0.47 (+0.49)** | +0.03 (+0.03) | −0.49 (−0.33) | +0.51 (+0.38) | +0.03 (+0.31) |
| u80 | +0.12 (+0.23) | 0 | −0.18 (−0.28) | +0.50 (+0.61) | −0.30 (−0.29) | +0.08 (+0.07) | +0.04 (+0.13) |

Net error of r80 against u80: +0.03 / +0.18 / +0.36 / +0.55 points at t = 0.25 / 0.5 / 0.75 / 1
(entry 22:44).
Conclusion: from n = 40 to 80 the growth of the smooth error doesn't converge (+0.51 → +0.50), and
neither does the pressure operator part (+0.58 → +0.47, order about 0.3), which is nearly all of the
growth at n = 80 (0.47 of 0.50). The refinement events (split, merges, refinement shift) contribute
nothing at n = 80, and the pressure field part vanishes; the stretching (+0.51) amplifies the error
that is there. This supports the 22:43 hypothesis and removes its open point: the pressure operator
part tracks the non-converging growth from n = 30 to 80 (measured, attribution, one deterministic run
per level). So the non-converging error in E1 is an operator error of the pressure term on the
arrangement that the run builds up at the transition, not an error the events inject. Bug or
inherent: open, next a localization on a snapshot of that arrangement.
Relevant to E2: in E1 at n = 80, the pressure operator error with the exact p carries 0.47 of the
0.50 %/t growth and hardly converges from n = 40 (0.58); the refinement events add nothing there.

## 2026-11-29 01:39: Where does the pressure operator error come from: formula, beta, average pressure or density (H1, bug or inherent)?
Setup: 20261129-001038_r40_static, 20261129-001018_r80_static, 20261129-001058_u80_static (the settings
of r40_all_ev, r80_all, u80; L2 identical to them in all digits, so the evaluation doesn't change the
run; check run 20261129-000815_static_test reproduces terms_test bit for bit, tier 3). Commit
`082f9ed` + uncommitted `drift_test.jl`, new `static_pressure.jl` (patch in the records);
`drift_test.jl ... static=0.25,0.5,0.75,1.0`, 8 / 4 / 4 threads, `jobs_static.txt`. Evaluated with
`compare_static.py --groups --times`, `density_snapshot.py`, `density_self_term.py` on the snapshots in
`~/archive/refinement-debug-tgv/<run id>/static_t*.csv`.
Method: at each time, the pressure term on the current arrangement with a prescribed p, minus the
exact acceleration, attributed as the "pressure op" term (smooth modes, solenoidal part, projected on
the current solenoidal smooth velocity error, % of rms per unit time). Variants: `run` (as in the
run: Eq. 8, β, average pressure), `noavg`, `beta1` (β = 1), `symgrad` (symmetric form with the
averaged gradient instead of Eq. 8), `rho0` (reference density 1 in the pressure term), `diff`
(difference form); fields tgv (p_e), const, sin(2πx) with the TGV amplitude.
Result: rate, mean over the four times (%/t; tgv field unless noted):

| Run | run | noavg | beta1 | symgrad | rho0 | diff | const noavg | model (ρ−1)∇p_e |
|---|---|---|---|---|---|---|---|---|
| r40 | +0.48 | +0.35 | +0.34 | +0.38 | −0.04 | +0.58 | +0.02 | +0.34 |
| r80 | +0.34 | +0.33 | +0.33 | +0.33 | −0.33 | +0.37 | +0.00 | +0.34 |
| u80 | −0.05 | −0.01 | −0.01 | −0.01 | +0.02 | +0.02 | +0.03 | – |

`run` against the term attribution over [0.25, 1] (22:43, 23:40): +0.48 vs +0.58 (n = 40), +0.34 vs
+0.47 (n = 80), four samples against every step. The model (first-order change of −∇p/ρ by the
density error, from the saved ρ) follows the time profile of `run` − `rho0` at both levels
(ratio 0.65 at n = 40, 0.5-0.55 at n = 80).
Density error of the arrangement (mean ρ − 1, mass-weighted, t = 0.25 → 1):
- by mass class at n = 40 / 80: inside the box, almost all particles are hexagonal children with
  1/7 of the coarse mass (4/7 of the fine reference mass; 0.5 < 4/7, so they are never merged):
  −0.98 → −0.83% / −0.45 → −0.40%; reference masses in the transition (up to 0.2 outside the box)
  +2.5 → +2.4% / +0.39 → +0.60%; intermediate masses in the far field −1.2 → −0.7% / −0.72 → −0.69%,
  their share of the total mass 0.12 → 0.22 / 0.04 → 0.08 (they accumulate: no pair of masses
  between 0.5 and 1 coarse mass merges under 1.05),
- rms 2.1% (n = 40), 1.6-1.7% (n = 80), uniform u80 1.3-1.4%, mean +0.05%.
Self term (`density_self_term.py`, recomputed ρ matches the saved one to 3e-15): with the mass of the
self term m_a W(0, h_a) replaced by the mean mass of the neighbours, the rms grows to 5.2-5.8% and the
model rate isn't removed (n = 40, t = 1: +0.16 → +0.36), so the class biases are not the self term of a
mass mixture; the particles sit at the spacing of their own mass (refuted).
Conclusion:
1. Not a defect of the formulation: Eq. 8 and the symmetric form give the same error, β and the
   average pressure don't matter at n = 80, and a constant p gives no smooth force (measured).
2. The coherent part comes from the summation density in the pressure term: with ρ_0 it is gone at
   n = 40 (+0.48 → −0.04), and the density-error model gives the same +0.34 at n = 40 and 80, i.e.
   it doesn't converge, like the growth (measured, attribution).
3. The band and mass-class mean biases do shrink from n = 40 to 80 (box −0.9 → −0.4%, transition
   reference masses +2.5 → +0.5%); at n = 80 the band means contribute about zero (−0.01 to +0.05
   %/t) and the coherent part is in the density variation within the coarse particles
   (+0.26 to +0.42 of the model). Which property of the arrangement sets that variation is open.
4. At n = 80, `rho0` leaves −0.33 %/t of the opposite sign (uniform: +0.02), so the reference
   density is not an error-free counterpart on the refined arrangement either.
Bug or inherent: no bug found in `pressure_acceleration_variable_h`; the error is a property of the
refined arrangement (density error with summation density, which EDAC doesn't restore). Causal test
with ρ_0 in the pressure term: next entry.
Relevant to E2: in E1 the hexagonal children (4/7 of the fine reference mass) fill the box and are
never merged, and intermediate masses pile up outside the box, like E2's startup layer (LIMITATIONS.md,
2026-11-25); in E1 the class biases shrink with the resolution, but the density error coherent with
∇p doesn't (+0.34 %/t at n = 40 and 80). E2 (01:04) sees the static pressure term deviate only at
the rims of the lightest split particles, so the coherence with a non-linear p is what E1 adds.

## 2026-11-29 01:40: Does the reference density in the pressure term remove the growth (causal test, n = 30 and 40; n = 80 running)?
Setup: 20261129-010201_r30_prho, 20261129-010222_r40_prho (`drift_test.jl n=<n> refined=true drift=all
events=true prho=ref`, r40 also `static=...`), uniform with the same pressure term
20261129-011247_u30_prho, 20261129-011408_u40_prho, 20261129-011529_u80_prho (`refined=false prho=ref`),
4 threads, `jobs_prho.txt`; against r30_all_ev, r40_all_ev, r80_all, u30, u40, u80 (summation density).
Commit `082f9ed` + uncommitted `drift_test.jl` (patch in the records). `prho=ref`: a more specific
method of `pressure_acceleration_variable_h` for EDAC systems, defined in the script only with the
option, uses ρ_0 = 1 instead of ρ_a, ρ_b; EDAC pressure equation, viscosity and PST unchanged.
Result: L2 global at t = 0.25 → 1, rate %/t, dE at t = 1:

| n | refined, summation | refined, ρ_0 | uniform, summation | uniform, ρ_0 |
|---|---|---|---|---|
| 30 | 0.95 → 1.73, 1.04, −1.65% | 0.96 → 1.20, 0.32, −1.31% | 2.35 → 2.39, 0.06 | 2.66 → 3.09, 0.58, −5.17% |
| 40 | 0.73 → 1.16, 0.57, −1.15% | 0.67 → 0.95, 0.38, −0.60% | 1.27 → 1.18, −0.11 | 1.58 → 2.00, 0.56, −3.33% |
| 80 | 0.37 → 0.90, 0.72, +0.14% | running | 0.34 → 0.35, 0.02 | 0.47 → 0.73, 0.36, −1.40% |

Growth rate of refined minus uniform with the same pressure term: summation 0.98 / 0.68 / 0.70
(n = 30 / 40 / 80), ρ_0 −0.26 / −0.18. Net against the uniform run with summation density at t = 1
(the thesis measure): summation −0.66 / −0.02 / +0.55, ρ_0 −1.19 / −0.23 points.
Conclusion: with ρ_0 in the pressure term, the refined runs grow more slowly than the uniform
runs with the same term, so the excess growth of the refinement is gone at n = 30 and 40, and the
refined error at t = 1 drops by 31% / 18% (measured, one deterministic run each). With the attribution
(01:39) this makes the density error of the refined arrangement in the pressure term the cause of the
excess growth (causal at two levels; n = 80 decides whether it holds where the growth doesn't
converge). ρ_0 is not a remedy: it makes the uniform method worse and growing (u80 0.35 → 0.73%,
0.36%/t), since the summation density in the pressure term matters for the uniform arrangement too.
The remedy has to remove the density error of the arrangement itself (merge rule for the
intermediate masses, the 4/7 hexagonal children, or a density-consistent arrangement), not change the
formula.
Relevant to E2: in E1, replacing the summation density by ρ_0 in the pressure term removes the
refinement's excess growth at n = 30 and 40, but degrades the uniform method, so a fix belongs in the
arrangement (merge band [0.5, 1.05], 4/7 children), which E2 shares.

## 2026-11-29 01:42: What sets the density error that doesn't converge (corrects the remedy in 01:40)?
Setup: snapshots of 20261129-001018_r80_static and 20261129-001038_r40_static (entry 01:39);
`python3 -I dev/debug_tgv/density_history.py <n> <archive dir>` (model rate of (ρ − 1)∇p_e split over
groups of particles; linear, the parts add up) and `density_self_term.py` with a second
counterfactual: ρ recomputed with h_a from the particle's own mass, sqrt(m_a / ρ_0), instead of the
h of the run (Eq. 35, from the neighbours' masses).
Result (n = 80, t = 0.25 / 0.5 / 0.75 / 1; model rate %/t; total +0.31 / +0.50 / +0.27 / +0.27, coarse
particles +0.27 / +0.42 / +0.26 / +0.29):
- by history, of the coarse particles: those never split or merged (88-94% of the coarse mass,
  mean ρ − 1 only +0.1 to +0.24%) carry +0.21 / +0.35 / +0.21 / +0.22; all others together ≤ 0.07,
- by place: coarse particles 0.1-0.2 outside the box (next to the graded zone) carry +0.23 / +0.26 /
  +0.20 / +0.16; farther out ≤ 0.12,
- by scale: the part of ρ − 1 with |k| ≤ 4 carries all of it (+0.31 / +0.50 / +0.26 / +0.27, the rest
  −0.004 to +0.009); |k| ≤ 2 alone a third,
- h: among the coarse particles ρ − 1 anticorrelates with h / own spacing (r = −0.65 to −0.73), and
  the share of coarse particles with h < 0.96 of their spacing grows in time (15 → 27% at n = 80,
  48 → 67% at n = 40), but with h from the own mass the model rate stays (+0.22 / +0.47 / +0.25 /
  +0.25; n = 40: +0.57 / +0.22 / +0.28 / +0.23 against +0.61 / +0.31 / +0.26 / +0.16).
n = 40 is the same in kind, with a larger part in the band means (01:39).
Conclusion: the density error that doesn't converge is a large-scale (|k| ≤ 4) number-density
pattern of the coarse particles next to the graded zone, mostly particles that never took part in
a split or merge. It is a property of the particle positions: neither the smoothing length of
Eq. 35 (refuted, own-h counterfactual), nor the self term (refuted, 01:39), nor a mass class carries
it (measured, two levels, one run each). The h correlation marks where these particles sit, not the
cause. **Correction of 01:40:** a merge rule for the intermediate masses changes the class means,
which converge (01:39, point 3), and the coarse neighbours' h, which isn't the cause; by these data it
is not the remedy for the part that doesn't converge. What the data point to is the arrangement
next to the transition: the graded zone compresses or stretches the coarse lattice next to it on a
large scale, and nothing restores the number density (EDAC with summation density has no density
feedback; the refinement shifting with `pst_equilibrium` and the PST equalize the kernel-gradient
sums, not ρ). A remedy would have to act on the number density there (e.g. a shifting towards a
density target); not tested, hypothesis.
Relevant to E2: in E1 the non-converging density error sits in coarse particles that never split or
merged, next to the graded zone, and is not explained by h or a mass class, so a merge rule is not
supported as the E1 remedy; E2's rising viscosity-term noise (FINDINGS_E2.md 01:42) is the same class (operator error
on the refined arrangement).

## 2026-11-29 02:04: Does the refinement shifting with `pst_equilibrium` set the density pattern (n = 40; n = 80 queued)?
Setup: 20261129-014328_r40_psteq0 (`drift_test.jl n=40 refined=true drift=all events=true psteq=false
static=0.25,0.5,0.75,1.0`, i.e. `ShiftingHaftu(pst_equilibrium=false)`, the original Eq. 15), 4
threads, `jobs_psteq.txt`; against 20261129-001038_r40_static (same with `pst_equilibrium=true`, the E1
setting). Commit `082f9ed` + uncommitted `drift_test.jl` (patch in the record). Evaluated as 01:39 /
01:42. Suggested by the coordinator (E2 H5: the converged psteq shift moves every particle to the
PST equilibrium, which need not be the flow's).
Result (psteq true → false, n = 40, drift removed):
- density: rms ρ − 1 2.1% → 0.87-0.93% (uniform u80: 1.35%); coarse particles 0.1-0.2 outside the
  box +2.6-2.9% → +0.9-1.3%; model rate of (ρ − 1)∇p_e +0.61 / +0.31 / +0.26 / +0.16 → −0.02 / −0.03 /
  +0.01 / −0.02 %/t, also in the |k| ≤ 4 part and for the never-refined coarse particles (≤ 0.03),
- pressure operator rate (`run`, mean of four times) +0.48 → 0.000, `rho0` −0.04 → +0.03,
- but the run breaks down otherwise: L2 0.73 → 1.16% becomes 0.97 → 3.79% (rate 3.77 %/t, box 4.83%
  at t = 1), dE −1.15% → +7.10% (energy gain), drift removed −0.21 / −0.78 % of rms.
Conclusion: the density pattern and with it the coherent pressure operator error come from the
refinement shifting with `pst_equilibrium=true`: with Eq. 15 they are gone at n = 40 (measured, one
run). Eq. 15 is no alternative: it gains energy and the error grows five times faster, as E2 found
at its third level (psteq=false breaks down). So the source is identified, but not a setting that
removes it without a worse error. Remedy candidates (hypothesis, not tested): a refinement shift
that keeps the PST equilibrium but limits it to the particles near events (E2), or that shifts
towards a density target. n = 80 (`r80_psteq0`, after r80_prho) checks the part that doesn't
converge.
Relevant to E2: in E1 the pst_equilibrium refinement shift is also what sets the non-converging
error (through the density pattern next to the graded zone); without it the density error halves,
but the run gains 7% energy and its error grows five times faster, as in E2.

## 2026-11-29 02:53: Does the reference density in the pressure term remove the growth at n = 80 (completes 01:40)?
Setup: 20261129-012523_r80_prho (`drift_test.jl n=80 refined=true drift=all events=true prho=ref
static=0.25,0.5,0.75,1.0`, 8 threads, `jobs_prho.txt`), uniform 20261129-011529_u80_prho; against
20261128-190608_r80_all, 20261128-212535_u80 and the snapshots of 20261129-001018_r80_static (01:39).
Commit `082f9ed` + uncommitted `drift_test.jl` (patch in the record). In a `prho=ref` run the static
variants `run` / `noavg` already use ρ_0 (the override also applies to the diagnostics), so `run` =
`rho0` there.
Result: L2 global at t = 0.25 / 0.5 / 0.75 / 1, rate %/t, dE at t = 1:
refined ρ_0 0.290 / 0.402 / 0.528 / 0.627%, 0.45, +0.37% (summation: 0.365 / 0.530 / 0.715 / 0.903%,
0.72, +0.14%); uniform ρ_0 0.465 / 0.571 / 0.657 / 0.731%, 0.36 (summation 0.353%, 0.02).
Growth rate refined minus uniform with the same pressure term, n = 30 / 40 / 80: summation 0.98 /
0.68 / 0.70, ρ_0 −0.26 / −0.18 / +0.09. Net at t = 1 against the uniform run with summation density:
summation +0.55, ρ_0 +0.27 points; against u80_prho −0.10.
Static at n = 80 with ρ_0 (pressure term of the run, mean of four times): +0.32 %/t (summation run:
+0.34); the density pattern is still there (rms ρ − 1 1.6-1.75%, as in r80_static) but no longer
enters the pressure term.
Conclusion: at n = 80 the excess growth over the uniform run with the same pressure term drops from
0.70 to 0.09 %/t, so the causal result of 01:40 holds at all three levels in this measure (measured).
But in absolute terms the ρ_0 run still grows 0.45 %/t, most of it the growth of the ρ_0 term itself
(uniform 0.36 %/t), and its pressure operator error on the refined arrangement stays +0.32 %/t. So
at n = 80 the change is mostly an exchange of one operator error for another (the "offset" of 01:39,
point 4, which the coordinator asked about: the ρ_0 term leaves a coherent error of the same size).
Its part attributable to the refinement is +0.09 %/t, a sixth of before. ρ_0 stays no remedy (01:40):
the net error at t = 1 against the thesis reference halves (+0.55 → +0.27), but that compares a
different method (ρ_0 in the pressure term) with the summation-density uniform run.
Relevant to E2: none beyond 01:40.

## 2026-11-29 03:32: Does the refinement shifting with `pst_equilibrium` set the density pattern at n = 80 (completes 02:04)?
Setup: 20261129-020426_r80_psteq0 (`drift_test.jl n=80 refined=true drift=all events=true psteq=false
static=0.25,0.5,0.75,1.0`, 8 threads, `jobs_psteq.txt`) against 20261129-001018_r80_static. Commit
`082f9ed` + uncommitted `drift_test.jl` (patch in the record). Evaluated as 01:39 / 01:42 / 02:04.
Result (psteq true → false, n = 80, drift removed):
- density: rms ρ − 1 1.6-1.7% → 0.75-0.80% (uniform u80 1.35%); its |k| ≤ 4 part 4.1-5.1e-3 →
  1.05-1.22e-3; coarse particles 0.1-0.2 outside the box +0.25 to +0.59% → +0.12 to +0.33%,
- model rate of (ρ − 1)∇p_e +0.31 / +0.50 / +0.27 / +0.27 → +0.02 / −0.01 / −0.00 / +0.01 %/t, the
  never-refined coarse particles +0.21 to +0.35 → −0.02 to +0.01; pressure operator rate (`run`)
  +0.34 → −0.02,
- breakdown as at n = 40, and worse: L2 0.365 → 0.903% becomes 1.21 → 5.60% (5.85 %/t; n = 40: 3.77),
  dE +0.14% → +9.45%.
Conclusion: at n = 80 too, the density pattern that carries the non-converging error comes from
the refinement shifting with `pst_equilibrium=true`; with Eq. 15 it and the coherent pressure
operator error are gone (measured, n = 40 and 80, one run each). Eq. 15 is no alternative, since its
error grows faster with the resolution (3.8 → 5.9 %/t) and it gains energy. The mechanism chain of
the E1 growth is complete: psteq refinement shift → large-scale number-density pattern of the coarse
particles next to the graded zone → summation-density error in the pressure term, coherent with ∇p
→ smooth velocity error that grows linearly and doesn't converge. Not a bug; a property of the
refinement shifting next to a resolution change.
Relevant to E2: in E1 the pst_equilibrium refinement shift is the source at both levels, and Eq. 15
breaks down worse with resolution (3.8 → 5.9 %/t), as at E2's third level; a remedy has to change
what the converged psteq shift does to the particles away from the events (E2's local shift).

## 2026-11-29 03:32: Final report
Setup: the entries above (run IDs there); commit `082f9ed` (= `e51953d` + E1 rewrite `0fe492b` +
framework `8a35f16` + `ace7011` as `cf98198` + run records `082f9ed`) + uncommitted `drift_test.jl`,
`static_pressure.jl`, `compare_terms.py`, `compare_static.py`, `density_snapshot.py`,
`density_self_term.py`, `density_history.py` and the job files in `dev/debug_tgv/` (patch and script
copy in every run record); `SerialUpdate()`, deterministic, one run per entry; E1 setting (θ = 1,
20 iterations, `pst_equilibrium`, grading 1.2, ratio 2, off-center box). Measure: velocity L2 global
at t = 1, net = refined − uniform at the coarse spacing.

**What we know**
- The refined error grows linearly in time and doesn't converge. With the drift removed, growth
  1.34 / 1.04 / 0.57 / 0.62 / 0.72 %/t at n = 20 / 30 / 40 / 60 / 80; L2 at t = 1 0.904% (n = 60) and
  0.903% (n = 80) against uniform 0.605 / 0.353%; net +0.30 / +0.55 points, linear in time (21:04, 22:44).
- Parts that converge or are fixed: the momentum drift (45% of the error at n = 20, a third at
  n = 30; Eq. 37 correction and average pressure; 18:21, README), the copied child velocity (14-32% of
  the rate at n = 20 / 30, not at 80: 0.72 vs 0.65; 18:21, 21:04), the refinement shifting without
  splits (ratio 1: converges at second order; 18:21).
- The non-converging part builds up in the time steps, not at the events (the split and merge
  events add nothing at n = 80; 23:40), and is carried by the operator error of the pressure term
  (0.47 of 0.50 %/t at n = 80; 22:43, 23:40).
- It is the summation density error of the refined arrangement in the pressure term, coherent with
  ∇p (01:39); causal: with ρ_0 in the pressure term the excess growth over uniform (same term) goes
  0.98 / 0.68 / 0.70 → −0.26 / −0.18 / +0.09 %/t at n = 30 / 40 / 80 (01:40, 02:53).
- That density error is a large-scale (|k| ≤ 4) number-density pattern of coarse particles that
  never split or merged, next to the graded zone (01:42), set by the refinement shifting with
  `pst_equilibrium=true`: with Eq. 15 it is gone at n = 40 and 80 (02:04, 03:32).
- Bug or inherent: no code defect found (Eq. 8 = symmetric form, β and average pressure don't
  matter at n = 80, constant p gives no smooth force; 01:39). It is a property of the converged psteq
  refinement shift next to a resolution change, the same class as E2 (operator error on the refined
  arrangement; E2 01:41/01:42, there through viscosity and PST).

**Refuted**
- The velocity / pressure that the split and the refinement shift give the particles (exact oracles
  change the growth by < 10% at n = 30 / 40; 19:10).
- Churn (split mass per unit time ~10 × inflow): `max_mass_factor` changes the rate independently of
  the split mass (22:42; no clean test at n = 30).
- The copied child velocity as the non-converging part (same rate with the gradient at n = 80; 21:04).
- A defect of `pressure_acceleration_variable_h`, β, or the average-pressure reduction (01:39).
- The self term of the summation density in a mass mixture, the smoothing length of Eq. 35, and the
  mass classes as the carriers of the non-converging density error (01:39, 01:42).
- The merge rule for intermediate masses as the remedy for the non-converging part (corrects 01:40;
  01:42). n = 40 as an outlier (22:44).

**Open**
- A remedy that keeps what the psteq shift does for the refined particles (E2: needed in the box)
  without the number-density pattern next to the graded zone: shift only near split and merge events
  or with a weight that decays with the distance (E2's proposal), or shift towards a density target.
  Needs a `src` change; not tested.
- Why Eq. 15 gains energy (+7 / +9.5% at n = 40 / 80) and diverges with resolution.
- Whether the pattern depends on the grading (1.2) or the box position (aligned box hardly grows:
  is that the absence of crossing or the transition lying where ∇p is tangential?).
- `conserve_momentum` with run records (the numbers below are from before the records).

**Recommendation** for the E1 thesis runs
- Report the transition growth as a characterized limitation: net +0.30 / +0.55 points at t = 1 for
  n = 60 / 80, linear in time, with the mechanism chain above; no fix in the current method.
- `split_velocity_gradient=true`: small, consistent gain at n ≤ 40 (rate −14 to −32%), neutral at
  n = 80, conserves momentum; use it, as E2 recommends, but don't present it as removing the growth.
- `conserve_momentum=true`: E1 is periodic with an off-center box, and the drift is 45% / a third of
  the error at n = 20 / 30 (reconstructed: 4.80 → 2.85%, 2.69 → 1.96%); use it, and confirm it with
  one recorded run per level in the sweep. Keep the average-pressure reduction on (off makes the
  uniform runs worse).
- Shifting: keep `pst_equilibrium=true`, θ = 1, 20 iterations. `psteq=false` breaks down (3.8 / 5.9 %/t
  at n = 40 / 80), and the E2 setting changes nothing in E1 (H3).
- Don't use ρ_0 in the pressure term (`prho=ref` is a diagnostic: it makes uniform runs worse and
  growing).
Relevant to E2: the mechanism class is common (operator error on the arrangement the converged psteq
refinement shift leaves); the remedy to test next is the same for both (local or density-targeted
refinement shift).

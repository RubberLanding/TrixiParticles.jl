# Error at the refinement transition: hypotheses

Written only by the coordinator session (`experiments-02`, worktree `~/experiments`).
The investigating sessions write `FINDINGS_E1.md` and `FINDINGS_E2.md`. They propose changes to
this table in their findings or by message.

Started 2026-11-28. Goal of the investigation (see the briefs): find out whether the error that
the refinement adds at the transition is a bug or inherent to the method, and whether it
converges. Fixing an inherent error is not the goal.

Status: **open** (not tested), **measured** (shown by a run, with numbers), **refuted**,
**partial** (explains a part, the rest is open).

## State (2026-11-29, 03:45): both time boxes closed

- **E1:** the refined error grows with every crossing of the transition by an amount that
  **doesn't shrink with resolution**. With the drift removed, the growth rate is 1.34 / 1.04 / 0.57 /
  0.62 / 0.72 %/t at n = 20 / 30 / 40 / 60 / 80 (0.91 / 0.89 / 0.56 / – / 0.65 with the gradient).
  Refined L2 at t = 1 1.162 / 0.904 / 0.903% at n = 40 / 60 / 80 against uniform 1.184 / 0.605 /
  0.353%, net −0.02 / +0.30 / +0.55 points, growing linearly (`FINDINGS_E1.md` 21:04, 22:44). n = 40
  is not an outlier: the refined error stops converging from n = 60 to 80.
  Not the values the events give the particles (oracle split and shift: < 10% change at n = 30, 40),
  not the drift, not the copied velocity. It builds up in the time steps. **Term attribution**
  (22:43): with crossing, the operator error of the pressure term (exact p, current arrangement)
  carries the growth (+0.80 of +0.94 %/t at n = 30, +0.58 of +0.51 at n = 40, over [0.25, 1]);
  without crossing −0.07; uniform −1.98 / −1.00 / −0.18 (second order). That it is the cause is a
  hypothesis, now supported by n = 80 (23:40): pressure op +0.80 / +0.58 / +0.47 of the growth
  +0.94 / +0.51 / +0.50 %/t at n = 30 / 40 / 80, so it tracks the non-converging growth; the
  phases vanish at n = 80 (−0.02), as does the pressure field part (+0.03); stretching +0.51. At
  n = 20 the phases dominate (another regime). **Localized (01:39, 01:40):** no bug in the
  formula; the summation density error of the refined arrangement in the pressure term is the cause
  (causal at n = 30, 40 via ρ_0; at n = 80 the excess over uniform with ρ_0 is +0.09 %/t, but ρ_0
  mostly exchanges one operator error for another there, 02:53). ρ_0 is no remedy (degrades uniform). At
  n = 80 the coherent part is the density variation within the coarse particles, not the mass-class
  means but a number-density pattern of never-refined coarse particles next to the graded zone
  (H8, 01:42), set by the `pst_equilibrium` refinement shift (gone with Eq. 15 at n = 40 and 80, but
  with Eq. 15 the PST-term energy gain returns: 3.8 / 5.9 %/t, energy +7.1 / +9.5%; 02:04, 03:32;
  see "Common"). **Final report (03:32):** no bug; report as a
  limitation (net +0.30 / +0.55 at n = 60 / 80). Recommendations: `split_velocity_gradient=true`,
  `conserve_momentum=true` (confirm with recorded runs), psteq on, θ = 1, 20 it.; ρ_0 diagnostic only.
  Open: a local or density-targeted refinement shift (`src`), the energy gain of Eq. 15, grading and
  box position.
- **E2:** three levels (`FINDINGS_E2.md` 01:40), net box error with `pst_equilibrium`: gradient
  +0.36 / +0.079 / +0.051, copied +0.50 / +0.135 / +0.049 points (order 2.2, 0.6 with the gradient;
  1.9, 1.5 copied). **Still shrinking, but slowing**; the box stays 1.7 times uniform coarse, no growth
  in time. The gradient helps at the two coarser levels, not at the third (within seed spread). The
  third-level net (+0.05) is the size of the ratio-1 per-call error of the psteq shift (+0.074 at
  0.005), consistent with a floor (hypothesis, two intervals only). With `pst_equilibrium=false`
  the box error at the third level is larger (net +0.33, dp/dx 9% off; the run completes), while
  ratio 1 without splits is at the uniform level with `false`. **Warning sign:** the
  static force noise of the refined arrangement rises with resolution (0.19 / 0.21 / 0.39 G), and
  the box pressure-gradient error from 0.2% to 3%. Earlier parts: the disorder of the refined
  arrangement (19:20, 21:05) and the psteq per-call error (19:31, 20:22, 20:38). **Final report**
  (01:41, addendum 01:42): not a bug; the rise of the noise is in the Morris viscosity (sd 0.11 / 0.19 /
  0.33 G, about 1/h), not in the pressure term (sd 0.02, mean within 1% of +1, rim departure
  shrinking). Recommendations: `split_velocity_gradient` on, `conserve_momentum` off,
  `pst_equilibrium=true` recommended (the smaller of two known errors, see "Common"). Open: floor (fourth level or seeds), the 3% dp/dx error, the
  per-particle density in the box (needs dumps), a remedy (local shifting, merge rule).
- **Common:** in both, the error comes from the time steps on the arrangement that the refinement
  leaves (not a bug, not the values given at the events), and an operator error on that arrangement
  doesn't shrink with resolution. **Common source (measured in both; E1 at n = 40 and 80):** the
  `pst_equilibrium` refinement shift, which moves every particle in every call. E2: per-call
  profile error near walls (H5); E1: a number-density pattern of never-refined coarse particles
  next to the graded zone, carried by the pressure term (H8, 02:04). **Clarification (2026-11-29):
  `pst_equilibrium=false` does not break down; no run crashed or went unstable.** `pst_equilibrium`
  was added (`4f0a8d6` on `server/pst-equilibrium`, 2026-11-17: different equilibria of the two
  shiftings changed the density next to walls by several percent with `ContinuityDensity`; ported as
  `b8a4e7f`/`b689757` with the TGV analysis `7d07670`, 2026-11-24) because with `false` the PST term in
  the momentum equation (`add_dv_shifting`) adds energy: TGV +2.7% by t = 0.25 (+0.1% with it), +10%
  at t = 1. Runs before it looked usable because `ViscosityAdami` loses energy with unequal masses
  and partly cancelled the gain; even then the refined TGV had L2 3.0-3.4% and energy +6-7% at t = 1
  (uniform 0.45%). With `ViscosityMorris` and no `pst_equilibrium` the L2 was 5.6% at t = 1
  (`dev/debug_tgv/README.md`). E1's `false` runs (Morris, ε = 1e-6, nothing cancels) show that gain
  again, at the same size: L2 3.79 / 5.60%, energy +7.1 / +9.5% at t = 1, n = 40 / 80; new is only
  that it grows with resolution. E2: with `false` ratio 1 is at the uniform level (better), the box at
  the third level is worse (net +0.33 against +0.05, dp/dx 9% off), and `true` keeps the box ordered
  (static noise 3-5 times lower). Why `false` is worse in the box is untested; the earlier "the split
  particles need the converged shift" was an extrapolation (nearest evidence: 100 it. better than 30
  in the E2 box). So `pst_equilibrium` is a trade-off between two known errors: `false` the PST-term
  energy gain, `true` the error of shifting every particle in every call. Caveat: it is documented
  for h = 1.5 Δx, the TGV runs use h = 1.0 Δx. The carrying term still differs (E1 pressure through the density, E2 viscosity
  noise and the profile flattening). Remedy candidate common to both (untested, `src` change): a
  refinement shift that acts only near split and merge events, or towards a density target.
  **Both time boxes are closed** (E1 03:32, E2 01:41/01:42). Recommendations that differ: see
  `experiments/PLAN.md`, section 5 (`conserve_momentum`, θ and iterations).

## Main hypothesis

| ID | Hypothesis | E1 (Taylor-Green) | E2 (Poiseuille box) | Status |
|---|---|---|---|---|
| H1 | **Crossing error.** Fluid that crosses the transition gets an error that the time steps spread out. In E2 the flow passes once and leaves through the outlet, so the error is bounded. In E1 the box is periodic, the same fluid crosses again and again, and the error grows linearly with time. | Separatrix box (no crossing): no growth. **Measured:** the growth per unit time doesn't converge from n = 40 to 80 (0.57 / 0.62 / 0.72 %/t at n = 40 / 60 / 80, drift removed); refined L2 at t = 1 flat from n = 60 to 80 (0.904 / 0.903%, uniform 0.605 / 0.353%). Oracle split and shift: < 10% change at n = 30, 40, so not the event values (19:10, 21:04, 22:44). | With the copied velocity the error jumps at the entrance; **with the gradient there's no jump**: the error rises steadily through the box (about 0.2 per unit x, uniform 0.04), the exit adds nothing (19:20). Net over three levels +0.36 / +0.079 / +0.051 (gradient): still shrinking, slowing (order 0.6 at the last step), box 1.7 times uniform coarse; static force noise rises with resolution (01:40). | **refined:** the error is made in the time steps on the arrangement, not at the events. Non-converging in E1; in E2 shrinking but slowing over three levels |

## Candidate parts

| ID | Hypothesis | E1 | E2 | Status |
|---|---|---|---|---|
| H2 | **Copied child velocity.** (∇v)δ at every split. Fix: `split_velocity_gradient=true` (`ace7011`, opt-in). | small part: the growth rate drops by 32% (n = 20) and 14% (n = 30) with the drift removed; same rate as copied at n = 40 and 80 (18:21, 21:04). | 28% (0.02) and 41% (0.01) of the net error; `src` = prototype (18:06, 18:36). | **partial in both**, larger in E2 |
| H3 | **Refinement shifting setting** (θ, iterations). E1 and E3: θ = 1, 20 it.; E2: θ = 0.5, 100 it. | E2 setting: same error and growth (cross-test). | E1 setting 11-15% worse in the box (cross-test). But 100 iterations make a per-call error away from the transition (H5). | **measured:** not the E1 mechanism; in E2 a trade-off (see H5) |
| H4 | **Momentum not conserved at the transition** (Eq. 37, average pressure). Fix: `conserve_momentum` (`7f80207`, opt-in). | about half of the error at t = 1 at n = 20 (with the reproduced 2.70%). | **refuted** (19:10): `conserve_momentum` changes neither the box error nor the low mass flux upstream; the open boundaries fix the flow rate; the low flux is a lower number density, moved by the shifted positions. | measured (E1), **refuted (E2)** |
| H5 | **Refinement shifting without splits adds error.** | **refuted:** ratio 1 far below uniform, its growing part converges at second order (18:21). | **measured, explained:** ratio 1 adds a profile flattening that doesn't converge (+0.081 / +0.047 / +0.074). It's per call (interval 10 / 20 / 40 at 0.005: 0.145 / 0.096 / 0.064, uniform 0.071) and comes from the `pst_equilibrium` shift **iterated to convergence** (10 / 30 / 100 it.: 0.069 / 0.065 / 0.145): every particle is moved to the PST equilibrium, which next to walls isn't the flow's. With `pst_equilibrium=false` ratio 1 is at the uniform level. The box is better with the converged shift (100 it. better than 30); why is untested. Not a bug: a design property (all particles are shifted in every call) (19:31, 19:50, 20:22, 20:38). | **E2: measured (walls)**, refuted (E1). Untested remedy: shift only particles near refinement events |
| H6 | **Arrangement after the events.** The time steps act on light, closely spaced, mixed-mass particles. | **measured (attribution):** with crossing, the pressure term's operator error on that arrangement carries the growth (+0.80 of +0.94 %/t at n = 30, +0.58 of +0.51 at n = 40), without crossing −0.07; the static test at t = 0 doesn't show it, so the arrangement forms during the run; cause still a hypothesis, supported by n = 80: +0.47 of +0.50 %/t, events about 0 (22:43, 23:40). | static force noise 8-10 times uniform, doesn't shrink from 0.02 to 0.01, mean zero; in viscosity and PST momentum term, not pressure (19:20, 21:05). `pst_equilibrium` keeps it 3-5 times more ordered (20:22). Over three levels the noise rises (0.19 / 0.21 / 0.39 G), in the viscosity (0.11 / 0.19 / 0.33, about 1/h: zeroth-order inconsistency of the Morris Laplacian on the disordered arrangement), not the pressure term (01:42). | **leading candidate in both** |
| H7 | **Churn.** Particles in the transition are split and merged many times. | split mass per unit time about 10 times the inflow, independent of resolution (19:10). `max_mass_factor` 1.2 / 1.5 (22:42): at n = 20 the split mass drops 24 / 31%, the rate only 17 / 5%; at n = 30 the split mass hardly changes (+4 / −5%), L2 worse (1.73 → 1.88 / 1.95). Not a clean churn knob (also raises the merge-1 mass limit, `merging.jl:47`). | earlier: `max_mass_factor = 1.2` didn't help (0.291, reconstructed). Fewer refinement calls make the box worse (each call does more at once, 20:22). | **E1: refuted at n = 20** ("split mass sets the growth"), untested at n = 30 (no clean knob); keep 1.05 |
| H8 | **Density error of the refined arrangement in the pressure term.** The summation density on the arrangement the refinement leaves is off, EDAC doesn't restore it, and the pressure term (p/ρ) carries the error coherently with ∇p. | **measured (01:39, 01:40):** not the formulation (Eq. 8 = symmetric form; β, average pressure don't matter at n = 80; constant p 0.000). The model (ρ−1)∇p_e gives +0.34 %/t at n = 40 and 80, so it doesn't converge. Causal: with ρ_0 in the pressure term the excess growth over uniform (same term) goes 0.98 / 0.68 / 0.70 → −0.26 / −0.18 / +0.09 %/t at n = 30 / 40 / 80 (02:53). At n = 80 this is mostly an exchange of operator errors: the ρ_0 run still grows 0.45 %/t, most of it ρ_0's own growth (u80 with ρ_0: 0.36), and its pressure op on the refined arrangement stays +0.32 (summation +0.34); the part attributable to the refinement is +0.09; but ρ_0 degrades uniform (u80 0.35 → 0.73%), so no remedy. Class means converge (hex children 4/7 m_fine −0.9 → −0.4%, transition reference masses +2.5 → +0.5%, intermediate masses −0.7%, share at t = 1 0.22 / 0.08 at n = 40 / 80); **at n = 80 the coherent part is the density variation within the coarse particles**, not the class means: a |k| ≤ 4 number-density pattern of coarse particles that never split or merged, 0.1-0.2 outside the box next to the graded zone (+0.21 to +0.35 of +0.27 to +0.42 %/t; 01:42). ρ correlates with h/spacing (r ≈ −0.7), but ρ with h from the own mass leaves the model rate (0.27 → 0.25): Eq. 35's h refuted, like the self term. **Source (02:04, n = 40):** the `pst_equilibrium` refinement shift: with `pst_equilibrium=false` the density rms drops 2.1 → 0.9% (u80 1.35%), the model rate to about 0, the pressure op +0.48 → 0.000; but with Eq. 15 the PST-term energy gain returns (L2 0.97 → 3.79%, 3.8 %/t, energy +7.1%; no crash, see "Common"); E2's box is worse with it at the third level. At n = 80 too (03:32): model rate +0.34 → −0.02 %/t, |k| ≤ 4 density part 5e-3 → 1e-3; with Eq. 15 the energy gain is larger (5.9 %/t, energy +9.5%). | earlier (2026-11-25, LIMITATIONS.md): 4/7-mass hexagonal children never merge under 1.05 (wall layer ρ 944-972); density in the graded layer and core 1-3% too high at every level, not converging. **Box (01:04, existing outputs):** static pressure term (exact p) +1.000 ± 0.002 inside the box, off only at the rims where split particles are lightest: +2.3 / +1.7% (entrance / exit) at 0.01, +6.5 / +3.5% at 0.02, shrinking 2-3 times per level; about 0.01% Umax per crossing, small against the 0.08-point excess. Per-particle density and intermediate-mass share: open (needs dumps). | **E1: measured; source the psteq refinement shift at n = 40 and 80; ρ_0 causal at n = 30, 40, at n = 80 only in the excess-growth measure**; in E2 present but small and converging. Merge rule **not supported** (01:42). Source at n = 40 and 80: the psteq refinement shift (02:04, 03:32); no existing setting removes it without a worse error. Remedy candidates (untested, need `src`): shift only near events (E2), or towards a density target |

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
| E1 | the copied child velocity as the part that doesn't converge (H2) | with the gradient, the rate is 0.91 / 0.89%/t at n = 20 / 30 (`FINDINGS_E1.md` 18:21) |
| E1 | the refinement shifting without splits (H5) | ratio 1: 1.95% vs 6.33% uniform at n = 20, its growing part converges at second order (`FINDINGS_E1.md` 18:21) |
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
- 2026-11-28 (evening): H2 measured in E1 (small part, the non-converging rate of about 0.9%/t
  remains), `src` gradient confirmed in E2; H5 refuted for E1; the old E1 logs `r20_all` and
  `r30_all` don't reproduce (2.70 / 1.73% instead of 2.46 / 1.70%), `r20_none` does. From
  `FINDINGS_E1.md` 18:21 and `FINDINGS_E2.md` 18:06.
- 2026-11-28 21:10: tables rewritten with a "State" section, from `FINDINGS_E1.md` 19:10, 21:04 and
  `FINDINGS_E2.md` 18:36 to 21:05 and the messages of both sessions. H4 refuted for E2, H5
  explained for E2, H6 leading candidate, H7 (churn) added.
- 2026-11-28 22:50: State E1, H6 and H7 updated from `FINDINGS_E1.md` 22:42 (churn) and 22:43
  (term attribution) and the E1 session's message; n = 60 from 22:44 (with `u60`).
- 2026-11-28 23:45: E1 n = 80 term attribution (23:40) in State and H6; E2 restart noted.
- 2026-11-29 01:05: H8 added from the E1 session's message (static localization at n = 40, entry
  pending) and E2's density findings of 2026-11-25; E2's box check from `FINDINGS_E2.md` 01:04.
- 2026-11-29 01:50: H8 rewritten from `FINDINGS_E1.md` 01:39 and 01:40. Corrects 01:05: the
  intermediate-mass share is 0.12 → 0.22 (n = 40) and 0.04 → 0.08 (n = 80), not 24 → 45%, and the
  accumulation hypothesis for the E1/E2 difference is withdrawn (class means converge in E1).
- 2026-11-29 01:55: State E2 and H1 from `FINDINGS_E2.md` 01:40 (third level).
- 2026-11-29 02:05: E2 final report (01:41, 01:42) in State, H6 and Common; E2 time box closed.
- 2026-11-29 02:15: H8 and State E1 from `FINDINGS_E1.md` 01:42 (merge rule not supported).
- 2026-11-29 02:20: H8 and Common from `FINDINGS_E1.md` 02:04: psteq refinement shift as the
  common source (n = 40 in E1).
- 2026-11-29 02:55: H8 causal test at n = 80 from `FINDINGS_E1.md` 02:53.
- 2026-11-29 03:45: E1 final report (03:32) and r80_psteq0; both time boxes closed.
- Note for H1: the part of E1 that doesn't converge is now isolated to a growth rate of about
  0.9%/t with the drift removed and the gradient on, the same at n = 20 and 30. E1's task 4 measures it
  at n = 40 (oracle split, oracle shift).

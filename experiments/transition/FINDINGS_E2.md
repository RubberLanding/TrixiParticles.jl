# Findings of the E2 session (Poiseuille box)

Session: `debug-poiseuille-4a`, worktree `~/debug-poiseuille`, branch `refinement/debug-poiseuille`.
Restarted 2026-11-28 23:39 as `debug-poiseuille-82` (same worktree and branch).
Started 2026-11-28. Written only by this session; entries are added at the end.

Measure used throughout: the L2 of the log line of `dev/debug_poiseuille/variants.jl`
(particle velocity error relative to the exact profile, volume weighted, 0.2 < x < 0.8,
time average over t = 2 to 3, in percent). It is not the "total" of `LIMITATIONS.md`
(base box: 0.262 here, 0.270 there).

## 2026-11-28 18:06: Does the gradient from `src` give the same box error as the prototype?
Setup: run IDs 20261128-175101_box_0.01_base, 20261128-175100_box_0.01_proto,
20261128-175100_box_0.01_src; commit 39fd332 + uncommitted `variants.jl` (patch in the run
records: `srcgrad=true` calls `split_velocity_gradient_matrix` from `src` for all candidates before
any particle changes, `ParticleRefinement(split_velocity_gradient=true)`); script
`dev/debug_poiseuille/variants.jl dx=0.005 coarsebc=true visc=morris eps=1e-6 psteq=true split=hex`
(+ `splitgrad=1` or `srcgrad=true`), seed 0, 4 threads each, SerialUpdate, environment
`dev/debug_poiseuille/env` (local PointNeighbors 4842a89).
Result: L2 (t = 2 to 3) base 0.00262 (reproduces the old log `box_0.005` and the coordinator's
cross-test exactly), prototype 0.00204 (cross-test 0.204 %), `src` 0.00208. Net error against
uniform 0.01 (old 0.130 %, new uniform runs pending): base +0.13, src +0.08 percentage points.
Time evolution (mean of the per-sample L2 over t = 0-1 / 1-2 / 2-3): base 0.244 / 0.253 / 0.261 %,
src 0.189 / 0.200 / 0.207 %, prototype 0.191 / 0.197 / 0.203 %.
Conclusion: the `src` gradient gives the same error as the prototype (difference 0.004 points,
the spread of seeds is about 0.005); the convergence runs use `srcgrad=true` (measured). The
script changes (run record, time series, option) leave the L2 of the base run unchanged to the 5 printed
digits (0.00262; the old log prints no more digits) (measured).
Relevant to E1: none

## 2026-11-28 18:36: Does the error added by the refined box converge? (two levels)
Setup: box 0.02 / 0.01: 20261128-182312_box_0.02_base_s0, 20261128-182340_box_0.02_base_s1,
20261128-182747_box_0.02_base_s2, 20261128-182752_box_0.02_src_s0, 20261128-183000_box_0.02_src_s1,
20261128-183017_box_0.02_src_s2. Box 0.01 / 0.005: 20261128-175101_box_0.01_base,
20261128-180654_box_0.01_base_s1, 20261128-180653_box_0.01_base_s2, 20261128-175100_box_0.01_src,
20261128-180654_box_0.01_src_s1, 20261128-180655_box_0.01_src_s2. Uniform: 20261128-183404_uni_0.02_s0,
20261128-183409_uni_0.02_s1, 20261128-183410_uni_0.02_s2, 20261128-183153_uni_0.01_s0,
20261128-183157_uni_0.01_s1, 20261128-183357_uni_0.01_s2, 20261128-182255_uni_0.005_s0,
20261128-182259_uni_0.005_s1. Commit 39fd332 + uncommitted `variants.jl` (patch in the records),
`jobs_box_conv.txt` / `jobs_box_check.txt` (box: `coarsebc=true visc=morris eps=1e-6 psteq=true
split=hex`, `dx` = fine spacing, `srcgrad=true` for "src"; uniform: `ratio=1 refine=false visc=morris
eps=1e-6`), seeds 0-2 (uniform 0.005: 0-1), 4 threads each, SerialUpdate.
Result: L2 in %, t = 2 to 3, mean over seeds (spread max - min); net = box - uniform at the coarse
spacing:

| Coarse / fine | uniform coarse | box base | net base | box src | net src |
|---|---|---|---|---|---|
| 0.02 / 0.01 | 0.408 (0.008) | 0.908 (0.024) | +0.50 | 0.765 (0.008) | +0.36 |
| 0.01 / 0.005 | 0.128 (0.008) | 0.263 (0.010) | +0.135 | 0.207 (0.014) | +0.079 |
| observed order | 1.67 | | 1.9 | | 2.2 |

Uniform 0.005: 0.071 (0.000), order 0.85 from 0.01. Time evolution (mean per-sample L2 over
t = 0-1 / 1-2 / 2-3): box 0.02 base 0.86 / 0.93 / 0.91, src 0.70 / 0.77 / 0.76; box 0.01 base
0.241 / 0.256 / 0.261, src 0.190 / 0.202 / 0.206; uniform 0.02 0.36 / 0.38 / 0.41, uniform 0.01
0.125 / 0.124 / 0.126. The box error rises from t = 0-1 to 1-2 and is then flat; no growth.
The ratio box / uniform coarse stays about the same (base 2.2 -> 2.05, src 1.9 -> 1.6).
Conclusion: the net error of the box converges at about second order over these two levels, with
and without the gradient, faster than the uniform runs (measured, two levels; the third level
0.005 / 0.0025 waits for the user's decision). Caveat: the box size is fixed (half height 0.08 =
4 coarse spacings at 0.02), so at the coarse level the transition zone takes a larger part of the
box. The gradient removes 28 % (0.02) and 41 % (0.01) of the net error.
Relevant to E1: in E2 the added error converges at about second order and doesn't grow in time,
unlike the growth in E1 that doesn't converge; a difference in mechanism or in the number of
crossings (E2: one crossing).

## 2026-11-28 19:10: Does `conserve_momentum` (H4) change the box, or explain the low mass flux upstream?
Setup: 20261128-184007_box_0.01_base_cons, 20261128-184007_box_0.01_src_cons against
20261128-184007_box_0.01_base_x, 20261128-184007_box_0.01_src_x; commit dc9fde0 (= 39fd332 +
cherry-pick of 7f80207) + uncommitted `variants.jl` (option `conserve=true`, per-x outputs;
patch in the records), `jobs_box_x.txt`, box 0.01 / 0.005, seed 0, `xbudget=true`, 4 threads,
SerialUpdate. Check of the default: the seed-0 re-runs 20261128-185625_box_0.02_base_x,
20261128-185707_box_0.02_src_x, 20261128-184007_box_0.01_base_x, 20261128-184007_box_0.01_src_x and
the uniform runs `uni_*_x` give the same L2 to all digits as the runs before the cherry-pick (also
with `xbudget=true`).
Result: L2 base 0.2627 (without: 0.2624), src 0.2131 (without: 0.2080; seeds 0.200-0.214); net
against uniform 0.01 (0.128): base +0.135, src +0.085. Time evolution base 0.247 / 0.258 / 0.261,
src 0.189 / 0.197 / 0.211. Mass flux upstream (x = 0.05-0.25, XF lines): the particle velocities
carry 0.9-1.7 % too little and the refinement shifting carries +1.1 to +1.45 %, with and without
`conserve_momentum` (base 0.175: -1.51 / +1.45 without, -1.28 / +1.44 with). The deficit is in
the mass per bin, not in the velocity: upstream of the box there are 97.7-99.9 particles per
0.025 bin against 98.4-101.4 in uniform 0.01 (alternating with the lattice), while the
volume-weighted velocity error is +0.0007.
Conclusion: `conserve_momentum` changes neither the box error nor the mass flux upstream
(measured). The E1 mechanism (momentum drift by Eq. 37) is not present in E2: the open boundaries
fix the flow rate. The low flux of the particle velocities upstream is a lower particle number
density, and the refinement shifting moves the particles downstream (the shift of the positions,
not the velocity correction). H4 is refuted for E2.
Relevant to E1: none (E2 has inflow and outflow, so the drift that `conserve_momentum` removes
can't build up).

## 2026-11-28 19:20: Where along x does the box error arise, and what does the static operator error show (H1, H6)?
Setup: 20261128-184007_box_0.01_base_x, 20261128-184007_box_0.01_src_x, 20261128-185625_box_0.02_base_x,
20261128-185707_box_0.02_src_x, 20261128-185741_uni_0.02_x, 20261128-185755_uni_0.01_x,
20261128-185855_uni_0.005_x; commit dc9fde0 + uncommitted `variants.jl` (new outputs in the record:
`x_profile.csv` = L2 per x bin of 0.025, t = 2 to 3; `static_x.csv` = residual of pressure + viscosity
+ PST with the exact velocity and pressure on the particles at t = 3, in units of G, exact 0;
momentum budget `xbudget` averaged over t = 2 to 3), `jobs_box_x.txt`, seed 0, 4 threads, SerialUpdate.
Result:
- L2 per x (%), uniform 0.01 / box base / box src: x = 0.19: 0.121 / 0.152 / 0.147; 0.31 (entrance):
  0.121 / 0.293 / 0.169; 0.49: 0.129 / 0.277 / 0.204; 0.69 (exit): 0.142 / 0.281 / 0.242; 0.79:
  0.159 / 0.289 / 0.271. With the copied velocity the error jumps at the entrance (split). With the
  gradient there is no jump: the error rises steadily through the box (about 0.2 per unit x,
  uniform 0.01: about 0.04), and the exit (merge) adds no step.
- With the gradient, the mean error of the core improves through the box (xbudget, -63 -> +10 in
  1e-5 Umax from x = 0.225 to 0.775), so the rise is scatter and profile shape, not a mean shift.
  Decomposition (L2 %, bin bias / scatter): uniform 0.01 0.092 / 0.095, box src 0.147 / 0.147,
  box base 0.197 / 0.173.
- Static residual, core band |y - 0.2| < 0.08, interior 0.4 < x < 0.65 (mean, rms): uniform 0.02
  -0.003, 0.011; uniform 0.01 +0.002, 0.022; uniform 0.005 +0.002, 0.026; box 0.02 src -0.008,
  0.186 (base 0.159); box 0.01 src -0.000, 0.209 (base 0.258). The force noise of the refined
  arrangement is 8-10 times the uniform one and does not shrink from 0.02 to 0.01, while its mean
  is as small as uniform. Upstream of the box (0.2 < x < 0.225) the noise is 0.06-0.09 (coarse
  particles moved by the refinement shifting).
- Entrance and exit zones: the mean residual is up to ±0.4-0.8 G per bin, almost all from the
  PST momentum term (static), time averaged -0.16 G (base) and -0.11 G (src) at x = 0.325, of which
  -0.156 / -0.108 is the part left for a uniform velocity ("Galilean residual"). Integrated over the
  entrance, about -0.1 % Umax for a core particle; the snapshot integral changes sign between runs.
Conclusion: hypothesis (strong): with the gradient, the remaining excess is not made at the
crossing; it builds up in the time steps on the arrangement inside the box (light particles, mean
spacing 0.0043 instead of 0.005, mixed masses), whose SPH force noise is about 10 times that of the
uniform lattice and stays O(1) relative to G at both levels. The uniform Poiseuille runs keep an
almost perfect lattice (rows slide along the walls), so they never pay this error. This would make
the excess inherent (zeroth-order inconsistency of SPH on a disordered arrangement; the velocity
error it causes scales with the viscous time h^2 / nu, consistent with the second-order convergence
of the net error), and would explain why ratio 1 is worse than uniform in E2 but better in E1 (the
Taylor-Green vortex disorders the uniform lattice itself). Being tested: ratio 1 at three levels,
box with the gradient and without the refinement shifting.
Relevant to E1: same candidate as E1's 19:10 entry (the arrangement that the events leave): in E2 the
static force noise in the refined region is 8-10 times uniform and doesn't shrink with resolution,
while its mean is zero.

## 2026-11-28 19:31: Does the refinement shifting without splits (ratio 1, H5) converge, and does it disorder the lattice? (corrects part of 19:20)
Setup: 20261128-191029_rat1_0.02_x, 20261128-191028_rat1_0.01_x, 20261128-191029_rat1_0.005_x
(`ratio=1 coarsebc=true visc=morris eps=1e-6 psteq=true split=hex xbudget=true`: refinement on with
min = max spacing, the refinement shifting moves all particles every 10 steps, no splits),
20261128-191234_box_0.02_src_noshift, 20261128-191028_box_0.01_src_noshift (box, `srcgrad=true
off=shift toff=0`: no refinement shifting); uniform as in 19:20. Commit dc9fde0 + uncommitted
`variants.jl`, `jobs_order.txt`, seed 0, 4 threads, SerialUpdate.
Result: L2 % (bin bias / scatter), net against uniform at the same spacing:

| Spacing | uniform | ratio 1 | net ratio 1 | static noise box region, ratio 1 (uniform) |
|---|---|---|---|---|
| 0.02 | 0.407 (0.330 / 0.238) | 0.488 (0.423 / 0.242) | +0.081 | 0.021 (0.011) |
| 0.01 | 0.132 (0.092 / 0.095) | 0.179 (0.132 / 0.121) | +0.047 | 0.029 (0.022) |
| 0.005 | 0.071 (0.056 / 0.043) | 0.145 (0.115 / 0.088) | +0.074 | 0.049 (0.026) |

Time evolution ratio 1 0.005: 0.129 / 0.141 / 0.137. Profile (bias / Umax, wall to axis): ratio 1
0.01 +0.0018 ... -0.00118, ratio 1 0.005 +0.0001 ... -0.00118: the profile is flattened (axis too
slow, wall too fast) by the same amount at both spacings; uniform 0.005 is +0.0006 ... +0.0002.
L2 over x, ratio 1 0.005: 0.072 (x = 0.19), 0.093 (0.31), 0.137 (0.49), 0.182 (0.69), 0.212 (0.79)
against uniform 0.005 0.049 / 0.055 / 0.066 / 0.085 / 0.095: the error builds up along the channel.
Without the refinement shifting, the box breaks down: static noise 0.6-0.7 G in the box and 7-13 G
upstream (transition), L2 0.740 (0.02) and 0.316 (0.01); not usable as a control.
Conclusion: (1) The refinement shifting alone adds a profile error (a flattening, like extra
momentum diffusion) that does not converge from 0.01 to 0.005 (net +0.047 -> +0.074) (measured,
one seed each; seeds of uniform 0.01 differ by 0.008). (2) It keeps the lattice almost as ordered as
uniform (noise 0.02-0.05 G), so the force noise of 19:20 is not what makes this error: the 19:20
hypothesis (excess = noise of the disordered box arrangement) is at most part of the box excess,
not of the ratio-1 excess (refuted for ratio 1). (3) If the same floor holds in the box (the
refinement shifting also acts on all particles there), the net error of the box should stop
converging at the third level (prediction: net >= about 0.07 at 0.005 / 0.0025 with the gradient).
Being tested: refinement interval 20 and 40 at ratio 1 (per-call error?), signed mean v_y
(drift across the channel).
Relevant to E1: the refinement shifting without splits adds a non-converging profile error in E2;
E1 found its ratio-1 extra error converges at second order, so this is specific to the sheared,
open-channel flow or to a mean drift across it.

## 2026-11-28 19:50: Why doesn't the ratio-1 error converge? (H5)
Setup: 20261128-191029_rat1_0.005_x (interval 10), 20261128-193133_rat1_0.005_vy (repeat with the
signed mean v_y; identical L2 to all digits), 20261128-193133_rat1_0.005_int20,
20261128-193133_rat1_0.005_int40, 20261128-191028_rat1_0.01_x, 20261128-193133_rat1_0.01_int40;
uniform 20261128-185855_uni_0.005_x, 20261128-185755_uni_0.01_x. Commit dc9fde0 + uncommitted
`variants.jl`, `jobs_rat1.txt` (`ratio=1 coarsebc=true visc=morris eps=1e-6 psteq=true split=hex
xbudget=true interval=<n>`), seed 0, 4 threads, SerialUpdate.
Result: L2 % (bin bias), refinement calls after t = 2:

| Spacing | interval 10 | interval 20 | interval 40 | uniform |
|---|---|---|---|---|
| 0.005 | 0.145 (0.115), 132 calls | 0.096 (0.055), 66 | 0.064 (0.028), 34 | 0.071 (0.056) |
| 0.01 | 0.179 (0.132), 78 | – | 0.143 (0.088), 20 | 0.132 (0.092) |

Mean particle velocity away from the axis (ratio 1, 0.005, interval 10): +4 (wall bin) rising to
+20 (y = 0.08-0.12) and back to +4 (axis bin), in 1e-5 Umax; interval 20: +10 at mid height,
interval 40: +9. The flattening at the axis: -0.00118 / -0.00067 / -0.00019 Umax for interval
10 / 20 / 40.
Conclusion: the ratio-1 error is a per-call error: the bias halves with each halving of the number of
refinement calls (measured). Since the interval is counted in time steps and dt ~ h, the calls per
unit time double with each halving of the spacing, so the error doesn't converge. Mechanism
(hypothesis, consistent with the signs and the order of magnitude): every call moves particles
towards the axis on average (mass from the near-wall layer to the core), the time steps move them
back with a mean v_y away from the axis, and this v_y advects momentum from the core to the walls
(flattening). The shift and the time integration have different equilibria next to the walls; E1 has
no walls, which would explain why its ratio-1 error converges. Not yet shown: where the inward
shift comes from (wall particles in the kernel sum of Eq. 15, or the weight 2 m_b / (rho_a + rho_b)
with the density stratification near the walls). Being tested: the box with interval 20 and 40.
Relevant to E1: the refinement shifting makes an error per call in E2 (with walls); the interval
test of E1 (50 instead of 10: same error) says that's not so in E1.

## 2026-11-28 20:22: Which part of the refinement shifting makes the per-call error, and does the box need it? (corrects the mechanism of 19:50)
Setup: 20261128-200631_rat1_0.005_eq0, 20261128-200630_rat1_0.01_eq0, 20261128-200631_box_0.01_src_eq0,
20261128-200630_box_0.02_src_eq0 (`psteq=false`, i.e. Eq. 15 of Haftu et al. with m_b / rho_0 and
R = 0.24; otherwise as before), against the `psteq=true` runs of 19:20 / 19:31; interval runs
20261128-194950_box_0.01_src_int20, 20261128-194950_box_0.01_src_int40,
20261128-194950_box_0.02_src_int40, 20261128-194950_rat1_0.01_int20 (`jobs_interval.txt`, with a
wall band in the XY drift output). Commit dc9fde0 + uncommitted `variants.jl`, `jobs_eq0.txt`, seed 0,
4 threads, SerialUpdate.
Result: L2 % (static force noise in the box region, core, G):

| Run | psteq=true, interval 10 | psteq=false | uniform |
|---|---|---|---|
| ratio 1, 0.01 | 0.179 (0.029) | 0.125 (0.022) | 0.132 (0.022) |
| ratio 1, 0.005 | 0.145 (0.049) | 0.077 (0.041) | 0.071 (0.026) |
| box src, 0.02 / 0.01 | 0.765 (0.19) | 0.715 (0.56) | 0.407 |
| box src, 0.01 / 0.005 | 0.208 (0.21) | 0.242 (0.96) | 0.132 |

Ratio 1, 0.005, `psteq=false`: profile bias +0.0005 (wall) to +0.0002 (axis), as uniform; mean v_y
away from the axis at most +4.8e-5 Umax (with `psteq`: +20e-5). Box src with fewer calls
(interval 10 / 20 / 40): 0.01 / 0.005: 0.208 / 0.281 / 0.280; 0.02 / 0.01: 0.765 / - / 0.781;
ratio 1, 0.01: 0.179 / 0.165 / 0.143. Shift drift by band (ratio 1, 0.01, interval 20): the
refinement shifting moves particles away from the axis in all three bands on average (+10 to
+80e-5 Umax per unit time, noisy), the PST slightly towards the axis in the core.
Conclusion: (1) The per-call, non-converging profile error at ratio 1 comes from the
`pst_equilibrium=true` variant of the refinement shifting; with the original Eq. 15 ratio 1 is at
the uniform level at both spacings (measured). (2) Correction of 19:50: the refinement shifting does
not move particles towards the axis; both the shift and the mean v_y point away from it, the particle
distribution changes along the channel. The momentum carried by the mean v_y away from the axis
remains the consistent explanation of the flattening (hypothesis); the "inward shift / outward
return" loop is refuted. (3) In the box, `pst_equilibrium` is what keeps the refined arrangement
ordered (static noise 3-5 times lower), so neither variant removes the box excess: net src
+0.36 -> +0.079 with psteq, +0.31 -> +0.11 without (measured, one seed; seeds spread about 0.01).
The box excess is a sum of the disorder of the refined arrangement (both variants) and, with psteq,
the per-call error of the shifting. (4) Fewer refinement calls make the box worse (each call splits
and merges more at once), so the interval is no remedy for the box. Whether the box with psteq stops
converging at the third level (floor of the per-call error) is open; the third level with both
psteq variants would show it.
Relevant to E1: in E2 the pst_equilibrium variant of the refinement shifting makes a per-call error
in a flow with walls, while it is needed to keep the refined arrangement ordered.

## 2026-11-28 20:38: Is the per-call error the full convergence of the psteq shift? (H5)
Setup: 20261128-202338_rat1_0.005_it10, 20261128-202338_rat1_0.005_it30, 20261128-202338_rat1_0.01_it10
against 20261128-191029_rat1_0.005_x and 20261128-191028_rat1_0.01_x (100 iterations) and the uniform
runs of 19:20; commit dc9fde0 + uncommitted `variants.jl`, `jobs_iters.txt` (`ratio=1 coarsebc=true
psteq=true iters=<n>`), seed 0, 4 threads, SerialUpdate.
Result: L2 % (bin bias): 0.005: 10 it. 0.069 (0.042), 30 it. 0.065 (0.033), 100 it. 0.145 (0.115),
uniform 0.071 (0.056); 0.01: 10 it. 0.141 (0.095), 100 it. 0.179 (0.132), uniform 0.132 (0.092).
Axis bin bias at 0.005: +0.0000 / -0.0004 / -0.0012 Umax for 10 / 30 / 100 iterations.
Conclusion: the per-call error of ratio 1 comes from iterating the psteq shift to convergence
(measured; reproduces the reconstructed 0.129 of LIMITATIONS.md). Both shiftings use the same
neighbors (walls included) and weights, so this is not a mismatch in the code: the PST in the time
steps competes with the pressure, while 100 iterations move every particle to the equilibrium of
the PST alone, which next to the walls is not the equilibrium of the flow; the time steps move the
particles back (mean v_y away from the axis, flattening). In the box the opposite holds: fewer
iterations were worse there (with the gradient, LIMITATIONS.md, reconstructed: 30 it. 0.263,
10 it. 0.268, 100 it. 0.208), because the split and merged particles need the converged shift.
The refinement shifting moves all particles in every call, also the ones on the undisturbed
lattice far from the transition. Not a bug; a design property (hypothesis for a remedy, not tested:
shift only particles near refinement events, or with a weight that decays with the distance to them).
Relevant to E1: none (no walls, E1's ratio-1 extra error converges).

## 2026-11-28 21:05: Which operator term carries the static force noise in the box?
Setup: static_x.csv (spread per term, t = 3, core band, 0.4 < x < 0.65) of
20261128-194950_box_0.01_src_int20, 20261128-200631_box_0.01_src_eq0, 20261128-200630_box_0.02_src_eq0,
20261128-193133_rat1_0.005_vy; commit dc9fde0 + uncommitted `variants.jl`, one snapshot each.
Result (units of G; exact means: pressure +1, viscosity -1, PST 0): standard deviation of pressure /
viscosity / PST momentum term: box src 0.01 psteq (interval 20) 0.020 / 0.191 / 0.212; box src 0.01
psteq=false 0.015 / 0.067 / 0.849; box src 0.02 psteq=false 0.017 / 0.040 / 0.520; ratio 1 0.005
0.005 / 0.044 / 0.023. Means: pressure +1.000 to +1.007 in all; PST +0.44 (0.01) and +0.22 (0.02)
with psteq=false, -0.02 with psteq.
Conclusion: in E2 the noise of the refined arrangement is in the viscosity (Morris) and in the PST
momentum term, not in the pressure term, whose operator error for the exact (linear) pressure is
small (sd 0.02) (measured, single snapshots). Without psteq, the PST of the time steps works against
the arrangement of the refinement shifting in the box, and its momentum term has a systematic
mean of +0.2 to +0.4 G there.
Relevant to E1: in E2 the pressure operator error of the exact pressure is small (linear p); the
box noise is in viscosity and PST, so the E1 pressure-term source isn't seen here, as expected for
a linear pressure field.

## 2026-11-29 01:04: Does the pressure term depart from +1 where the light and intermediate particles sit (E1's density mechanism)?
Setup: existing outputs, no new runs: `static_x.csv` (pressure term with the exact pressure on the
particles at t = 3, core band, units of G, exact +1) and `x_profile.csv` (mean m / m_ref per x bin,
all heights, t = 2 to 3) of 20261128-185755_uni_0.01_x, 20261128-185707_box_0.02_src_x,
20261128-184007_box_0.01_src_x, 20261128-184007_box_0.01_base_x, 20261128-200631_box_0.01_src_eq0.
Result: uniform 0.01: +0.985 to +0.987 at all x (viscosity -0.984 to -0.987, they balance). Box src
0.01 / 0.005: +0.998 to +1.002 inside the box (0.36 < x < 0.68), peaks at the rims +1.023
(x = 0.3125, entrance, where m / m_ref is lowest, 0.62) and +1.017 (x = 0.6875, exit), dip +0.953
at x = 0.2375 (upstream edge of the graded zone). Box src 0.02 / 0.01: +1.003 to +1.013 inside,
+1.065 (entrance), +1.035 (exit). Base and psteq=false at 0.01: the same within 0.005.
Conclusion: the pressure term with the exact pressure departs from +1 by 2-7 % only in the thin
rims of the box where the split particles are lightest, and this shrinks by a factor of 2-3 per
level (measured, one snapshot per run). Integrated over the rim, it changes the velocity of a core
particle by about 0.01 % Umax, small against the box excess (0.08 points). So E1's mechanism
(pressure term through the summation-density error) is present in E2 only weakly, as expected for
a linear pressure field. Open: the per-particle density error and the share of intermediate masses
(0.5 to 1 coarse mass) in the box; the runs have no particle dumps and `mass_ratio` averages over
all heights, so this needs a run with `dump=` (not started, cores in use by the third level).
Relevant to E1: in E2 the pressure-term departure at the box rims is +2 % (0.01 level) and shrinks
with resolution; no particle-level density data yet.

## 2026-11-29 01:40: Does the error added by the refined box converge? (three levels, with and without psteq)
Setup: third level 20261128-233938_box_0.005_src_r2 (gradient, psteq=true),
20261128-233938_box_0.005_base_r2 (copied velocity, psteq=true), 20261128-233938_box_0.005_src_eq0_r2
(gradient, psteq=false), fine bound 20261128-233938_uni_0.0025_r2; `jobs_box_fine_r2.txt` (restart of
the runs 20261128-223224_*, which were killed by a session restart and have no results), commit
dc9fde0 + uncommitted `variants.jl` (patch in the records), seed 0, 4 threads each (uniform 8), 20
threads in total by the user's decision, SerialUpdate. The two cheaper levels: entries 18:36
(seeds 0-2) and 20:22 (psteq=false); uniform 0.005: 20261128-182255_uni_0.005_s0,
20261128-182259_uni_0.005_s1.
Result: L2 % (t = 2 to 3); net = box - uniform at the coarse spacing:

| Coarse / fine | uniform coarse | uniform fine | box base | net | box src | net | box src psteq=false | net |
|---|---|---|---|---|---|---|---|---|
| 0.02 / 0.01 | 0.408 | 0.128 | 0.908 | +0.50 | 0.765 | +0.36 | 0.715 | +0.31 |
| 0.01 / 0.005 | 0.128 | 0.071 | 0.263 | +0.135 | 0.207 | +0.079 | 0.242 | +0.11 |
| 0.005 / 0.0025 | 0.071 | 0.034 | 0.120 | +0.049 | 0.122 | +0.051 | 0.400 | +0.33 |
| observed order | | | | 1.9, 1.5 | | 2.2, 0.6 | | 1.5, -1.6 |

Third level: time evolution (mean per-sample L2, t = 0-1 / 1-2 / 2-3) base 0.119 / 0.127 / 0.119,
src 0.106 / 0.118 / 0.118, psteq=false 0.34 / 0.40 / 0.40, uniform 0.0025 0.074 / 0.041 / 0.031;
no growth. Bin bias / scatter: base 0.098 / 0.068, src 0.091 / 0.082. Pressure gradient
dp/dx / rho: base -0.2919, src -0.2911, psteq=false -0.2731 (exact -0.3; uniform 0.0025 -0.3017;
box 0.01 / 0.005 -0.2994). Static force noise in the box (core, G): 0.19 / 0.21 / 0.39 (src, psteq)
at the three levels; psteq=false 0.56 / 0.96 / 1.68. Box / uniform coarse: src 1.9 / 1.6 / 1.7.
Conclusion: (1) With psteq the net error of the box keeps shrinking over three levels, but the
convergence slows at the third level: with the gradient from +0.079 to +0.051 (order 0.6), copied
from +0.135 to +0.049 (order 1.5); the box stays 1.7 times the uniform run at the coarse spacing
(measured, one seed at the third level; the seeds at 0.01 / 0.005 spread 0.010-0.014 in L2, so
base and src at the third level are equal within the spread). (2) The gradient helps at the two
coarser levels (28 % and 41 % of the net error) and not at the third (measured, one seed). (3) The
third-level net error (+0.05) is the size of the ratio-1 per-call error at 0.005 (+0.074, entry
19:31), consistent with a floor of the psteq shift (hypothesis: a slope over two intervals only,
no fourth level). (4) psteq=false breaks down at the third level (net +0.33, pressure gradient 9 %
off, noise 1.7 G), so it is no alternative (measured). (5) The static force noise of the refined
arrangement rises with resolution (0.19 -> 0.39 G); the pressure gradient error of the box rises
from 0.2 % to 3 %.
Relevant to E1: in E2 the added error still shrinks over three levels but slows (+0.079 -> +0.051
with the gradient) and stays 1.7 times uniform; the force noise of the refined arrangement rises
with resolution, like E1's non-converging operator error.

## 2026-11-29 01:41: Final report
Setup: the entries above (run IDs there); commit dc9fde0 (= 1a17df5 + framework 39fd332 +
`conserve_momentum` 7f80207) + uncommitted `variants.jl` and job files in `dev/debug_poiseuille/`
(patch and script copy in every run record); measure: L2 of the log line of `variants.jl`, t = 2
to 3, in %; net = box - uniform at the coarse spacing.

**What we know**

Box convergence (refined box |x - 0.5| < 0.2, |y - 0.2| < 0.08, ratio 2, coarse walls and open
boundaries, psteq=true, θ = 0.5, 100 iterations; entry 01:40):

| Coarse / fine | uniform coarse | box copied | net | box gradient | net |
|---|---|---|---|---|---|
| 0.02 / 0.01 | 0.408 | 0.908 | +0.50 | 0.765 | +0.36 |
| 0.01 / 0.005 | 0.128 | 0.263 | +0.135 | 0.207 | +0.079 |
| 0.005 / 0.0025 | 0.071 | 0.120 | +0.049 | 0.122 | +0.051 |

- The added error shrinks over three levels but more slowly at the last step (order 1.9 / 1.5
  copied, 2.2 / 0.6 with the gradient); the box stays 1.6-1.9 times the uniform run at the coarse
  spacing. It doesn't grow in time at any level. Seeds at the two coarse levels spread 0.01-0.02.
- It is not a bug. No code defect was found; the parts are:
  1. **Copied child velocity** (H2): the jump at the box entrance; 28-41 % of the net error at the
     two coarse levels, removed by `split_velocity_gradient` (`src` = prototype within the spread,
     18:06). At the third level the gradient no longer changes the result (one seed).
  2. **Arrangement of the refined particles** (H6): with the gradient, the error is not made at the
     crossing but builds up in the time steps inside the box (no jump at the entrance, no step at
     the exit; 19:20). The static force noise there is 8-17 times uniform (depending on which uniform spacing is the reference) and rises with resolution
     (0.19 / 0.21 / 0.39 G), carried by viscosity and the PST momentum term; the pressure term
     (linear p) departs only at the rims (+2 % at 0.01, shrinking; 21:05, 01:04). The uniform
     Poiseuille runs keep a sliding lattice and never pay this.
  3. **Per-call error of the converged psteq shift** (H5): at ratio 1 (no splits) the refinement
     shifting flattens the profile by an amount per refinement call (interval 10 / 20 / 40 at 0.005:
     0.145 / 0.096 / 0.064, uniform 0.071), and the calls per unit time double per level, so it
     doesn't converge (+0.081 / +0.047 / +0.074). It comes from iterating the psteq shift to
     convergence (10 / 30 / 100 iterations: 0.069 / 0.065 / 0.145), next to walls (19:31-20:38). The
     third-level net error of the box (+0.05) is its size: a floor is likely, not proven.
- E1 and E2 share the mechanism class: the error builds up in the time steps on the arrangement
  the refinement leaves; the carrying term depends on the flow (E1 pressure through the density
  error, E2 viscosity, PST and the shift's per-call error near walls).

**Refuted**
- H4 for E2: `conserve_momentum` changes neither the error nor the 1.2 % low mass flux upstream,
  which is a lower particle number density (19:10); the open boundaries fix the flow rate.
- H1 as a crossing error in the narrow sense (with the gradient): no entrance jump, no exit step.
- The noise of the disordered arrangement as the cause of the ratio-1 error (ratio 1 keeps the
  lattice ordered; 19:31).
- "Inward shift, outward return" as the mechanism of the flattening (20:22).
- Fewer refinement calls as a remedy for the box (interval 20 / 40: 0.281 / 0.280 against 0.208).
- psteq=false as an alternative (breaks down at the third level: +0.33, dp/dx 9 % off).
- (Before: grading, splitting pattern, churn, walls, PST momentum term, shifting setting H3.)

**Open**
- Whether the box error reaches a floor (a fourth level or seeds at the third level).
- The per-particle density error and the share of intermediate masses in the box (E1's mechanism;
  needs a run with `dump=`).
- A remedy for part 3 (not tested): shift only particles near split and merge events, or weight the
  shift by the distance to them; for part 2, a merge rule or arrangement with fewer light particles
  (E1's conclusion as well).
- Why the pressure gradient of the box drifts at the third level (-0.291, 3 % off).

**Recommendation**
- Report the box error as a characterized limitation: it converges over three levels in E2 but
  slows, and stays 1.7 times uniform at the coarse spacing; it comes from the arrangement and the
  refinement shifting, not from a bug.
- `split_velocity_gradient`: use it (it conserves momentum, the prototype cost 0.2-0.4 % of the run
  time, removes about a third of the net error at the coarse levels, never clearly worse); don't present it as removing the
  error at fine resolution.
- `conserve_momentum`: not for E2 or E3 (open boundaries; no effect in E2).
- Shifting: keep `pst_equilibrium=true`, θ = 0.5, 100 iterations for E2 (fewer iterations or
  psteq=false make the box worse). For E3 (θ = 1, 20 iterations), expect a smaller per-call
  error near walls but a worse transition (H3 cross-test: +11-15 % in the E2 box); the refinement
  interval in steps sets how much the shift costs in flows with walls. Not tested in E3.
Relevant to E1: see the parts above; the remedy (arrangement or merge rule, local shifting) is
common to both.

## 2026-11-29 01:42: Addendum to the final report: which term carries the rise of the box noise?
Setup: `static_x.csv` (t = 3, core band, 0.4 < x < 0.65, units of G) of 20261128-194950_box_0.02_src_int40,
20261128-194950_box_0.01_src_int20 (the only runs at these levels with the spread per term; interval
40 / 20 instead of 10), 20261128-233938_box_0.005_src_r2, 20261128-233938_box_0.005_base_r2,
20261128-233938_box_0.005_src_eq0_r2, 20261128-233938_uni_0.0025_r2; no new runs.
Result: standard deviation pressure / viscosity / PST momentum term: box src 0.02 / 0.01: 0.022 /
0.106 / 0.285; 0.01 / 0.005: 0.020 / 0.191 / 0.212; 0.005 / 0.0025: 0.018 / 0.330 / 0.211 (base the
same: 0.018 / 0.323 / 0.226); uniform 0.0025: 0.004 / 0.052 / 0.011. Mean pressure term +1.009 /
+1.002 / +0.996. At the rims of the third level: +1.001 (entrance) and +1.007 (exit), against +1.023
and +1.017 at 0.01 / 0.005.
Conclusion: the rise of the box noise with resolution is in the viscosity term (0.11 -> 0.19 -> 0.33,
about 1/h at the last step), not in the pressure term, which stays at sd 0.02 and a mean within
1 % of +1, and whose departure at the rims shrinks (measured, one snapshot per run; the two coarse
levels from runs with interval 20 / 40). This is the zeroth-order inconsistency of the SPH Laplacian
(Morris) on the disordered refined arrangement, which grows like 1/h in units of G. So E1's cause
(density variation carried by the pressure term) is not what rises in E2. The 3 % error of the box
pressure gradient at the third level is not explained by the pressure operator (open).
Recommendation (adds to the final report): `pst_equilibrium=true` is required for the refined box:
with psteq=false the box breaks down at the third level (net +0.33, dp/dx 9 % off, PST noise
1.5 G with a mean of +0.8 G).
Relevant to E1: in E2 the rising operator noise is in the viscosity term, not the pressure term;
same class (operator error on the refined arrangement), different term.

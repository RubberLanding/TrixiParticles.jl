# Brief for the E1 session: error at the refinement transition in the Taylor-Green vortex

You are the **E1 session**. You work in the worktree `~/debug-tgv` (`/mnt/ssd/home/nschum25/debug-tgv`),
branch `refinement/debug-tgv`. A second session (**E2**) investigates the same kind of error in the
Poiseuille flow in `~/debug-poiseuille`. A coordinator session (`experiments-02`, worktree
`~/experiments`) keeps the central plan and the hypotheses. Written 2026-11-28.

## Restart, 2026-11-28 23:50 (read this first)

The session `debug-tgv-a2` went inactive after its entry of 22:44. Tasks 1 to 3 are done; task 4 is at the
term attribution (`FINDINGS_E1.md` 22:43). No E1 run is active. `r80_terms_s`
(`runs/20261128-210444_r80_terms_s`) finished at 23:02 and has no entry yet.

Next, in this order:
1. **Entry for `r80_terms_s`.** Evaluate it as in 22:43
   (`python3 dev/debug_tgv/compare_terms.py --late <r30, r40, r80, u80 term runs>`). The coordinator's
   reading, to check, not to copy: over [0.25, 1], growth +0.94 / +0.51 / +0.50 %/t at n = 30 / 40 / 80,
   pressure op +0.80 / +0.58 / +0.47, phases +0.33 / +0.23 / about 0, uniform 80 pressure op −0.18. So
   the pressure operator part hardly converges from n = 40 to 80, like the growth, and the events
   contribute nothing at n = 80. Say whether this supports the 22:43 hypothesis.
2. **Bug or inherent (the main question of task 4).** Propose to the user how to localize the
   pressure operator error on the arrangement the run builds up (the static test at t = 0 didn't show
   it), and run what the user agrees to. A possible way: a snapshot of the refined run at t = 0.5 or 1,
   the pressure term with an exact (linear and quadratic) p on it, against the same snapshot with equal
   masses and smoothing lengths. A non-zero error for a linear p would be a consistency defect of
   `pressure_acceleration_variable_h`.
   **Update (user, 2026-11-29 ~00:30):** after the static entry, E1 decides the follow-up itself and
   runs it right away (e.g. the reference density in the pressure term as an opt-in option, or a merge
   rule for the intermediate masses), without waiting for an OK. The rules below still hold
   (`src` changes opt-in and bit for bit identical when off, at most 16 threads, 32-47,96-111).
3. **Final report** within the time box (started 2026-11-28, 1 to 2 days).
4. After each entry, message the coordinator: the session in `~/experiments` (find its name with
   `ListAgents`; it changes when the session restarts, so don't rely on `experiments-02`).

Start queues **detached**, so that runs survive the session:
`setsid nohup bash dev/debug_tgv/queue.sh <jobs file> 16 > dev/debug_tgv/runs/_logs/<queue>.log 2>&1 < /dev/null &`.
E2 relaunches its third level (20 threads on 48-63,112-127); E1 stays on 32-47,96-111.

## Read first

1. This brief.
2. `HYPOTHESES.md` (same folder): what is known and refuted, in both experiments.
3. `dev/debug_tgv/README.md` in your worktree, from "Momentum drift in E1" to the end.
4. `FINDINGS_E2.md` (same folder): what the E2 session has found so far.

The shared folder is `/mnt/ssd/home/nschum25/experiments/experiments/transition/`.

## Thesis goal

The thesis implements particle refinement in TrixiParticles. The experiments should **quantify the
error the refinement adds, and show whether it converges**. Beating uniform runs is not required.
An error that is characterized well is a legitimate result, reported as a limitation.

**Measure** (`experiments/PLAN.md` on `refinement/experiments`, section 2): the reported value is the
net error against the uniform run at the coarse spacing, E_refined − E_uniform,coarse (global L2), with
its time evolution. Errors inside the box, per region, or against a control run (e.g. the separatrix
box) are diagnosis. Give the net error and its time evolution in every entry that has a refined run.

## What is known

E1 setup: `experiments/e1_tgv/run.jl` (`ViscosityMorris` with `epsilon=1e-6`,
`ShiftingHaftu(theta=1, max_iterations=20, pst_equilibrium=true)`, grading 1.2, refined box
[0.25, 0.65] x [0.20, 0.60], resolution ratio 2, fair start: relaxation 0.2 and reset at t = 0,
`SerialUpdate()`).

Full sweep, L2 global / box at t = 1, ratio refined / uniform at the outside spacing:
0.76 / 0.72 (n = 20), 1.13 / 1.49 (30), 1.11 / 1.20 (40), 2.42 / 2.93 (80). The refined error grows
about linearly with time (about 0.7%/t at n = 40 and 80) and hardly converges. The uniform error is
flat in time and converges.

Two causes so far:
1. **Momentum drift**, about half of the error at t = 1 (n = 20). Sources: the velocity correction of
   the refinement shifting (Eq. 37) and the average-pressure term. Opt-in fix `conserve_momentum`
   (`7f80207`).
2. **Fluid crossing the transition.** A box along the separatrices (no crossing) doesn't grow. With
   the drift removed, the error still grows. Mechanism open.

## Tasks, in this order

1. **Limitation note.** Write `experiments/e1_tgv/LIMITATIONS.md` in your worktree, as
   `experiments/e2_pipe_flow/LIMITATIONS.md` is for E2: the transition growth as a known limitation,
   with the sweep table and pointers to the evidence in `dev/debug_tgv/README.md`. Short; the README
   keeps the details.
2. **Copied child velocity (H2).** Cherry-pick `ace7011` (`split_velocity_gradient`, opt-in; it applies
   cleanly onto `refinement/debug-tgv`). Add an option to `dev/debug_tgv/drift_test.jl` and run n = 20
   and n = 30, with the drift kept (`drift=none`) and removed (`drift=all`). E2 found that this is about
   half of its box excess. The Taylor-Green vortex is a shear flow too.
3. **Refinement shifting without splits (H5).** A refined run at ratio 1 (refinement on, nothing to
   split), as E2 did: does the refinement shifting alone add error in E1?
4. **Mechanism of the crossing error (H1).** Measure the error that one crossing adds, at two
   resolutions (e.g. n = 20 and 40). Separate the entry (split) from the exit (merge), for example
   with a box where fluid only enters, or by attributing the error to the particles that were just
   split and just merged. The main question: **bug or inherent to the method?**

**Already done:** the cross-check of the shifting setting (H3). The coordinator ran n = 30 with the
E2 setting (θ = 0.5, 100 iterations): no change of the error or its growth, see `HYPOTHESES.md`. Keep
the E1 setting. For this, `drift_test.jl` got a `theta` option (default 1.0, the old behaviour).
The repeat of `r30_all` gave 1.73% instead of 1.70%, probably from `e51953d`, so differences under
about 0.05 points are noise in E1.

Stop a task when its question is answered. Don't optimize settings by the smallest L2 error: errors
cancel. Use the energy and momentum budgets to explain a change.

## Time box

1 to 2 days in total. Then write the final entry (see below), message the coordinator, and stop.
If you find early that the mechanism is the same as in E2, report it at once: the user then decides
whether one session continues alone.

## Reproducibility (before task 1)

Follow `experiments/REPRODUCIBILITY.md` on `refinement/experiments`
(`/mnt/ssd/home/nschum25/experiments/experiments/REPRODUCIBILITY.md`). In short:

- **First:** cherry-pick the framework commit from `refinement/experiments` (the commit that adds
  `experiments/common/provenance.jl`; find it with
  `git log refinement/experiments -- experiments/common/provenance.jl`). It also makes the harness
  write a run record for every experiment run. Then add `with_run(...)` from `provenance.jl` to
  `dev/debug_tgv/drift_test.jl` (and any other script you run for evidence, e.g. `momentum_budget.jl`), so that every run writes `dev/debug_tgv/runs/<run id>/run.toml` (commits, patch of
  uncommitted changes, environment, command, threads, metrics) and a line in
  `dev/debug_tgv/runs/INDEX.csv`. Put the update strategy and the seed into `parameters`. Check
  with one short run that the record is complete, and that results are unchanged.
- **Tiers:** runs that a conclusion in your findings rests on are tier 2; exploration is tier 3.
- **No runs from `/tmp` or a scratchpad** for anything you cite. Scripts go to `dev/debug_tgv/`,
  results to `dev/debug_tgv/runs/`. Particle dumps and VTK go to
  `~/archive/refinement-debug-tgv/<run id>/`, not into git.
- **Every findings entry cites run IDs** (the `id` in `INDEX.csv`), in the "Setup" line.
- **Report:** your final findings go into the report of the branch as short sections
  (question, the 2-3 numbers, run IDs, decision), as described in `REPRODUCIBILITY.md`, "Reports".
- Evidence from before 2026-11-28 has no run records. The old scratchpads are copied to
  `~/archive/legacy-scratch/` (by worktree and session).

## Shared files and communication

- **You write only `FINDINGS_E1.md`.** Add entries at the end, don't rewrite old ones (correct them
  with a new entry). Never edit `FINDINGS_E2.md`, `HYPOTHESES.md` or the briefs.
- **Entry format:**

  ```
  ## YYYY-MM-DD HH:MM: <question>
  Setup: run IDs (from INDEX.csv), commit, script and options, seeds, threads
  Result: numbers
  Conclusion: ... (measured | hypothesis | refuted)
  Relevant to E2: one sentence, or "none"
  ```

- **Messages** (`ListAgents`, then `SendMessage`). The E2 session runs in `~/debug-poiseuille`; its
  name starts with `debug-poiseuille`. The coordinator is `experiments-02`. Messages are pointers,
  the findings file is the record, e.g. "see FINDINGS_E1.md, entry 2026-11-28 15:10: the split
  velocity gradient removes the growth at n = 30". Send one to E2 and to the coordinator when:
  - an entry's "Relevant to E2" line is not "none",
  - you commit a `src` change that E2 might need (give the hash),
  - you finish.
- **Read `FINDINGS_E2.md`** at the start, before each new hypothesis, and before your final entry.
- On start, write the name of your session at the top of `FINDINGS_E1.md`.

## Rules

- **Code changes in `src`:** only opt-in options, off by default, and bit for bit identical when off
  (check this with one run). Add a test as for `conserve_momentum`. A change E2 needs is committed on
  your branch, and E2 cherry-picks it by hash.
- **Git:** commit only when the user asks, never push, no `Co-Authored-By` line. Don't touch
  `refinement/experiments` or `refinement/benchmark`.
- **The worktree has uncommitted changes:** the E1 rewrite to the thesis plan (`run.jl`,
  `postprocess.jl`, `tgv_quantities.jl`, `postprocess_util.jl`, `momentum_budget.jl`, the README) and
  the untracked `dev/debug_tgv/drift_test.jl`. Don't discard them. Ask the user whether to commit them
  before the cherry-pick.
- **Runs:** at most 16 threads in total for this session (the machine has 128 cores and is shared with
  other users and with E2). `SerialUpdate()` for every run that is compared (`ParallelUpdate()` changes
  the particle count between runs). 2 to 3 seeds where a difference is small. Wall times are not
  reported.
- Environment: `run/` in the worktree, local PointNeighbors `4842a89`, Julia 1.13.4
  (see "Reproduce" in the README).

## Final entry

`## YYYY-MM-DD HH:MM: Final report` with four parts: what we know, what is refuted, what is open,
recommendation (including whether E1 needs `split_velocity_gradient`, `conserve_momentum` or another
shifting setting in the thesis runs). Then message the coordinator and E2.

# Brief for the E2 session: error at the refinement transition in the Poiseuille flow

You are the **E2 session**. You work in the worktree `~/debug-poiseuille`
(`/mnt/ssd/home/nschum25/debug-poiseuille`), branch `refinement/debug-poiseuille`. A second session
(**E1**) investigates the same kind of error in the Taylor-Green vortex in `~/debug-tgv`.
A coordinator session (`experiments-02`, worktree `~/experiments`) keeps the central plan and the
hypotheses. Written 2026-11-28.

## Restart, 2026-11-28 23:50 (read this first)

The session `debug-poiseuille-4a` went inactive; at about 22:56 its background task was killed (a
Claude Code restart), and with it the four runs of the third level (`jobs_box_fine.txt`, started 22:32): their logs end at
`signal 15: Terminated` during compilation, and there are no results or `INDEX.csv` lines. Don't use the
run folders `runs/20261128-223224_*`.

Next, in this order:
1. **Relaunch the third level**, unchanged (`jobs_box_fine.txt`, 20 threads, the user's decision),
   **detached**, so that the runs survive the session:
   `setsid nohup dev/debug_poiseuille/run_jobs.sh dev/debug_poiseuille/jobs_box_fine.txt 4 > dev/debug_poiseuille/logs/queue_box_fine.log 2>&1 < /dev/null &`
   Check with `ps` that four `variants.jl` processes run on 48-63,112-127.
2. While it runs: draft the final entry (see the end of this brief) from the entries up to 21:05,
   with the box table ready for the third level.
3. When it's done: the entry for the third level (net box error over three levels, with and without
   `pst_equilibrium`, converges or floor, time evolution), then the final report.
4. After each entry, message the coordinator: the session in `~/experiments` (find its name with
   `ListAgents`; it changes when the session restarts, so don't rely on `experiments-02`).

New from E1 since 21:05 (`FINDINGS_E1.md` 22:42 to 22:44): the refined error in E1 doesn't converge
(net +0.30 / +0.55 points at n = 60 / 80); the growth is carried by the pressure operator error on the
arrangement crossing fluid leaves; churn (`max_mass_factor`) is refuted at n = 20.

## Read first

1. This brief.
2. `HYPOTHESES.md` (same folder): what is known and refuted, in both experiments.
3. `experiments/e2_pipe_flow/LIMITATIONS.md` in your worktree, mainly "Velocity of the new particles"
   and "Refined box with coarse walls and open boundaries".
4. `dev/debug_poiseuille/README.md` (the scripts) and the options at the top of
   `dev/debug_poiseuille/variants.jl`.
5. `FINDINGS_E1.md` (same folder): what the E1 session has found so far.

The shared folder is `/mnt/ssd/home/nschum25/experiments/experiments/transition/`.

## Thesis goal

The thesis implements particle refinement in TrixiParticles. The experiments should **quantify the
error the refinement adds, and show whether it converges**. Beating uniform runs is not required.
An error that is characterized well is a legitimate result, reported as a limitation.

**Measure** (`experiments/PLAN.md` on `refinement/experiments`, section 2): the reported value is the
net error against the uniform run at the coarse spacing, E_refined − E_uniform,coarse (total error of
the evaluated channel), with its time evolution. Errors inside the box, per x bin, or against a control
run (e.g. ratio 1, exact child velocity) are diagnosis. Give the net error and its time evolution in
every entry that has a refined run.

## What is known

The E2 series refined at the walls (`fixed`: hexagonal splitting, fine start, `ViscosityMorris` with
`epsilon=1e-6`, `ShiftingHaftu(pst_equilibrium=true)` with the defaults θ = 0.5 and 100 iterations)
converges with order 0.8 to 1, but its error mixes the coarse core with the refinement.

The clean measurement of the added error is the **refined box** (`coarsebc=true` in `variants.jl`):
walls, open boundaries and fluid at 0.01, the fluid in |x - 0.5| < 0.2, |y - 0.2| < 0.08 refined to
0.005. Total error for t = 2 to 3: 0.270 (seeds 0.272, 0.272), uniform 0.01 0.130, uniform 0.005
0.068. The error jumps where the flow enters the box and stays flat behind it. It doesn't grow in
time. About half of the excess is the copied child velocity: 0.208 / 0.203 with the prototype
gradient (`splitgrad=1`). The rest (1.6x uniform 0.01) is not explained. **The box exists at one
level only**, and it was never run with `split_velocity_gradient` from `src` (`ace7011`); the
prototype evaluates the kernel at the mean smoothing length.

## Tasks, in this order

1. **Convergence of the box.** Add an option to `variants.jl` that uses
   `ParticleRefinement(split_velocity_gradient=true)` from `src`, and check it against the prototype
   at 0.01 / 0.005. Then run the box at three levels: 0.02 / 0.01, 0.01 / 0.005 and 0.005 / 0.0025,
   with and without the gradient, plus the uniform runs at each coarse and fine spacing (0.02 to
   0.0025). Use 2 to 3 seeds at the two cheaper levels. Time one step of the finest level first and
   tell the user the estimate before starting it. This task answers the thesis question for E2,
   whatever the mechanism is, so finish it before task 3.
2. **Momentum conservation (H4).** Cherry-pick `7f80207` (`ShiftingHaftu(conserve_momentum=true)`,
   opt-in; it applies cleanly onto `refinement/debug-poiseuille`) and run the box at 0.01 / 0.005.
   E1 found that the velocity correction of the refinement shifting (Eq. 37) drifts momentum. Does it
   explain the 1.2% too low mass flux upstream of the box?
3. **Mechanism of the remaining crossing error (H1, H6).** How does the jump at the box entrance
   scale with resolution? Does the error arise at the entrance (split) or at the exit (merge)?
   Is it the arrangement of the light particles at the entrance (H6)? The grading is already
   refuted (spacing ratio 2: 0.272). The main question: **bug or inherent to the method?**

**Already done:** the cross-check of the shifting setting (H3). The coordinator ran the box at
0.01 / 0.005 with the E1 and E3 setting (θ = 1, 20 iterations): 0.291 instead of 0.262 without the
gradient, 0.234 instead of 0.204 with the prototype gradient (+11 / +15%), see `HYPOTHESES.md`. Keep
the E2 setting. The committed `variants.jl` reproduces the old log `box_0.005` exactly (L2 0.00262,
at 4 threads with an environment pointing to your worktree). Note that this L2 of the log line
differs from the "total" of `LIMITATIONS.md` (0.270): use one measure throughout and say which.

Stop a task when its question is answered. Don't optimize settings by the smallest L2 error: errors
cancel. Use the momentum budget (`xbudget`) to explain a change.

**Not in scope:** the wall velocity extrapolation (not specific to the refinement), the fine wall
layer (avoided by the fine start), the resolution ratio (needs a flow with a local feature, E3), the
refined-at-the-walls run at 0.005 / 0.0025 (about 5 h, the series already has three levels).

## Time box

1 to 2 days in total. Then write the final entry (see below), message the coordinator, and stop.
If you find early that the mechanism is the same as in E1, report it at once: the user then decides
whether one session continues alone.

## Reproducibility (before task 1)

Follow `experiments/REPRODUCIBILITY.md` on `refinement/experiments`
(`/mnt/ssd/home/nschum25/experiments/experiments/REPRODUCIBILITY.md`). In short:

- **First:** cherry-pick the framework commit from `refinement/experiments` (the commit that adds
  `experiments/common/provenance.jl`; find it with
  `git log refinement/experiments -- experiments/common/provenance.jl`). It also makes the harness
  write a run record for every experiment run. Then add `with_run(...)` from `provenance.jl` to
  `dev/debug_poiseuille/variants.jl` (and any other script you run for evidence), so that every run writes `dev/debug_poiseuille/runs/<run id>/run.toml` (commits, patch of
  uncommitted changes, environment, command, threads, metrics) and a line in
  `dev/debug_poiseuille/runs/INDEX.csv`. Put the update strategy and the seed into `parameters`. Check
  with one short run that the record is complete, and that results are unchanged.
- **Tiers:** runs that a conclusion in your findings rests on are tier 2; exploration is tier 3.
- **No runs from `/tmp` or a scratchpad** for anything you cite. Scripts go to `dev/debug_poiseuille/`,
  results to `dev/debug_poiseuille/runs/`. Particle dumps and VTK go to
  `~/archive/refinement-debug-poiseuille/<run id>/`, not into git.
- **Every findings entry cites run IDs** (the `id` in `INDEX.csv`), in the "Setup" line.
- **Report:** your final findings go into the report of the branch as short sections
  (question, the 2-3 numbers, run IDs, decision), as described in `REPRODUCIBILITY.md`, "Reports".
- Evidence from before 2026-11-28 has no run records. The old scratchpads are copied to
  `~/archive/legacy-scratch/` (by worktree and session).

## Shared files and communication

- **You write only `FINDINGS_E2.md`.** Add entries at the end, don't rewrite old ones (correct them
  with a new entry). Never edit `FINDINGS_E1.md`, `HYPOTHESES.md` or the briefs.
- **Entry format:**

  ```
  ## YYYY-MM-DD HH:MM: <question>
  Setup: run IDs (from INDEX.csv), commit, script and options, seeds, threads
  Result: numbers
  Conclusion: ... (measured | hypothesis | refuted)
  Relevant to E1: one sentence, or "none"
  ```

- **Messages** (`ListAgents`, then `SendMessage`). The E1 session runs in `~/debug-tgv`; its name
  starts with `debug-tgv`. The coordinator is `experiments-02`. Messages are pointers, the findings
  file is the record, e.g. "see FINDINGS_E2.md, entry 2026-11-28 15:10: the entrance jump halves from
  0.01 to 0.005". Send one to E1 and to the coordinator when:
  - an entry's "Relevant to E1" line is not "none",
  - you commit a `src` change that E1 might need (give the hash),
  - you finish.
- **Read `FINDINGS_E1.md`** at the start, before each new hypothesis, and before your final entry.
- On start, write the name of your session at the top of `FINDINGS_E2.md`.

## Rules

- **Code changes in `src`:** only opt-in options, off by default, and bit for bit identical when off
  (check this with one run). Add a test as for `split_velocity_gradient`. A change E1 needs is
  committed on your branch, and E1 cherry-picks it by hash.
- **Git:** commit only when the user asks, never push, no `Co-Authored-By` line. Don't touch
  `refinement/experiments` or `refinement/benchmark`. Results go to `experiments/e2_pipe_flow/results`
  or a new folder in `dev/debug_poiseuille/`; particle dumps are not committed.
- **Runs:** at most 16 threads in total for this session (the machine has 128 cores and is shared with
  other users and with E1). `SerialUpdate()` for every run that is compared (`ParallelUpdate()` changes
  the particle count between runs). Wall times are not reported, except the estimate for the finest
  level.
- Environment: as for the earlier E2 runs (`dev/debug_poiseuille/README.md`), local PointNeighbors
  `4842a89`.

## Final entry

`## YYYY-MM-DD HH:MM: Final report` with four parts: what we know (including the box convergence table),
what is refuted, what is open, recommendation (including whether the thesis runs need
`split_velocity_gradient`, `conserve_momentum` or another shifting setting). Then message the
coordinator and E1.

# Reproducibility of the experiments and investigations

How results, decisions and their evidence are stored, on every refinement branch (the thesis
experiments on `refinement/experiments`, the debug branches `refinement/debug-*`).
Agreed 2026-11-28. The plan and the decision log are in `PLAN.md`.

## Purpose

Two questions must be answerable for every result the thesis or a decision rests on:
1. **Why** was something decided? Which runs and numbers was it based on?
2. **How** can those runs be repeated? Which code, environment, script and options?

The chain is always the same:

```
PLAN.md, decision log  →  report section  →  run IDs  →  run.toml  →  run it again
(one line per decision)   (question, the 2-3      (INDEX.csv)  (commit, patch,
                           numbers, decision)                    environment, command)
```

## Tiers

Not every run needs the same care.

| Tier | What | What is kept |
|---|---|---|
| **1: thesis numbers** | every number in a figure or table of the thesis | everything of tier 2, from the frozen commit, plus a row in `PROVENANCE.md` and the result files committed or archived |
| **2: evidence for a decision** | the runs a decision rests on (e.g. Morris instead of Adami, hexagonal splitting with a fine start, the shifting setting) | a run record (`run.toml`), the metrics (small text files), the log; no dumps or VTK in git |
| **3: exploration** | everything else | the findings entry or the log line; files may be deleted |

A tier 3 run that a decision ends up resting on becomes tier 2. If it has no run record, it is run
again with one, or its evidence is marked "reconstructed" (see "Before this framework").

## Layout (the same on every branch)

```
experiments/PLAN.md            entry point: plan and decision log (each decision → report section, run IDs)
experiments/PROVENANCE.md      tier 1: figure or table → run IDs, frozen commit
experiments/REPRODUCIBILITY.md this file
experiments/common/            shared code, including provenance.jl
experiments/<eN>/              a thesis experiment: run.jl, postprocess.jl, LIMITATIONS.md (report)
  results/<profile>/<run>/     written by the harness: summary.json, metrics.csv, run.toml, ...
  results/<profile>/INDEX.csv  one line per run (written by the harness)
experiments/transition/        coordination of the E1/E2 time boxes (briefs, findings, hypotheses)
dev/<topic>/                   an investigation (debug_tgv, debug_poiseuille, ...)
  README.md                    report: question → finding → decision; each claim cites run IDs
  *.jl, *.py, *.sh             scripts, committed
  runs/<run id>/               tier 2 runs: run.toml, metrics, log (committed)
  runs/INDEX.csv               one line per run (written by provenance.jl)
~/archive/<branch>/<run id>/   large raw data (VTK, dumps, long runs), outside git, with SHA256SUMS
~/archive/legacy-scratch/      copies of the old /tmp scratchpads (see "Before this framework")
```

Results of runs from before this framework stay where they are (`dev/debug_tgv/results/`,
`experiments/e2_pipe_flow/results/`). New runs use the layout above.

## Run records (`experiments/common/provenance.jl`)

Every run that can become tier 2 writes a run record. Don't write it by hand: the helper collects
everything automatically, so it doesn't depend on discipline.

- **Thesis experiments:** the harness (`run_case`) does it for every run. Runs of the `full`
  profile are tier 1, the others tier 3.
- **Investigation scripts** add it once:

  ```julia
  include(joinpath(<path to experiments/common>, "provenance.jl"))

  with_run(joinpath(@__DIR__, "runs"), name; parameters=cfg, tier=2,
           main_metric="l2_t1") do record
      # the run; write metrics and logs to record.directory
      return Dict("l2_t1" => ..., "l2_box_t1" => ...)   # the metrics
  end
  ```

`run.toml` contains:
- for TrixiParticles, PointNeighbors and the script's repository: commit, branch, whether it is
  dirty, the modified files and the untracked code;
- `diff_<role>.patch` with the uncommitted changes of each dirty repository;
- a copy of the script (and of `copy_files`, e.g. an example or an untracked included file);
- the environment: `Project.toml` and `Manifest.toml`, stored once per hash in `environments/`;
- the command line (`ARGS`), working directory, Julia version, threads, host;
- start, end, wall time, status (`done` or `failed`), the parameters, the tier and the metrics.

Thread count and update strategy matter for refined runs. Put the update strategy into
`parameters`.

## Reports

A report is the `README.md` of an investigation or the `LIMITATIONS.md` of an experiment.
**One section per question or decision**, short:

```
## <Question> (YYYY-MM-DD)
Finding: one or two sentences, with the 2-3 numbers it rests on.
Evidence: run IDs (or result folders), the commit of the script.
Decision: what follows, or "none". Refuted alternatives in one line each.
```

The details stay in the runs. Later findings that correct a section get a new dated section that
names the one it corrects; the old one stays.

The findings files of the time boxes (`transition/FINDINGS_*.md`) follow the same rule: each
entry cites run IDs.

## Decision log

`PLAN.md`, section "Decision log": one line per decision, with a pointer to the report section
and, where there are any, the run IDs. Decisions without runs (a choice, e.g. `SummationDensity`
everywhere) say so.

## Rules

1. **No tier 2 run from `/tmp` or another scratchpad.** Scratchpads are cleared. Scripts live in
   `dev/<topic>/`, results in `dev/<topic>/runs/`.
2. **Commit a script before its tier 2 runs** where possible. If it isn't committed, the patch and
   the copy in the run record still allow repeating the run. Files the script includes that are
   untracked go into `copy_files`.
3. **Large data** (VTK, particle dumps, the E3 reference) goes to `~/archive/<branch>/<run id>/`
   with a `SHA256SUMS` and is referenced from the report. Not into git.
4. **Tier 1** runs from the frozen commit, as a frozen copy (`git archive`, as in `~/e3_reference`),
   so that changes in a worktree can't affect a running job. `PROVENANCE.md` has one row per figure
   or table: run IDs, frozen commit, postprocessing script.
5. **Claude's notes** (the memory files) are not a store of evidence. Everything a decision rests
   on is in the reports, the runs and the decision log.

## Not kept

Particle dumps and VTK of tier 2 and 3 runs, prose per run, repetitions of old evidence that no
decision questions.

## Before this framework

Runs before 2026-11-28 have no run record. Their evidence is:
- the result folders and logs committed on the debug branches (the commit that added them gives the
  code version, the options are in the logs or in `jobs.txt`);
- the old scratchpads of the Claude sessions, copied on 2026-11-28 without particle dumps and VTK to
  `~/archive/legacy-scratch/<worktree>/<session>/` (591 MB, `SHA256SUMS`, `ARCHIVED_AT`). They contain
  logs, job lists, script versions (e.g. the E2 prototype `v8.jl`, `v9.jl`) and frozen code copies
  (`frozen/`).

In the decision log, evidence from this time is marked **reconstructed**: commit and command were
inferred, not recorded. It is run again with a run record only if a decision is questioned or the
result feeds a thesis number.

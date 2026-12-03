# Coordinator log: E1-E3 (`refinement/experiments`)

What is happening in the coordinator. Append-only, newest entry at the bottom. The entry format is in `~/shared-rules/AGENTS.md`, "Records". The plan and the central decision log are in `PLAN.md`. Work before 2026-12-02 is recorded in `PLAN.md` (section 8, decision log), in `transition/` and in the git history.

## 2026-12-02 15:03 · 371bac1e · Shared rules for all workspaces
Did: set up `~/shared-rules/` (rules, `INDEX.md`, the shared `REPRODUCIBILITY.md`, `README.md`), loaded through the symlink `~/AGENTS.md`. This worktree's AGENTS.md files point to it, `experiments/REPRODUCIBILITY.md` is now a pointer, and this log is started. A `CLAUDE.md` anywhere under `~` stops Claude Code from loading the AGENTS.md files.
Runs: none
Result: new sessions load the shared rules and their workspace's AGENTS.md (checked with `claude -p` in ~/experiments and ~/debug-vortex-street). The other workspaces convert their own records (prompt drafted for the user)
For: all topics

## 2026-12-02 15:17 · 371bac1e · Who owns E3, and the run folders
Did: decided with the user that `e3_vortex_street` stays the coordinator's topic and `~/debug-vortex-street` gets its own topic `debug_vortex_street` (records in `dev/debug_vortex_street/`, to be created by that session), like `debug_tgv` for E1. Added "Run folders" to the shared rules: `~/e3_reference` belongs to `debug_vortex_street`, `~/e3_shift` to `debug_shift`. Added the rule that sessions edit only their own block of `INDEX.md`, with the Edit tool
Runs: none
Result: `~/shared-rules/INDEX.md` and `AGENTS.md` updated; the E3 code still comes back to this branch as in `PLAN.md` section 3
For: debug_vortex_street, debug_shift

## 2026-12-02 15:48 · 371bac1e · Keep the records off public remotes; reproduction repository
Did: found that the fork `github.com/RubberLanding/TrixiParticles.jl` and `github.com/RubberLanding/refinement-benchmarks` are public. The fork holds no records yet (last pushes Nov 19-23); the benchmarks repo holds its plan and results, pushed up to 4 commits before `a8c863c`. Installed a `pre-push` hook in the shared git directory that refuses commits touching records for the GitHub remotes (tested: `experiments`, `debug-tgv`, `debug-shift` refused; `benchmark`, `gpu-compat`, `main` pass), and one in the benchmarks repo that refuses every push to GitHub. Removed the upstream of `refinement/experiments` and `refinement/debug-tgv`. Added the "Git" section to the shared rules, item 10 (reproduction repository) to `PLAN.md` section 5, and two lines to the decision log
Runs: none
Result: no accidental push can publish records. Open: make `refinement-benchmarks` private (user, on GitHub), the private backup remote, the paths in public run records (later)
For: benchmarks, all topics

## 2026-12-02 15:55 · 371bac1e · Backup remote
Did: added the remote `backup` = `github.com/RubberLanding/refinement-backup` (private, created by the user) to the shared git directory. `remote.pushDefault=backup`, `refinement/main` keeps pushing to `origin`. The pre-push hook now matches exactly the public fork and `trixi-framework`
Runs: none
Result: Claude's shell has no GitHub login, so the user does the first push from VS Code's terminal. `refinement-benchmarks` was still public at 15:50; its push block stays
For: all topics

## 2026-12-02 16:18 · 371bac1e · Three E3 decisions from S1
Did: recorded the user's decisions from `debug_shift` in the decision log and in `PLAN.md` section 5: E3 θ = 1 / 20 (item 6 closed); setting I in E3, F as a valid alternative in the thesis text only; cell capacity factor 4 -> 7 (new item 11). Checked the cited report sections, log entries and `f_crash_check.py` on `refinement/debug-shift`, and the constant (`src/refinement/refinement.jl:148` here, `:137` on `refinement/benchmark`)
Runs: none; waiting for `~/e3_shift/capF` (factor 7) to pass t ≈ 18
Result: pending. Then: change the constant here, `--profile=check` of E1 and E2 (expected bit for bit), port to `refinement/benchmark`
For: debug_shift, e3_vortex_street, benchmarks

## 2026-12-02 17:58 · 371bac1e · Cell capacity factor 7: change and checks
Did: set `REFINEMENT_POINTS_PER_CELL_FACTOR` to 7 (17:43, with docstring and test; capacity test 15/15 in the `run/` environment). Checks with `--profile=check`, cores 0-11: E1 refined against the existing run of 2026-12-01 17:38 (same `src` `a9a93d9`, same `run.jl`; moved to `cap4_refined_n40_80`); E2 box: a new run with factor 4 (17:36, now `cap4_box_max0.01_min0.005`), then factor 7, queued by `results/check/cap7_after_cap4.sh`. The older E2 check (commit `1518006`) moved to `run2_box_max0.01_min0.005`. S1 reported capF: F with factor 7 reached t = 20, identical up to the crash point (item 11). The E3 reference ended at 17:32 (seg02, retcode Success)
Runs: E1 `results/check/refined_n40_80` (factor 7), E2 `results/check/cap4_box_max0.01_min0.005` and `box_max0.01_min0.005` (factor 7)
Result: pending (E1 and E2 factor 7 end around 18:05 and 18:15)
For: debug_shift, debug_vortex_street, benchmarks

## 2026-12-02 17:59 · 371bac1e · Factor 7 changes no E1 or E2 result
Did: compared the check runs with factor 4 and 7 (metrics without wall time and memory, `summary.json`, all other output CSVs; each run's stored patch confirms its factor)
Runs: E1 `20261201-173852` against `20261202-174345`; E2 `20261202-173609` against `20261202-174740`
Result: identical bit for bit (E1 49 rows, E2 301 rows). Open: commit the code change, port to `refinement/benchmark`
For: benchmarks, debug_vortex_street

## 2026-12-03 18:15 · 4723605d · Commit the factor 7 and the E1/E2 drivers; evaluate the E1 A/B of item 9
Did: committed the cell capacity factor 7 (`febfd14`, src + test) and the Poiseuille example (`4c225b6`), each as package code; the E1/E2 drivers, their check results and these records separately. Moved the 20 `grid_t*.csv` of `e1_tgv/results/check` (127 MB) to `~/refinement/archive/refinement-experiments/<run id>/` with `SHA256SUMS` (verified). Port of the factor to `refinement/benchmark` postponed (user). Read the two untracked A/B copies of item 9 against the final-settings check
Runs: none; read `20261201-173852` (final settings) and the A/B runs `20261201-175736` in `e1_tgv_ab_t05_nocons/` and `e1_tgv_ab_t1_cons/`
Result: θ = 1 / 20 in E1: velocity box −0.18 pp, pressure box +0.8 pp against 0.5 / 100 (one run each); `PLAN.md` section 5, item 9. Next: the freeze prerequisites (item 10 export, E3's src needs)

## 2026-12-03 18:42 · 4723605d · Freeze F1, export it, verify the export, start the final E2 runs
Did: user decided two frozen commits (F1 for E1/E2 now, F2 later for E3 and the benchmarks) and a PointNeighbors copy in the export (decision log). Wrote `experiments/export_reproduction.sh`; fixed `common/provenance.jl` for runs whose repositories are one repository (it failed in the export). F1 = `6294d22`, exported as `b3a6a13` to the run folder `~/refinement/investigations/e12_final/code` (`README.md` there). Updated the E3 plan (section 4, "Road to F2")
Runs: checks from the export, 4 threads: E2 `20261203-182327_box_max0.01_min0.005` (cores 0-3), E1 `20261203-182325_refined_n40_80` (cores 4-7). E2 `--full` started 18:25 in six processes on cores 8-31,64-67,72-95 (PIDs 3447556, 3447571, 3447586, 3447601, 3447616, 3447631; output `e12_final/code/experiments/e2_pipe_flow/results/full/`)
Result: both checks bit for bit equal to `20261202-174740` (E2) and `20261202-174345` (E1); E2 full: 5 of 13 runs done at 18:38. E1 full waits for the user's confirmation of θ in E1 (section 5, item 9)

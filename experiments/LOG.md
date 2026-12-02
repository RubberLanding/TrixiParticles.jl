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

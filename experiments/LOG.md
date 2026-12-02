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

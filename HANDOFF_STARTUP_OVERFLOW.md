# Handoff: tree cell list overflow during refinement startup

**Case:** E4 two cylinders, `75D × 60D`, `Δx_min = 0.01`, `Δx_max = 0.5`, `TreeNeighborhoodSearch` on CUDA.

**Status (2026-12-17):** Startup now refines in stages, which removes the overflow on an A30 (24 GB) for `S = 4.0D` and `S = 1.2D`. Full-scale time stepping also needs solid cylinders (`cylinder_layers=50`), see "Second problem". **This is not yet the default in the validation script.** PointNeighbors is unchanged.

## Symptom

`refinement_startup!` runs 105 refinement rounds at `t = 0`, before the first time step. At full scale, the A30 (24 GB) runs failed in startup for both `S = 4.0D` and `S = 1.2D`. For `S = 4.0D`, this was round 4: a tree cell needed about 21,300 particles, and `tree_max_points_per_cell` was 8,000. A limit of 12,000 also failed. The CPU fails in the same round with `list is full`.

The earlier full-scale CPU check passed because it used the `Vector{Vector{Int32}}` backend, which has no limit per cell.

## Root cause: startup creates far too many particles (TrixiParticles)

1. `SpatialRefinementCriterion` gives every fluid particle within the compact support of a boundary the spacing of that boundary, here 0.01.
2. At startup the fluid is still coarse. With spacing 0.5, the smoothing length is 0.75 and the support is 1.5, so a band about 1.5D wide around each cylinder gets the target 0.01.
3. Each round splits too-heavy particles into 7, so the whole band heads for 0.01 at once. The band only narrows once its particles are fine, and the excess then has to be merged away.

Active particles went from about 18,000 to 204,027 in four rounds. The settled distribution has about 56,400.

## How PointNeighbors makes it worse

The overshoot alone would only be slow. Two properties of `TreeCellList` (`PointNeighbors-tree-gpu/src/cell_lists/tree.jl`) turn it into a failure.

**Coarse particles prevent cells from splitting.** A cell is split only if its children are at least as large as the largest search radius in the surrounding 3 × 3 block of cells. This guarantees that all neighbours are found. But one coarse particle nearby keeps a cell at about 1.5 × 1.5, and at spacing 0.01 such a cell holds more than 20,000 particles. During the overshoot, fine and coarse particles are mixed in exactly this way.

**All lists have the same fixed length.** `DynamicVectorOfVectors` is a dense matrix, and `build_tree` allocates one list per particle slot, including unused buffer slots:

    memory = min(n_particle_slots, n_finest_cells) × max_points_per_cell × 4 bytes

So the fullest cell sets the length of every list. Splitting also grows the particle buffer, which increases the number of lists:

| | Slots | Limit per cell | Main list |
|---|---|---|---|
| Old default, before growth | 119,190 | 8,000 | 3.8 GB |
| Needed in round 4 | 305,227 | 21,300 | 26 GB |
| New default, no growth | 119,190 | 12,000 | 5.7 GB |

In the failed run, only about 2,200 of the 305,000 lists were in use. While the buffer grows, the old and new lists can exist at the same time, which raises the peak further.

**Possible upstream fix (not needed for these runs):** the tree already counts the particles per cell before it fills the lists. A prefix sum over these counts would allow packed lists in one array with about one entry per particle. That takes megabytes instead of gigabytes and makes `max_points_per_cell` unnecessary for the tree. Large mixed cells would still be slow to search.

## Fix: staged startup

In `src/refinement/refinement.jl`, the target spacing now has a lower limit during startup. The limit starts at `max_spacing / 1.5` and shrinks by a factor of 1.5 per round: 0.33, 0.22, … 0.013. From round 10 it is off. The band therefore narrows as its particles get finer.

- `startup_spacing_limit` computes the limit, and `limit_startup_spacing!` applies it after the refinement criteria.
- With few startup rounds, the limit shrinks faster, so that it is gone after about a third of them.
- Refinement during time integration is unchanged.
- The change affects all simulations that use refinement startup, not just this case.

Also changed: `tree_max_points_per_cell` is now 12,000 in the validation script (README updated), and `test/refinement/callback.jl` has tests for the limit.

## Evidence (CPU)

| Startup | Rounds run | Peak particles | Peak per cell |
|---|---|---|---|
| Old, `S = 4.0D` | 4 | 204,027 | 16,846 |
| Old, `S = 4.0D`, `Δx_min = 0.02` | 9 | 139,960 | 13,672 |
| Staged, `S = 4.0D` | 75 | 61,734 | 5,457 |
| Staged, `S = 1.2D` | 12 | 35,863 | 6,204 |

- The staged rows come from a prototype. The final code gave the same particle count in every logged round up to round 15 (`S = 4.0D`).
- The `S = 4.0D` count was steady at about 56,400 from round 60, and the buffer did not grow. The run was cut off after round 75 of 105.
- Lowering the resolution to 0.02 does not avoid the overflow with the old startup.
- All 2,031 refinement tests pass. The small smoke test completes on the CPU with finite forces and an average density of 998.9–1000.3.

## Second problem: fluid particles inside the cylinders

With the overflow fixed and the default `cylinder_layers = 10`, the `S = 4.0D` run crashed shortly after `t = 0.05`. The error came from the particle count in `rebuild!` (`tree.jl:683`), not from a full list (`tree.jl:764`). That step fails for NaN coordinates, particles outside the domain or invalid search radii. Which of these occurred was not determined.

After startup, 1,748 fluid particles were inside the cylinders, with densities down to 187 kg/m³. The default cylinders are hollow rings 0.1 thick. Splitting places new particles `0.4 h` away, up to 0.3 at startup, so they can land beyond the ring. `skip_splitting_near_boundary!` only rejects positions within half a boundary spacing of a boundary particle, so the empty middle passes. A TODO there already notes that the rule is unsafe.

The old startup has the same leak: 196 particles by round 3, against 32 with staging. With solid cylinders and no other change, the run completes and no fluid particles are inside the cylinders at the end.

The underlying rule in `splitting.jl` is unchanged, so other cases with thin or hollow boundaries are still at risk.

## GPU results (A30, `cylinder_layers=50`)

| | `S = 4.0D` | `S = 1.2D` |
|---|---|---|
| Simulated time | 0.5 | 0.1 |
| Accepted steps | 237 | 75 |
| Particles at `t = 0` / end | 54,479 / 56,055 | 47,242 / 47,726 |
| Average density | 1,002–1,006 | 1,003–1,006 |
| Peak GPU memory | 10.6 GB | 10.5 GB |
| Fluid particles inside cylinders at end | 0 | 0 |
| Upper / lower drag coefficient at end | 1.38 / 1.41 | 18.5 / 17.4 |

The flow starts impulsively, so these drag values are transient and not a validation result.

**Runtime:** for `S = 4.0D`, `t = 0.25` to `0.5` took 418 s. That extrapolates to about 4.8 days for `T = 250` on an A30. `S = 1.2D` ran at about 2,800 s per time unit, or about 8 days, but this covers only the first 0.1. Startup takes about 8 minutes.

**Hot spots (`S = 4.0D`):** per right-hand side evaluation of about 400 ms, average pressure takes 110 ms, density 86 ms, beta 70 ms, and each fluid-cylinder interaction 36–40 ms. The fluid-fluid interaction takes only 9 ms.

## Open points

- **Script default:** set `cylinder_layers = 50`, or pass it in every run.
- **Long runs:** nothing past `t = 0.5` has been tested.
- **Speed of sound for `S = 1.2D`:** the fastest particle reached 3.5 at `t = 0.1`, but the sound speed assumes `v_max = 1.5`. Check whether this settles after the start.
- **Restarts:** supported since 2026-12-17, see the validation README. Runs written before that, including `out_staged_S4.0_t5`, lack the required fields. A `T = 250` run can now be split into several jobs, but request 64 GB of host memory instead of 32 GB.

## Run commands

From `TrixiParticles.jl/`, on a GPU node:

```bash
logs_gpu_staged/run.sh S4.0_T250 'cylinder_layers=50, gap_ratio=4.0'
```

This writes the log and a GPU memory trace to `logs_gpu_staged/` and results to `out_staged_<name>/`. Use `gap_ratio=1.5` or `1.2` with a new name for the other cases. The logs of the runs above are in the same folder (`S4.0` is the crashed run, `S4.0_solid` and `S1.2_solid` the successful ones).

# 2D Flow Past Two Cylinders Side by Side (TreeNHS + GPU)

Validation script reproducing Figure 6 of Haftu et al. (2023), Section 5.1 (flow past two stationary cylinders at $\mathrm{Re} = 100$ with gap ratios $S = 1.2D, 1.5D, 4.0D$), using the thesis numerical setup (`EntropicallyDampedSPHSystem`, `SummationDensity()`, `ViscosityMorris(nu, epsilon=1e-6)`, Setting I shifting, `HexagonalSplitting()`, `split_velocity_gradient=true`, spatial + vorticity criteria) and `TreeNeighborhoodSearch` (`TreeCellList`, no `GridNeighborhoodSearch`).

Default `gap_ratio = 4.0` corresponds to **case (c)**.

## Remote GPU Setup

1. Ensure the remote machine has Julia 1.13+ and an NVIDIA GPU with `CUDA.jl` installed in the `run` environment (or global environment):
   ```bash
   julia --project=run -e 'using Pkg; Pkg.add("CUDA"); Pkg.instantiate()'
   ```
   If you bundled this repo using `bundle_for_gpu.sh`, `TrixiParticles` and `PointNeighbors` (`ef/tree-gpu`) are already included via relative paths in `run/Project.toml`.

2. Run the three cases on the GPU:
   ```bash
   # Case (c): S = 4.0D (default)
   julia --project=run -t 8 -e 'using TrixiParticles, CUDA;
       trixi_include("validation/vortex_street_two_cylinders_2d_refinement/validation_vortex_street_two_cylinders_2d_refinement.jl",
                     gap_ratio=4.0,
                     parallelization_backend=CUDABackend())'

   # Case (b): S = 1.5D
   julia --project=run -t 8 -e 'using TrixiParticles, CUDA;
       trixi_include("validation/vortex_street_two_cylinders_2d_refinement/validation_vortex_street_two_cylinders_2d_refinement.jl",
                     gap_ratio=1.5,
                     parallelization_backend=CUDABackend())'

   # Case (a): S = 1.2D
   julia --project=run -t 8 -e 'using TrixiParticles, CUDA;
       trixi_include("validation/vortex_street_two_cylinders_2d_refinement/validation_vortex_street_two_cylinders_2d_refinement.jl",
                     gap_ratio=1.2,
                     parallelization_backend=CUDABackend())'
   ```

3. Restarting from VTU checkpoints (systems order: fluid, open_boundary, walls, upper_cylinder, lower_cylinder):
   ```bash
   julia --project=run -t 8 -e 'using TrixiParticles, CUDA;
       trixi_include("validation/vortex_street_two_cylinders_2d_refinement/validation_vortex_street_two_cylinders_2d_refinement.jl",
                     gap_ratio=4.0,
                     output_directory="out_two_cylinders_S4.0_cont",
                     parallelization_backend=CUDABackend(),
                     restart_with=("out_two_cylinders_S4.0/fluid_1_<n>.vtu",
                                   "out_two_cylinders_S4.0/open_boundary_1_<n>.vtu",
                                   "out_two_cylinders_S4.0/boundary_1_<n>.vtu",
                                   "out_two_cylinders_S4.0/boundary_2_<n>.vtu",
                                   "out_two_cylinders_S4.0/boundary_3_<n>.vtu"))'
   ```
   - All files must have the same number `<n>`. The start time is read from the files, and `tspan[2]` is still the final time. Files are written every `saving_dt = 10.0`, so reduce it for more frequent checkpoints.
   - Use a new `output_directory` for every restart. The output files are numbered from 0 again, so the script rejects the directory of the restart files. `metrics.csv` also starts at the restart time, and the files of all parts have to be joined for the full time series.
   - Use the same geometry and refinement parameters as in the first run, including `cylinder_layers`. They are not stored in the files.
   - The startup refinement is skipped. The files must contain `mass`, `smoothing_length` and `target_spacing`, so files written before restarts with refinement were supported are rejected.
   - The buffer (`n_buffer_refinement_particles`) is added to the particles in the files, so a restart needs more memory than the first run. At full scale, request at least 64 GB of host memory.

4. Plot Figure 6 after the runs finish:
   ```bash
   julia --project=run validation/vortex_street_two_cylinders_2d_refinement/plot_vorticity.jl
   ```

## GPU Memory Note

`TreeCellList` with `DynamicVectorOfVectors{Int32}` pre-allocates `n_fluid_total * tree_max_points_per_cell * 4` bytes for the fluid tree's cell lists (where `n_fluid_total` includes `n_buffer_refinement_particles`). With the defaults (`n_buffer_refinement_particles = 100_000`, `tree_max_points_per_cell = 12_000`), this is ~5.7 GB VRAM for this list alone (more if the buffer grows) while preventing `list is full` overflows in unsplit transition-zone leaves during `refinement_startup!`. If your GPU has less VRAM or if wake refinement grows `n_fluid_total` significantly, override `tree_max_points_per_cell` or `n_buffer_refinement_particles` via `trixi_include`.



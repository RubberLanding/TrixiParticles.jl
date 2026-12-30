# Base validation script for the Single-IC Vertically Graded Inflow–Fluid–Outflow Test.
#
# Uses a single `OpenBoundarySystem(inflow, outflow; ...)` and a single fluid
# `InitialCondition` with a smooth, symmetric vertical particle-spacing distribution
# `target_spacing_y(y)` mirrored across the inflow, fluid, and outflow domains.
# Uses `SolutionRefinementCriterion(sol_logic)` with F1 / Setting I defaults.
#
# Designed to be called directly or via `trixi_include` from `variation_graded_inflow.jl`
# with `replace_assignments_recursive=false`.

using TrixiParticles
using OrdinaryDiffEqLowStorageRK
using JSON
using Printf
using Statistics: mean

const TP = TrixiParticles

# ==========================================================================================
# ==== Overridable Parameters (F1 / Setting I defaults)
# ==========================================================================================
case_name = "graded_r4_ref"
resolution_ratio = 4       # 2 -> [0.01..0.02], 4 -> [0.005..0.02]
max_spacing = 0.02
refined = true

channel_height = 0.4
channel_length = 1.0
open_boundary_layers = 10  # zone_width = 10 * 0.02 = 0.20 = L / 5
reynolds_number = 100.0
mean_velocity = 1.0
fluid_density = 1000.0
smoothing_length_ratio = 1.5
region = (0.2, 0.8)

t_end = 3.0
t_window_start = 2.0
postprocess_dt = 0.02

viscosity = ViscosityMorris(; nu=mean_velocity * channel_height / reynolds_number,
                            epsilon=1e-6)
refinement_shifting = ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false)
particle_shifting_technique = nothing
split_velocity_gradient = true
refinement_interval = 10
refinement_spacing_ratio = 1.2
update_strategy = SerialUpdate()

n_x_bins = 40
n_y_bins = 32
spacing_nx = 40
spacing_ny = 32

output_directory = joinpath(@__DIR__, "out")
run_name = ""
run_file_name = ""
force_rerun = false

# ==========================================================================================
# ==== Helpers
# ==========================================================================================
function _git_info(repo_dir)
    commit = try
        strip(read(Cmd(`git rev-parse HEAD`; dir=repo_dir), String))
    catch
        "unknown"
    end
    dirty = try
        !isempty(strip(read(Cmd(`git status --porcelain --untracked-files=no`;
                                dir=repo_dir),
                            String)))
    catch
        true
    end
    return (; commit, dirty)
end

function _poiseuille_exact_velocity(U_max, H, x)
    return TP.SVector(4 * U_max * x[2] * (H - x[2]) / H^2, 0.0)
end

_poiseuille_exact_pressure(G, L, x) = G * (L - x[1])

function _target_spacing_y(y, H, min_spacing, max_spacing)
    s = clamp(4 * y * (H - y) / H^2, 0.0, 1.0)
    return min_spacing + (max_spacing - min_spacing) * s
end

function _graded_rows(H, min_spacing, max_spacing)
    ys_lo = Float64[0.0]
    y = 0.0
    while y < H / 2 - 1e-12
        dy = _target_spacing_y(y, H, min_spacing, max_spacing)
        for _ in 1:2
            y_mid = min(H / 2, y + 0.5 * dy)
            dy = _target_spacing_y(y_mid, H, min_spacing, max_spacing)
        end
        y += dy
        push!(ys_lo, y)
    end
    scale = (H / 2) / ys_lo[end]
    ys_lo .*= scale
    ys_lo[end] = H / 2
    ys_all = vcat(ys_lo, [H - ys_lo[k] for k in (length(ys_lo) - 1):-1:1])
    return [(ys_all[j], ys_all[j + 1]) for j in 1:(length(ys_all) - 1)]
end

function _build_graded_ic(x_lo, x_hi, zone_width, rows, fluid_density, vel_fn, pres_fn,
                          particle_spacing)
    span_x = x_hi - x_lo
    n_chunks = round(Int, span_x / zone_width)
    abs(span_x / zone_width - n_chunks) < 1e-9 ||
        error("span_x ($span_x) must be an integer multiple of zone_width ($zone_width)")

    row_nx = Int[]
    n_total = 0
    for (y_lo, y_hi) in rows
        dy = y_hi - y_lo
        nx_zone = max(2, round(Int, zone_width / dy))
        nx = n_chunks * nx_zone
        push!(row_nx, nx)
        n_total += nx
    end

    coords = Matrix{Float64}(undef, 2, n_total)
    vel = Matrix{Float64}(undef, 2, n_total)
    mass = Vector{Float64}(undef, n_total)
    pres = Vector{Float64}(undef, n_total)

    idx = 0
    for ((y_lo, y_hi), nx) in zip(rows, row_nx)
        dy = y_hi - y_lo
        dx = span_x / nx
        yc = 0.5 * (y_lo + y_hi)
        m_row = fluid_density * dx * dy
        for i in 1:nx
            xc = x_lo + (i - 0.5) * dx
            idx += 1
            pos = TP.SVector(xc, yc)
            coords[1, idx] = xc
            coords[2, idx] = yc
            v_val = vel_fn(pos)
            vel[1, idx] = v_val[1]
            vel[2, idx] = v_val[2]
            mass[idx] = m_row
            pres[idx] = pres_fn(pos)
        end
    end

    return InitialCondition(; coordinates=coords, velocity=vel,
                            density=fill(fluid_density, n_total),
                            mass=mass, pressure=pres,
                            particle_spacing=particle_spacing)
end

function _build_walls_ic(L, H, zone_width, wall_spacing, n_layers, fluid_density)
    nx = round(Int, (L + 2 * zone_width) / wall_spacing)
    n = 2 * nx * n_layers
    coords = Matrix{Float64}(undef, 2, n)
    idx = 0
    for i in 1:nx
        x = -zone_width + (i - 0.5) * wall_spacing
        for k in 1:n_layers
            idx += 1
            coords[1, idx] = x
            coords[2, idx] = -(k - 0.5) * wall_spacing
            idx += 1
            coords[1, idx] = x
            coords[2, idx] = H + (k - 0.5) * wall_spacing
        end
    end
    return InitialCondition(; coordinates=coords,
                            density=fill(fluid_density, n),
                            mass=fill(fluid_density * wall_spacing^2, n),
                            particle_spacing=wall_spacing)
end

function _resolve_pst(refined, fluid_density, particle_shifting_technique)
    if !isnothing(particle_shifting_technique)
        return particle_shifting_technique
    end
    if refined
        return ParticleShiftingTechnique(; haftu_density=fluid_density,
                                         haftu_tensile_term=false,
                                         momentum_equation_term=nothing)
    end
    return ParticleShiftingTechnique()
end

function _cell_occupancy(semi)
    cell_max = 0
    cell_cap = typemax(Int)
    searches = semi.neighborhood_search_handler.neighborhood_searches
    for nhs in (eltype(searches) <: AbstractVector ? reduce(vcat, searches) : searches)
        nhs isa GridNeighborhoodSearch || continue
        cells = nhs.cell_list.cells
        cells isa TP.PointNeighbors.DynamicVectorOfVectors || continue
        cell_max = max(cell_max, Int(maximum(cells.lengths; init=0)))
        cell_cap = min(cell_cap, TP.PointNeighbors.max_points_per_cell(cells))
    end
    cell_cap == typemax(Int) && (cell_cap = 0)
    return cell_max, cell_cap
end

function _compute_sample(system, v_ode, u_ode, semi, t, U_max, G, H, L, region,
                         fluid_density, min_spacing, is_refined)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    particles = TP.each_active_particle(system)

    sums = zeros(11)
    n_particles = 0
    n_wall = 0
    wall_depth = 0.0
    total_mass = 0.0
    h_max = 0.0

    for p in particles
        n_particles += 1
        x = TP.current_coords(u, system, p)
        m_p = TP.hydrodynamic_mass(system, p)
        rho_p = TP.current_density(v, system, p)
        V = m_p / rho_p
        total_mass += m_p
        h_max = max(h_max, TP.smoothing_length(system, p))

        if x[2] < 0 || x[2] > H
            n_wall += 1
        end
        wall_depth = max(wall_depth, max(-x[2], x[2] - H))

        if region[1] < x[1] < region[2]
            v_ex = _poiseuille_exact_velocity(U_max, H, x)
            v_diff = TP.current_velocity(v, system, p) - v_ex
            p_val = TP.current_pressure(v, system, p)
            p_ex = _poiseuille_exact_pressure(G, L, x)
            p_diff = p_val - p_ex

            sums[1] += V * TP.norm(v_diff)
            sums[2] += V * TP.norm(v_ex)
            sums[3] += V * TP.dot(v_diff, v_diff)
            sums[4] += V * TP.dot(v_ex, v_ex)
            sums[5] += V
            sums[6] += V * x[1]
            sums[7] += V * x[1]^2
            sums[8] += V * p_val
            sums[9] += V * x[1] * p_val
            sums[10] += V * abs(p_diff)
            sums[11] += V * p_diff^2
        end
    end

    slope = (sums[5] * sums[9] - sums[6] * sums[8]) / (sums[5] * sums[7] - sums[6]^2)
    p_ref = G * L

    i_ob = findfirst(s -> s isa TP.OpenBoundarySystem, semi.systems)
    n_ob = isnothing(i_ob) ? 0 : length(TP.each_active_particle(semi.systems[i_ob]))
    h_search = is_refined ? TP.search_smoothing_length(system) :
               TP.initial_smoothing_length(system)
    cell_max, cell_cap = _cell_occupancy(semi)

    return Dict{String, Any}("t" => t,
                             "v_l1" => sums[1] / sums[2],
                             "v_l2" => sqrt(sums[3] / sums[4]),
                             "p_l1" => sums[10] / (sums[5] * p_ref),
                             "p_l2" => sqrt(sums[11] / sums[5]) / p_ref,
                             "dpdx" => slope,
                             "dpdx_error" => (slope + G) / G,
                             "n_particles" => n_particles,
                             "n_wall" => n_wall,
                             "wall_depth" => wall_depth / min_spacing,
                             "mass_ratio" => total_mass / (fluid_density * L * H),
                             "h_max_ratio" => h_max / h_search,
                             "n_ob" => n_ob,
                             "cell_max" => cell_max,
                             "cell_cap" => cell_cap)
end

function _accumulate_profiles!(x_sums, y_sums, system, v_ode, u_ode, semi,
                               U_max, H, L, region, fluid_density, min_spacing,
                               is_refined, n_x_bins, n_y_bins)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)

    for p in TP.each_active_particle(system)
        x = TP.current_coords(u, system, p)
        V = TP.hydrodynamic_mass(system, p) / TP.current_density(v, system, p)
        vel = TP.current_velocity(v, system, p)
        v_ex = _poiseuille_exact_velocity(U_max, H, x)
        v_diff = vel - v_ex
        dx_eff = sqrt(TP.hydrodynamic_mass(system, p) / fluid_density) / min_spacing
        targ = is_refined ? system.cache.target_spacing[p] / min_spacing : dx_eff

        if 0 < x[1] < L
            bx = clamp(floor(Int, x[1] / L * n_x_bins) + 1, 1, n_x_bins)
            x_sums[1, bx] += V
            x_sums[2, bx] += V * v_diff[1]
            x_sums[3, bx] += V * TP.dot(v_diff, v_diff)
            x_sums[4, bx] += V * TP.dot(v_ex, v_ex)
            x_sums[5, bx] += V * vel[1]
        end

        if region[1] < x[1] < region[2] && 0 < x[2] < H
            by = clamp(floor(Int, x[2] / H * n_y_bins) + 1, 1, n_y_bins)
            y_sums[1, by] += V
            y_sums[2, by] += V * vel[1]
            y_sums[3, by] += V * dx_eff
            y_sums[4, by] += V * targ
        end
    end
end

function _capture_particle_snapshot(fluid_system, open_boundary, u_ode, semi, t,
                                    fluid_density, min_spacing)
    u_fl = TP.wrap_u(u_ode, fluid_system, semi)
    fl_x = Float64[]
    fl_y = Float64[]
    fl_dx = Float64[]
    for p in TP.each_active_particle(fluid_system)
        x = TP.current_coords(u_fl, fluid_system, p)
        push!(fl_x, x[1])
        push!(fl_y, x[2])
        push!(fl_dx,
              sqrt(TP.hydrodynamic_mass(fluid_system, p) / fluid_density) / min_spacing)
    end

    u_ob = TP.wrap_u(u_ode, open_boundary, semi)
    ob_x = Float64[]
    ob_y = Float64[]
    ob_dx = Float64[]
    for p in TP.each_active_particle(open_boundary)
        x = TP.current_coords(u_ob, open_boundary, p)
        push!(ob_x, x[1])
        push!(ob_y, x[2])
        push!(ob_dx,
              sqrt(TP.hydrodynamic_mass(open_boundary, p) / fluid_density) / min_spacing)
    end

    return Dict{String, Any}("t" => t,
                             "fluid_x" => fl_x,
                             "fluid_y" => fl_y,
                             "fluid_dx" => fl_dx,
                             "ob_x" => ob_x,
                             "ob_y" => ob_y,
                             "ob_dx" => ob_dx)
end

function _compute_spacing_bins(system, u_ode, semi, L, H, fluid_density, min_spacing,
                               smoothing_length_ratio, is_refined, nx, ny)
    u = TP.wrap_u(u_ode, system, semi)
    acc = zeros(4, nx, ny)

    for p in TP.each_active_particle(system)
        x = TP.current_coords(u, system, p)
        i = clamp(floor(Int, x[1] / (L / nx)) + 1, 1, nx)
        j = clamp(floor(Int, x[2] / (H / ny)) + 1, 1, ny)
        dx_eff = sqrt(TP.hydrodynamic_mass(system, p) / fluid_density) / min_spacing
        targ = is_refined ? system.cache.target_spacing[p] / min_spacing : dx_eff
        acc[1, i, j] += 1
        acc[2, i, j] += dx_eff
        acc[3, i,
            j] += TP.smoothing_length(system, p) /
                  (smoothing_length_ratio * min_spacing)
        acc[4, i, j] += targ
    end

    rows = Dict{String, Any}[]
    for i in 1:nx, j in 1:ny
        m = acc[1, i, j]
        m == 0 && continue
        push!(rows,
              Dict("x" => (i - 0.5) * L / nx,
                   "y" => (j - 0.5) * H / ny,
                   "n" => Int(m),
                   "dx_eff_mean" => acc[2, i, j] / m,
                   "h_mean" => acc[3, i, j] / m,
                   "target_mean" => acc[4, i, j] / m))
    end
    return rows
end

# ==========================================================================================
# ==== Execute Single Run (with commit-aware cache)
# ==========================================================================================
min_spacing = max_spacing / resolution_ratio
resolved_run_name = isempty(run_name) ? case_name : run_name
resolved_run_file = isempty(run_file_name) ?
                    joinpath(output_directory, "$(resolved_run_name).json") :
                    run_file_name

repo_dir = pkgdir(TrixiParticles)
git_info = _git_info(repo_dir)

run_result = nothing
if !force_rerun && isfile(resolved_run_file)
    cached = JSON.parsefile(resolved_run_file)
    meta = get(cached, "metadata", Dict())
    if !git_info.dirty && !get(meta, "git_dirty", true) &&
       get(meta, "git_commit", "") == git_info.commit
        run_result = cached
        s = run_result["summary"]
        v_str = isnothing(get(s, "v_l2", nothing)) ? "   --" :
                @sprintf("%6.3f%%", 100 * s["v_l2"])
        @printf("[cached] %-30s %-10s v_l2=%s  n_wall=%d\n",
                resolved_run_name, get(s, "status", "completed"), v_str,
                something(get(s, "n_wall_max", 0), 0))
    end
end

if isnothing(run_result)
    U_max = 1.5 * mean_velocity
    nu = mean_velocity * channel_height / reynolds_number
    G = 8 * fluid_density * nu * U_max / channel_height^2
    sound_speed = 10 * U_max
    vel_fn = pos -> _poiseuille_exact_velocity(U_max, channel_height, pos)
    pres_fn = pos -> _poiseuille_exact_pressure(G, channel_length, pos)

    rows = _graded_rows(channel_height, min_spacing, max_spacing)
    zone_width = open_boundary_layers * max_spacing
    wall_spacing = min_spacing
    n_wall_layers = max(4, ceil(Int, 3 * max_spacing / wall_spacing - 1e-9))

    pst_obj = _resolve_pst(refined, fluid_density, particle_shifting_technique)
    smoothing_kernel = WendlandC2Kernel{2}()
    initial_h = smoothing_length_ratio * max_spacing

    time_series = Dict{String, Any}[]
    spacing_t0 = Dict{String, Any}[]
    spacing_tend = Dict{String, Any}[]
    snapshot_t0_ref = Ref{Dict{String, Any}}(Dict{String, Any}())
    snapshot_tend_ref = Ref{Dict{String, Any}}(Dict{String, Any}())
    wall_coords_ref = Ref{Dict{String, Any}}(Dict{String, Any}())
    x_sums = zeros(5, n_x_bins)
    y_sums = zeros(4, n_y_bins)
    n_win_samples = Ref(0)
    last_sampled_t = Ref(NaN)

    status_ref = Ref("completed")
    error_ref = Ref{Union{Nothing, String}}(nothing)
    n_steps_ref = Ref{Union{Nothing, Int}}(nothing)

    wall_time_s = @elapsed begin
        try
            fluid_ic = _build_graded_ic(0.0, channel_length, zone_width, rows,
                                        fluid_density, vel_fn, pres_fn, max_spacing)
            inlet_ic = _build_graded_ic(-zone_width, 0.0, zone_width, rows,
                                        fluid_density, vel_fn, pres_fn, max_spacing)
            outlet_ic = _build_graded_ic(channel_length, channel_length + zone_width,
                                         zone_width, rows, fluid_density, vel_fn, pres_fn,
                                         max_spacing)

            sol_logic = (system, particle, v, u,
                         semi) -> begin
                y = TP.current_coords(u, system, particle)[2]
                return _target_spacing_y(y, channel_height, min_spacing, max_spacing)
            end

            refinement_obj = if refined
                ParticleRefinement(; spacing_ratio=refinement_spacing_ratio,
                                   min_spacing,
                                   max_spacing,
                                   smoothing_length_factor=smoothing_length_ratio,
                                   reference_density=fluid_density,
                                   refinement_criteria=SolutionRefinementCriterion(sol_logic),
                                   splitting_pattern=HexagonalSplitting(),
                                   refinement_shifting=refinement_shifting,
                                   split_velocity_gradient)
            else
                nothing
            end

            n_fluid_buf = 2 * ceil(Int, channel_length * channel_height / min_spacing^2)
            fluid_system = EntropicallyDampedSPHSystem(fluid_ic; smoothing_kernel,
                                                       smoothing_length=initial_h,
                                                       sound_speed, viscosity,
                                                       density_calculator=SummationDensity(),
                                                       shifting_technique=pst_obj,
                                                       buffer_size=n_fluid_buf,
                                                       particle_refinement=refinement_obj)

            inflow = BoundaryZone(; boundary_face=([0.0, 0.0], [0.0, channel_height]),
                                  face_normal=[1.0, 0.0], open_boundary_layers,
                                  density=fluid_density, particle_spacing=max_spacing,
                                  reference_density=fluid_density,
                                  reference_pressure=nothing,
                                  reference_velocity=(pos, t) -> vel_fn(pos),
                                  initial_condition=inlet_ic, boundary_type=InFlow(),
                                  average_inflow_velocity=false)
            outflow = BoundaryZone(;
                                   boundary_face=([channel_length, 0.0],
                                                  [channel_length, channel_height]),
                                   face_normal=[-1.0, 0.0], open_boundary_layers,
                                   density=fluid_density, particle_spacing=max_spacing,
                                   reference_density=fluid_density, reference_pressure=0.0,
                                   reference_velocity=nothing,
                                   initial_condition=outlet_ic, boundary_type=OutFlow())

            n_ob_buf = ceil(Int, channel_length * channel_height / min_spacing^2)
            open_boundary = OpenBoundarySystem(inflow, outflow; fluid_system,
                                               boundary_model=BoundaryModelCharacteristicsLastiwka(),
                                               buffer_size=n_ob_buf)

            wall_ic = _build_walls_ic(channel_length, channel_height, zone_width,
                                      wall_spacing, n_wall_layers, fluid_density)
            wall_coords_ref[] = Dict("x" => vec(wall_ic.coordinates[1, :]),
                                     "y" => vec(wall_ic.coordinates[2, :]))
            wall_h = smoothing_length_ratio * wall_spacing
            boundary_model = BoundaryModelDummyParticles(wall_ic.density, wall_ic.mass,
                                                         AdamiPressureExtrapolation(),
                                                         smoothing_kernel, wall_h;
                                                         viscosity)
            boundary_system = WallBoundarySystem(wall_ic, boundary_model)

            padding = 4 * initial_h
            min_corner = minimum(wall_ic.coordinates .- padding, dims=2)
            max_corner = maximum(wall_ic.coordinates .+ padding, dims=2)
            compact_sup = TP.compact_support(smoothing_kernel, initial_h)
            max_points_per_cell = max(400, 7 * ceil(Int, compact_sup / min_spacing)^2)

            nhs = GridNeighborhoodSearch{2}(;
                                            cell_list=FullGridCellList(; min_corner,
                                                                       max_corner,
                                                                       max_points_per_cell),
                                            update_strategy)

            semi = Semidiscretization(fluid_system, open_boundary, boundary_system;
                                      neighborhood_search=nhs,
                                      parallelization_backend=PolyesterBackend())
            ode = semidiscretize(semi, (0.0, t_end))

            function _sample_recorder(system, dv_ode, du_ode, v_ode, u_ode, semi_cb, t)
                TP.system_indices(system, semi_cb) == 1 || return nothing
                t == last_sampled_t[] && return nothing
                last_sampled_t[] = t

                row = _compute_sample(system, v_ode, u_ode, semi_cb, t, U_max, G,
                                      channel_height, channel_length, region,
                                      fluid_density, min_spacing, refined)
                push!(time_series, row)

                if isempty(snapshot_t0_ref[])
                    snapshot_t0_ref[] = _capture_particle_snapshot(system, open_boundary,
                                                                   u_ode, semi_cb, t,
                                                                   fluid_density,
                                                                   min_spacing)
                end
                snapshot_tend_ref[] = _capture_particle_snapshot(system, open_boundary,
                                                                 u_ode, semi_cb, t,
                                                                 fluid_density, min_spacing)

                if isempty(spacing_t0)
                    append!(spacing_t0,
                            _compute_spacing_bins(system, u_ode, semi_cb, channel_length,
                                                  channel_height, fluid_density,
                                                  min_spacing,
                                                  smoothing_length_ratio, refined,
                                                  spacing_nx, spacing_ny))
                end
                empty!(spacing_tend)
                append!(spacing_tend,
                        _compute_spacing_bins(system, u_ode, semi_cb, channel_length,
                                              channel_height, fluid_density, min_spacing,
                                              smoothing_length_ratio, refined,
                                              spacing_nx, spacing_ny))

                if t >= t_window_start - 1e-10
                    _accumulate_profiles!(x_sums, y_sums, system, v_ode, u_ode, semi_cb,
                                          U_max, channel_height, channel_length, region,
                                          fluid_density, min_spacing, refined,
                                          n_x_bins, n_y_bins)
                    n_win_samples[] += 1
                end
                return row["v_l2"]
            end

            pp_callback = PostprocessCallback(; dt=postprocess_dt, v_l2=_sample_recorder,
                                              write_csv=false)
            ref_cb = refined ? ParticleRefinementCallback(interval=refinement_interval) :
                     nothing
            callbacks = CallbackSet(InfoCallback(interval=1000), pp_callback,
                                    UpdateCallback(), ref_cb)

            sol = solve(ode, RDPK3SpFSAL35(),
                        abstol=1e-5, reltol=1e-3, dtmax=1e-2,
                        save_everystep=false, callback=callbacks)

            if !TP.SciMLBase.successful_retcode(sol.retcode)
                status_ref[] = "retcode_failure"
                error_ref[] = "retcode=$(sol.retcode)"
            end
            if hasproperty(sol, :stats) && hasproperty(sol.stats, :naccept)
                n_steps_ref[] = sol.stats.naccept
            elseif hasproperty(sol, :destats) && hasproperty(sol.destats, :naccept)
                n_steps_ref[] = sol.destats.naccept
            end
        catch err
            status_ref[] = "error"
            error_ref[] = sprint(showerror, err)
        end
    end

    status = status_ref[]
    error_message = error_ref[]
    n_steps = n_steps_ref[]

    x_profile = Dict{String, Any}[]
    y_profile = Dict{String, Any}[]
    if n_win_samples[] > 0
        bin_dx = channel_length / n_x_bins
        ref_flux_sum = n_win_samples[] * bin_dx * channel_height * mean_velocity
        for bin in 1:n_x_bins
            V_b = x_sums[1, bin]
            push!(x_profile,
                  Dict("x" => (bin - 0.5) * bin_dx,
                       "v_l2" => x_sums[4, bin] > 0 ?
                                 sqrt(x_sums[3, bin] / x_sums[4, bin]) : nothing,
                       "v_bias" => V_b > 0 ? x_sums[2, bin] / (V_b * U_max) : nothing,
                       "flux_error" => x_sums[5, bin] / ref_flux_sum - 1))
        end

        bin_dy = channel_height / n_y_bins
        for bin in 1:n_y_bins
            V_b = y_sums[1, bin]
            yc = (bin - 0.5) * bin_dy
            u_ex = 4 * U_max * yc * (channel_height - yc) / channel_height^2
            u_m = V_b > 0 ? y_sums[2, bin] / V_b : nothing
            push!(y_profile,
                  Dict("y" => yc,
                       "u_mean" => u_m,
                       "u_exact" => u_ex,
                       "u_err_norm" => isnothing(u_m) ? nothing : (u_m - u_ex) / U_max,
                       "dx_eff_mean" => V_b > 0 ? y_sums[3, bin] / V_b : nothing,
                       "target_mean" => V_b > 0 ? y_sums[4, bin] / V_b : nothing,
                       "target_analytical" => _target_spacing_y(yc, channel_height,
                                                                min_spacing, max_spacing) /
                                              min_spacing))
        end
    end

    win_rows = filter(r -> r["t"] >= t_window_start - 1e-10, time_series)
    if status == "completed" && isempty(win_rows) && !isempty(time_series)
        win_rows = [time_series[end]]
    end
    after_t0 = length(time_series) >= 2 ? time_series[2:end] : time_series

    summary = if isempty(time_series)
        Dict{String, Any}("status" => status, "error_message" => error_message,
                          "t_end" => 0.0, "n_steps" => n_steps,
                          "v_l1" => nothing, "v_l2" => nothing, "dpdx_error" => nothing,
                          "n_wall_max" => nothing, "wall_depth_max" => nothing,
                          "h_max_ratio" => nothing,
                          "mass_ratio_min" => nothing, "mass_ratio_max" => nothing,
                          "mass_ratio_end" => nothing,
                          "n_particles_t0" => nothing, "n_particles_end" => nothing)
    else
        v_l2_vals = [r["v_l2"] for r in win_rows if isfinite(r["v_l2"])]
        v_l1_vals = [r["v_l1"] for r in win_rows if isfinite(r["v_l1"])]
        dpdx_vals = [r["dpdx_error"] for r in win_rows if isfinite(r["dpdx_error"])]
        Dict{String, Any}("status" => status,
                          "error_message" => error_message,
                          "t_end" => time_series[end]["t"],
                          "t_window_start" => isempty(win_rows) ? nothing :
                                              win_rows[1]["t"],
                          "n_steps" => n_steps,
                          "v_l1" => isempty(v_l1_vals) ? nothing : mean(v_l1_vals),
                          "v_l2" => isempty(v_l2_vals) ? nothing : mean(v_l2_vals),
                          "dpdx_error" => isempty(dpdx_vals) ? nothing : mean(dpdx_vals),
                          "n_particles_t0" => time_series[1]["n_particles"],
                          "n_particles_end" => time_series[end]["n_particles"],
                          "n_wall_max" => maximum(r["n_wall"] for r in time_series),
                          "wall_depth_max" => maximum(r["wall_depth"] for r in time_series),
                          "h_max_ratio" => maximum(r["h_max_ratio"] for r in time_series),
                          "mass_ratio_min" => minimum(r["mass_ratio"] for r in after_t0),
                          "mass_ratio_max" => maximum(r["mass_ratio"] for r in after_t0),
                          "mass_ratio_end" => time_series[end]["mass_ratio"],
                          "cell_max" => maximum(r["cell_max"] for r in time_series),
                          "cell_cap" => minimum(r["cell_cap"] for r in time_series))
    end

    parameters = Dict{String, Any}("case_name" => case_name,
                                   "resolution_ratio" => resolution_ratio,
                                   "max_spacing" => max_spacing,
                                   "min_spacing" => min_spacing,
                                   "refined" => refined,
                                   "t_end" => t_end,
                                   "t_window_start" => t_window_start,
                                   "viscosity" => string(typeof(viscosity).name.name),
                                   "viscosity_epsilon" => viscosity.epsilon,
                                   "pst_equilibrium" => refinement_shifting.pst_equilibrium,
                                   "theta" => refinement_shifting.theta,
                                   "max_iterations" => refinement_shifting.max_iterations,
                                   "split_velocity_gradient" => split_velocity_gradient,
                                   "refinement_interval" => refinement_interval,
                                   "refinement_spacing_ratio" => refinement_spacing_ratio)

    metadata = Dict{String, Any}("run_name" => resolved_run_name,
                                 "git_commit" => git_info.commit,
                                 "git_dirty" => git_info.dirty,
                                 "julia_version" => string(VERSION),
                                 "n_threads" => Threads.nthreads(),
                                 "wall_time_s" => wall_time_s,
                                 "parameters" => parameters)

    run_result = Dict{String, Any}("metadata" => metadata,
                                   "summary" => summary,
                                   "x_profile" => x_profile,
                                   "y_profile" => y_profile,
                                   "spacing_t0" => spacing_t0,
                                   "spacing_tend" => spacing_tend,
                                   "wall_coords" => wall_coords_ref[],
                                   "snapshot_t0" => snapshot_t0_ref[],
                                   "snapshot_tend" => snapshot_tend_ref[],
                                   "time_series" => time_series)

    mkpath(dirname(resolved_run_file))
    open(resolved_run_file, "w") do io
        JSON.print(io, run_result, 2)
    end

    v_str = isnothing(summary["v_l2"]) ? "   n/a" :
            @sprintf("%6.3f%%", 100 * summary["v_l2"])
    @printf("[done]   %-30s status=%-9s v_l2=%s  wall=%d  h_ratio=%.2f  (%.1fs)\n",
            resolved_run_name, status, v_str,
            something(summary["n_wall_max"], 0),
            something(summary["h_max_ratio"], NaN), wall_time_s)
end

run_result

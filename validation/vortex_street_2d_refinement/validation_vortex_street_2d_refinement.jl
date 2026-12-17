# Base validation script for the 2D Vortex Street with particle refinement (E3).
#
# Runs a single configuration (`resolution_ratio = 1` for uniform, `> 1` for refined)
# via `trixi_include` of `examples/fluid/vortex_street_2d_refinement.jl` with Setting I:
# - EDAC + `SummationDensity()`, `ViscosityMorris(epsilon=1e-6)` on fluid & cylinder
# - `ShiftingHaftu(theta=1.0, max_iterations=20, pst_equilibrium=false)` +
#   `ParticleShiftingTechnique(haftu_density=fluid_density, haftu_tensile_term=false,
#   momentum_equation_term=nothing)` + `split_velocity_gradient=true`
# - Cutout fluid around the cylinder (matching the example)
# - Variable-h `wall_force` (plain pressures without `average_pressure_reduction`)
# - `SortingCallback(dt=0.05)` enabled by default (`sort_dt = nothing` disables it)
# - Structured JSON output in `out/<run_name>.json` with commit-aware caching.
#
# Designed to be called directly or via `trixi_include` from `variation_*.jl` scripts
# with `replace_assignments_recursive=false`.

using TrixiParticles
using OrdinaryDiffEqLowStorageRK: CallbackSet
using JSON
using Printf
using Statistics: mean, median, std

const TP = TrixiParticles

# ==========================================================================================
# ==== Overridable Parameters (E3 / Setting I defaults)
# ==========================================================================================
resolution = 20               # D / min_spacing
resolution_ratio = 2          # 1 = uniform, > 1 = refined (max_spacing = ratio * min_spacing)
criteria = :vorticity         # :vorticity (Spatial + Vorticity) or :spatial (Spatial only)
vorticity_threshold = 0.2

cylinder_diameter = 0.1
reynolds_number = 200.0
prescribed_velocity = 1.0
fluid_density = 1000.0
sound_speed = 15.0
domain_size = (25 * cylinder_diameter, 20 * cylinder_diameter)
cylinder_center = (5 * cylinder_diameter, domain_size[2] / 2)

t_end = 20.0
t_window_start = 10.0
postprocess_dt = 0.02
sort_dt = 0.05                # `nothing` disables SortingCallback

viscosity = ViscosityMorris(; nu=prescribed_velocity * cylinder_diameter / reynolds_number,
                            epsilon=1e-6)
refinement_shifting = ShiftingHaftu(; theta=1.0, max_iterations=20,
                                    pst_equilibrium=false)
# `nothing` resolves to Setting I when refined and default `ParticleShiftingTechnique()` when uniform
particle_shifting_technique = nothing
split_velocity_gradient = true
refinement_interval = 10
refinement_spacing_ratio = 1.2
update_strategy = nothing     # `nothing` resolves to ParallelUpdate() for resolution >= 40
nhs_override = nothing        # Optional NHS override (e.g. TreeNeighborhoodSearch)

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
        !isempty(strip(read(Cmd(`git status --porcelain --untracked-files=no`; dir=repo_dir),
                           String)))
    catch
        true
    end
    return (; commit, dirty)
end

function _cell_capacity(ratio)
    ratio <= 3 && return 100
    ratio <= 4 && return 200
    ratio <= 8 && return 700
    throw(ArgumentError("No cell capacity configured for ratio $ratio"))
end

function _resolve_pst(refined, fluid_density, particle_shifting_technique)
    !isnothing(particle_shifting_technique) && return particle_shifting_technique
    if refined
        return ParticleShiftingTechnique(; haftu_density=fluid_density,
                                         haftu_tensile_term=false,
                                         momentum_equation_term=nothing)
    end
    return ParticleShiftingTechnique()
end

function _default_run_name(resolution, resolution_ratio, criteria, sort_dt, nhs_override)
    sort_tag = isnothing(sort_dt) ? "_nosort" : ""
    nhs_tag = isnothing(nhs_override) ? "" : "_customnhs"
    if resolution_ratio == 1
        return "uniform_D$(resolution)$(sort_tag)$(nhs_tag)"
    end
    return "refined_D$(resolution)_r$(resolution_ratio)_$(criteria)$(sort_tag)$(nhs_tag)"
end

# Variable-h momentum-exchange force on the cylinder (from `experiments/common/forces.jl`).
# Uses plain pressures (without `average_pressure_reduction`).
function _wall_force_variable_h(fluid_system::EntropicallyDampedSPHSystem, wall_system,
                                v_ode, u_ode, semi)
    v_fluid = TP.wrap_v(v_ode, fluid_system, semi)
    u_fluid = TP.wrap_u(u_ode, fluid_system, semi)
    v_wall = TP.wrap_v(v_ode, wall_system, semi)
    u_wall = TP.wrap_u(u_ode, wall_system, semi)

    NDIMS = ndims(fluid_system)
    ELTYPE = eltype(fluid_system)
    (; sound_speed) = fluid_system

    dv_total = zeros(ELTYPE, NDIMS, TP.nparticles(fluid_system))
    dv_viscous = zeros(ELTYPE, NDIMS, TP.nparticles(fluid_system))

    system_coords = TP.current_coordinates(u_fluid, fluid_system)
    neighbor_coords = TP.current_coordinates(u_wall, wall_system)
    h = TP.initial_smoothing_length(fluid_system)

    TP.foreach_symmetric_point_neighbor(fluid_system, wall_system,
                                        system_coords, neighbor_coords, semi;
                                        points=TP.each_integrated_particle(fluid_system)) do particle,
                                                                                             neighbor,
                                                                                             pos_diff,
                                                                                             distance
        TP.skip_zero_distance(fluid_system) && distance < TP.almostzero(h) && return

        grad_kernel = TP.symmetric_kernel_grad(fluid_system, wall_system,
                                               pos_diff, distance, particle, neighbor)

        rho_a = TP.current_density(v_fluid, fluid_system, particle)
        rho_b = TP.current_density(v_wall, wall_system, neighbor)
        v_a = TP.current_velocity(v_fluid, fluid_system, particle)
        v_b = TP.current_velocity(v_wall, wall_system, neighbor)
        p_a = TP.current_pressure(v_fluid, fluid_system, particle)
        p_b = TP.current_pressure(v_wall, wall_system, neighbor)
        m_a = TP.hydrodynamic_mass(fluid_system, particle)
        m_b = TP.hydrodynamic_mass(wall_system, neighbor)

        beta_a = TP.get_beta(fluid_system, particle)
        beta_b = TP.get_beta(wall_system, neighbor)
        dv_pressure = TP.pressure_acceleration_variable_h(fluid_system, wall_system,
                                                          particle, neighbor, m_a, m_b,
                                                          p_a / beta_a, p_b / beta_b,
                                                          rho_a, rho_b, pos_diff, distance,
                                                          grad_kernel,
                                                          fluid_system.correction)
        dv_visc = TP.add_dv_viscosity(zero(v_a), fluid_system, wall_system,
                                      v_fluid, v_wall, particle, neighbor,
                                      pos_diff, distance, sound_speed,
                                      m_a, m_b, rho_a, rho_b, v_a, v_b, grad_kernel)

        for i in 1:NDIMS
            dv_total[i, particle] += dv_pressure[i] + dv_visc[i]
            dv_viscous[i, particle] += dv_visc[i]
        end
    end

    total = zero(TP.SVector{NDIMS, ELTYPE})
    viscous = zero(TP.SVector{NDIMS, ELTYPE})
    for particle in TP.each_integrated_particle(fluid_system)
        m_a = TP.hydrodynamic_mass(fluid_system, particle)
        total -= m_a * TP.SVector{NDIMS}(view(dv_total, :, particle))
        viscous -= m_a * TP.SVector{NDIMS}(view(dv_viscous, :, particle))
    end

    return (; total, pressure=total - viscous, viscous)
end

function _peak_strouhal_dft(tw, yw, D, U)
    n = length(yw)
    n < 6 && return nothing
    dt_med = median(diff(tw))
    yc = yw .- mean(yw)
    all(iszero, yc) && return nothing
    k_max = div(n, 2)
    best_k = 1
    best_mag = -1.0
    for k in 1:k_max
        omega = 2.0 * pi * k / n
        re = 0.0
        im = 0.0
        @inbounds for j in 1:n
            ang = omega * (j - 1)
            re += yc[j] * cos(ang)
            im -= yc[j] * sin(ang)
        end
        mag = re * re + im * im
        if mag > best_mag
            best_mag = mag
            best_k = k
        end
    end
    freq = best_k / (n * dt_med)
    return freq * D / U
end

function compute_shedding_metrics(t, cd, cl, vy; t_start=10.0, t_stop=20.0,
                                  D=0.1, U=1.0, smooth_window=0.05, hysteresis=0.5)
    mask = (t .>= t_start - 1e-10) .& (t .<= t_stop + 1e-10)
    if count(mask) < 5
        return Dict{String, Any}("t_start" => t_start, "t_end" => t_stop,
                                 "n_samples" => count(mask), "n_periods" => 0,
                                 "cd_mean" => count(mask) > 0 ? mean(cd[mask]) : nothing,
                                 "cl_amp" => nothing, "cl_rms2" => nothing,
                                 "strouhal" => nothing, "strouhal_vy_fft" => nothing)
    end

    tw = t[mask]
    cdw = cd[mask]
    clw = cl[mask]
    vyw = vy[mask]

    dt_med = median(diff(tw))
    half_k = max(0, floor(Int, 0.5 * smooth_window / dt_med))
    n = length(clw)
    cl_s = similar(clw)
    for i in 1:n
        lo = max(1, i - half_k)
        hi = min(n, i + half_k)
        cl_s[i] = mean(@view clw[lo:hi])
    end

    cl_c = cl_s .- mean(cl_s)
    rms = sqrt(mean(abs2, cl_c))
    cl_rms2 = sqrt(2.0) * rms

    # Upward zero crossings with hysteresis
    armed = false
    crossings = Float64[]
    for i in 2:n
        if cl_c[i - 1] < -hysteresis * rms
            armed = true
        end
        if armed && cl_c[i - 1] <= 0.0 && cl_c[i] > 0.0
            frac = -cl_c[i - 1] / (cl_c[i] - cl_c[i - 1])
            push!(crossings, tw[i - 1] + frac * (tw[i] - tw[i - 1]))
            armed = false
        end
    end

    # DFT Strouhal on wake_vy
    st_vy_fft = _peak_strouhal_dft(tw, vyw, D, U)

    if length(crossings) >= 2
        periods = diff(crossings)
        n_periods = length(periods)
        if minimum(periods) < 0.7 * median(periods)
            @warn "Shortest shedding period ($(minimum(periods))) < 0.7 * median ($(median(periods)))"
        end
        mean_T = (crossings[end] - crossings[1]) / n_periods
        strouhal = D / (U * mean_T)
        mp = (tw .>= crossings[1]) .& (tw .<= crossings[end])
        cd_mean = mean(cdw[mp])
        amps = Float64[]
        for j in 1:n_periods
            mj = (tw .>= crossings[j]) .& (tw .<= crossings[j + 1])
            if any(mj)
                push!(amps, 0.5 * (maximum(cl_s[mj]) - minimum(cl_s[mj])))
            end
        end
        cl_amp = isempty(amps) ? nothing : mean(amps)
    else
        n_periods = 0
        strouhal = nothing
        cd_mean = mean(cdw)
        cl_amp = nothing
    end

    return Dict{String, Any}("t_start" => tw[1],
                             "t_end" => tw[end],
                             "n_samples" => n,
                             "n_periods" => n_periods,
                             "cd_mean" => cd_mean,
                             "cl_amp" => cl_amp,
                             "cl_rms2" => cl_rms2,
                             "strouhal" => strouhal,
                             "strouhal_vy_fft" => st_vy_fft)
end

# ==========================================================================================
# ==== Cache & Execution
# ==========================================================================================
refined = resolution_ratio > 1
min_spacing = cylinder_diameter / resolution
max_spacing = resolution_ratio * min_spacing
resolved_update = isnothing(update_strategy) ?
                  (resolution >= 40 ? ParallelUpdate() : SerialUpdate()) :
                  update_strategy
pst_obj = _resolve_pst(refined, fluid_density, particle_shifting_technique)

resolved_run_name = isempty(run_name) ?
                    _default_run_name(resolution, resolution_ratio, criteria, sort_dt,
                                      nhs_override) : run_name
resolved_run_file = isempty(run_file_name) ?
                    joinpath(output_directory, "$(resolved_run_name).json") :
                    (isabspath(run_file_name) ? run_file_name :
                     joinpath(output_directory, run_file_name))

repo_dir = normpath(joinpath(@__DIR__, "..", ".."))
git_info = _git_info(repo_dir)

run_result = nothing
if !force_rerun && isfile(resolved_run_file)
    cached = JSON.parsefile(resolved_run_file)
    cached_commit = get(get(cached, "metadata", Dict()), "git_commit", "")
    if cached_commit == git_info.commit && !git_info.dirty
        @printf("[cached] %-48s\n", resolved_run_name)
        run_result = cached
    end
end

if isnothing(run_result)
    example_path = joinpath(examples_dir(), "fluid", "vortex_street_2d_refinement.jl")

    n_buffer_refinement_particles = refined ?
                                    ceil(Int, 0.5 * prod(domain_size) / min_spacing^2) : 0
    flow_direction = TP.SVector(1.0, 0.0)
    refinement_criteria_val = if criteria == :spatial
        (SpatialRefinementCriterion(),)
    elseif criteria == :vorticity
        (SpatialRefinementCriterion(),
         VorticityRefinementCriterion(; relative_threshold=vorticity_threshold,
                                      flow_direction))
    else
        error("Unknown criteria: $criteria (expected :vorticity or :spatial)")
    end

    base_overrides = (; tspan=(0.0, t_end), reynolds_number, domain_size, cylinder_center,
                      particle_spacing=max_spacing, min_spacing,
                      sound_speed, fluid_density,
                      viscosity, refinement_shifting,
                      refinement_criteria=refinement_criteria_val,
                      n_buffer_refinement_particles,
                      saving_callback=nothing,
                      info_callback=InfoCallback(interval=1000))

    if !refined
        base_overrides = merge(base_overrides,
                               (; refinement=nothing, refinement_callback=nothing))
    end

    # Pass 1: setup geometry & bounds without running the simulation
    setup_mod = Module()
    trixi_include(setup_mod, example_path;
                  base_overrides...,
                  extra_callback=nothing, nhs=nothing, semi=nothing, ode=nothing,
                  sol=nothing)

    setup_fluid = Base.invokelatest(getglobal, setup_mod, :fluid)
    setup_kernel = Base.invokelatest(getglobal, setup_mod, :smoothing_kernel)
    setup_h = Base.invokelatest(getglobal, setup_mod, :smoothing_length)
    setup_dc = Base.invokelatest(getglobal, setup_mod, :fluid_density_calculator)
    setup_nbuf = Base.invokelatest(getglobal, setup_mod, :n_buffer_particles)
    setup_min_corner = Base.invokelatest(getglobal, setup_mod, :min_corner)
    setup_max_corner = Base.invokelatest(getglobal, setup_mod, :max_corner)

    refinement_obj = if refined
        ParticleRefinement(; spacing_ratio=refinement_spacing_ratio,
                           min_spacing, max_spacing,
                           smoothing_length_factor=1.5,
                           reference_density=fluid_density,
                           refinement_criteria=refinement_criteria_val,
                           shifting_technique=refinement_shifting,
                           split_velocity_gradient)
    else
        nothing
    end

    fluid_system = EntropicallyDampedSPHSystem(setup_fluid;
                                               smoothing_kernel=setup_kernel,
                                               smoothing_length=setup_h,
                                               sound_speed,
                                               viscosity,
                                               density_calculator=setup_dc,
                                               shifting_technique=pst_obj,
                                               buffer_size=setup_nbuf,
                                               particle_refinement=refinement_obj)

    nhs = if !isnothing(nhs_override)
        nhs_override
    else
        cell_list = FullGridCellList(; min_corner=setup_min_corner,
                                     max_corner=setup_max_corner,
                                     max_points_per_cell=_cell_capacity(resolution_ratio))
        GridNeighborhoodSearch{2}(; cell_list, update_strategy=resolved_update)
    end

    # Postprocess recording
    time_series = Dict{String, Any}[]
    sensor_pt = [cylinder_center[1] + 2 * cylinder_diameter; cylinder_center[2];;]
    force_scaling = 2.0 / (fluid_density * prescribed_velocity^2 * cylinder_diameter)
    light_mass_threshold = 0.75 * fluid_density * min_spacing^2
    t_wall_start = Ref(time())

    function record_step(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        TP.system_indices(system, semi) == 1 || return nothing
        wall_s = time() - t_wall_start[]

        cylinder_idx = length(semi.systems)
        forces = _wall_force_variable_h(system, semi.systems[cylinder_idx],
                                        v_ode, u_ode, semi)
        cd = force_scaling * forces.total[1]
        cd_p = force_scaling * forces.pressure[1]
        cd_v = force_scaling * forces.viscous[1]
        cl = force_scaling * forces.total[2]

        vals = interpolate_points(sensor_pt, semi, system, v_ode, u_ode;
                                  cut_off_bnd=false)
        wake_vy = vals.velocity[2, 1]

        active = TP.each_active_particle(system)
        n_particles = length(active)
        avg_rho = TP.avg_density(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        n_light = count(p -> TP.hydrodynamic_mass(system, p) < light_mass_threshold, active)

        push!(time_series,
              Dict{String, Any}("t" => t, "cd" => cd, "cd_pressure" => cd_p,
                                "cd_viscous" => cd_v, "cl" => cl,
                                "wake_vy" => wake_vy, "n_particles" => n_particles,
                                "average_density" => avg_rho,
                                "n_light_particles" => n_light,
                                "wall_time_s" => wall_s))
        return nothing
    end

    pp_cb = PostprocessCallback(; dt=postprocess_dt, write_file_interval=0,
                                record=record_step)
    extra_cb = isnothing(sort_dt) ? pp_cb : CallbackSet(pp_cb, SortingCallback(; dt=sort_dt))

    run_overrides = merge(base_overrides,
                          (; fluid_system, nhs, extra_callback=extra_cb))
    if refined
        run_overrides = merge(run_overrides,
                              (; refinement=refinement_obj,
                               refinement_callback=ParticleRefinementCallback(interval=refinement_interval)))
    end

    t_wall_start[] = time()
    wall_time_total_s = @elapsed begin
        run_mod = Module()
        trixi_include(run_mod, example_path; run_overrides...)
    end

    t_vec = Float64[r["t"] for r in time_series]
    cd_vec = Float64[r["cd"] for r in time_series]
    cl_vec = Float64[r["cl"] for r in time_series]
    vy_vec = Float64[r["wake_vy"] for r in time_series]

    main_metrics = compute_shedding_metrics(t_vec, cd_vec, cl_vec, vy_vec;
                                            t_start=t_window_start, t_stop=t_end,
                                            D=cylinder_diameter, U=prescribed_velocity)

    t_mid = 0.5 * (t_window_start + t_end)
    half1 = compute_shedding_metrics(t_vec, cd_vec, cl_vec, vy_vec;
                                     t_start=t_window_start, t_stop=t_mid,
                                     D=cylinder_diameter, U=prescribed_velocity)
    half2 = compute_shedding_metrics(t_vec, cd_vec, cl_vec, vy_vec;
                                     t_start=t_mid, t_stop=t_end,
                                     D=cylinder_diameter, U=prescribed_velocity)

    win_rows = filter(r -> r["t"] >= t_window_start - 1e-10, time_series)
    isempty(win_rows) && (win_rows = [time_series[end]])

    summary = merge(main_metrics,
                    Dict{String, Any}("window_first_half" => half1,
                                      "window_second_half" => half2,
                                      "n_particles_mean" => mean(r["n_particles"]
                                                                 for r in win_rows),
                                      "n_particles_max" => maximum(r["n_particles"]
                                                                   for r in time_series),
                                      "n_light_mean" => mean(r["n_light_particles"]
                                                             for r in win_rows),
                                      "wall_time_total_s" => wall_time_total_s,
                                      "wall_s_per_sim_s" => wall_time_total_s / t_end))

    parameters = Dict{String, Any}("resolution" => resolution,
                                   "resolution_ratio" => resolution_ratio,
                                   "refined" => refined,
                                   "min_spacing" => min_spacing,
                                   "max_spacing" => max_spacing,
                                   "criteria" => refined ? string(criteria) : "none",
                                   "vorticity_threshold" => vorticity_threshold,
                                   "reynolds_number" => reynolds_number,
                                   "domain_size" => collect(domain_size),
                                   "cylinder_diameter" => cylinder_diameter,
                                   "cylinder_center" => collect(cylinder_center),
                                   "t_end" => t_end,
                                   "t_window_start" => t_window_start,
                                   "postprocess_dt" => postprocess_dt,
                                   "sort_dt" => sort_dt,
                                   "viscosity" => string(typeof(viscosity).name.name),
                                   "viscosity_epsilon" => viscosity.epsilon,
                                   "pst_equilibrium" => refinement_shifting.pst_equilibrium,
                                   "theta" => refinement_shifting.theta,
                                   "max_iterations" => refinement_shifting.max_iterations,
                                   "split_velocity_gradient" => split_velocity_gradient,
                                   "refinement_interval" => refinement_interval,
                                   "refinement_spacing_ratio" => refinement_spacing_ratio,
                                   "update_strategy" => string(typeof(resolved_update).name.name))

    metadata = Dict{String, Any}("run_name" => resolved_run_name,
                                 "git_commit" => git_info.commit,
                                 "git_dirty" => git_info.dirty,
                                 "julia_version" => string(VERSION),
                                 "n_threads" => Threads.nthreads(),
                                 "wall_time_s" => wall_time_total_s,
                                 "parameters" => parameters)

    run_result = Dict{String, Any}("metadata" => metadata,
                                   "summary" => summary,
                                   "time_series" => time_series)

    mkpath(dirname(resolved_run_file))
    open(resolved_run_file, "w") do io
        JSON.print(io, run_result, 2)
    end

    @printf("[done]   %-36s Cd=%.4f  Cl=%.4f  St=%.4f  N=%.0f  (%.1fs)\n",
            resolved_run_name,
            something(summary["cd_mean"], NaN),
            something(summary["cl_amp"], NaN),
            something(summary["strouhal"], NaN),
            summary["n_particles_mean"],
            wall_time_total_s)
end

run_result

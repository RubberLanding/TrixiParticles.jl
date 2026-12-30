# Base validation script for the 2D Plane Poiseuille Flow with particle refinement (E2).
#
# Runs a single configuration (`:uniform`, `:box`, or `:walls`) via `trixi_include` of
# `examples/fluid/poiseuille_flow_2d_refinement.jl` with:
# - Volume-weighted L1/L2 velocity and pressure errors over `region` (`x_min < x < x_max`),
#   plus `v_l2_box` inside `[L/2 - box_half_size[1], L/2 + box_half_size[1]] x
#   [H/2 - box_half_size[2], H/2 + box_half_size[2]]`, and least-squares `dp/dx` error.
# - Streamwise `x_profile` (per-bin `v_l2`, `v_bias`, `flux_error` averaged over `t >= t_window_start`).
# - Optional per-region density RMS and intermediate-mass fraction (`compute_region_density = true`).
# - Optional static viscous operator check (`compute_static_viscosity = true`) using
#   TrixiParticles' own `add_dv_viscosity` dispatch on the exact Poiseuille velocity field.
# - Structured JSON output in `run_file_name` (default: `out/<run_name>.json`), with
#   commit-aware caching unless `force_rerun = true`.
#
# Designed to be called directly or via `trixi_include` from the `variation_*.jl` scripts
# with `replace_assignments_recursive=false`.

using TrixiParticles
using JSON
using Printf
using Statistics: mean

const TP = TrixiParticles

# ==========================================================================================
# ==== Overridable Parameters (F1 / Setting I defaults)
# ==========================================================================================
case = :box              # :uniform, :box, or :walls
max_spacing = 0.01
resolution_ratio = 2

channel_height = 0.4
channel_length = 1.0
reynolds_number = 100.0
mean_velocity = 1.0
fluid_density = 1000.0
smoothing_length_ratio = 1.5

box_half_size = (0.2, 0.08)
region = (0.2, 0.8)

t_end = 3.0
t_window_start = 2.0
postprocess_dt = 0.01

viscosity = ViscosityMorris(; nu=mean_velocity * channel_height / reynolds_number,
                            epsilon=1e-6)
refinement_shifting = ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false)
# `nothing` resolves to Setting I when `case != :uniform` and default `ParticleShiftingTechnique()` otherwise.
particle_shifting_technique = nothing
split_velocity_gradient = true
refinement_interval = 10
refinement_spacing_ratio = 1.2
update_strategy = SerialUpdate()

compute_x_profile = true
n_x_bins = 40
compute_region_density = false
compute_static_viscosity = false
static_viscosity_times = nothing  # defaults to `(t_end,)` when `nothing`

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

function _in_box(x, L, H, box_half_size)
    return abs(x[1] - L / 2) < box_half_size[1] &&
           abs(x[2] - H / 2) < box_half_size[2]
end

function _initial_tank(spacing, L, H, fluid_density, U_max, G)
    domain_size = (L, H)
    return RectangularTank(spacing, domain_size, domain_size, fluid_density; n_layers=4,
                           velocity=pos -> _poiseuille_exact_velocity(U_max, H, pos),
                           pressure=pos -> _poiseuille_exact_pressure(G, L, pos),
                           faces=(false, false, true, true), coordinates_eltype=Float64)
end

function _default_run_name(case, max_spacing, actual_min_spacing, resolution_ratio,
                           viscosity, refinement_shifting, particle_shifting_technique,
                           split_velocity_gradient)
    visc_tag = viscosity isa ViscosityAdami ? "adami" :
               viscosity isa ViscosityMorris ? "morris" : "visc"
    if case == :uniform
        return "uniform_dx$(max_spacing)_$(visc_tag)"
    end
    grad_tag = split_velocity_gradient ? "grad" : "nograd"
    psteq_tag = refinement_shifting.pst_equilibrium ? "psteq" : "eq15"
    pst_tag = isnothing(particle_shifting_technique) ? "I" : "custompst"
    return "$(case)_max$(max_spacing)_min$(actual_min_spacing)_r$(resolution_ratio)_$(visc_tag)_$(psteq_tag)_$(pst_tag)_$(grad_tag)"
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

function _compute_poiseuille_errors(system, v_ode, u_ode, semi, U_max, G, H, L, region,
                                    box_half_size)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    particles = TP.each_active_particle(system)

    # sums[1:4]: v_l1 num/den, v_l2 num/den
    # sums[5:9]: least-squares fit ΣV, ΣVx, ΣVx², ΣVp, ΣVxp
    # sums[10:11]: p_l1 num, p_l2 num
    # box_sums[1:2]: v_l2_box num/den
    sums = zeros(11)
    box_sums = zeros(2)

    for p in particles
        x = TP.current_coords(u, system, p)
        V = TP.hydrodynamic_mass(system, p) / TP.current_density(v, system, p)
        v_ex = _poiseuille_exact_velocity(U_max, H, x)
        v_diff = TP.current_velocity(v, system, p) - v_ex

        if region[1] < x[1] < region[2]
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

        if _in_box(x, L, H, box_half_size)
            box_sums[1] += V * TP.dot(v_diff, v_diff)
            box_sums[2] += V * TP.dot(v_ex, v_ex)
        end
    end

    slope = (sums[5] * sums[9] - sums[6] * sums[8]) / (sums[5] * sums[7] - sums[6]^2)
    p_ref = G * L

    return (;
            v_l1=sums[1] / sums[2],
            v_l2=sqrt(sums[3] / sums[4]),
            v_l2_box=box_sums[2] > 0 ? sqrt(box_sums[1] / box_sums[2]) : NaN,
            p_l1=sums[10] / (sums[5] * p_ref),
            p_l2=sqrt(sums[11] / sums[5]) / p_ref,
            dpdx=slope,
            dpdx_error=(slope + G) / G,
            n_particles=length(particles))
end

function _accumulate_x_profile!(x_sums, system, v_ode, u_ode, semi, U_max, H, L, n_x_bins)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)

    for p in TP.each_active_particle(system)
        x = TP.current_coords(u, system, p)
        0 < x[1] < L || continue
        bin = clamp(floor(Int, x[1] / L * n_x_bins) + 1, 1, n_x_bins)

        V = TP.hydrodynamic_mass(system, p) / TP.current_density(v, system, p)
        vel = TP.current_velocity(v, system, p)
        v_ex = _poiseuille_exact_velocity(U_max, H, x)
        v_diff = vel - v_ex

        x_sums[1, bin] += V
        x_sums[2, bin] += V * v_diff[1]
        x_sums[3, bin] += V * TP.dot(v_diff, v_diff)
        x_sums[4, bin] += V * TP.dot(v_ex, v_ex)
        x_sums[5, bin] += V * vel[1]
    end
end

function _compute_region_density_rms(system, v_ode, semi, fluid_density, h_min, h_max,
                                     m_fine, m_coarse, is_refined)
    v = TP.wrap_v(v_ode, system, semi)
    particles = TP.each_active_particle(system)

    if !is_refined
        s2 = sum(p -> (TP.current_density(v, system, p) / fluid_density - 1)^2, particles)
        return (; density_rms_coarse=sqrt(s2 / length(particles)),
                density_rms_graded=nothing,
                density_rms_fine=nothing,
                intermediate_mass_fraction=nothing)
    end

    c_s2, c_n = 0.0, 0
    g_s2, g_n = 0.0, 0
    f_s2, f_n = 0.0, 0
    n_interm = 0

    for p in particles
        h_p = TP.smoothing_length(system, p)
        m_p = TP.hydrodynamic_mass(system, p)
        err2 = (TP.current_density(v, system, p) / fluid_density - 1)^2
        if h_p <= 1.01 * h_min
            f_s2 += err2
            f_n += 1
        elseif h_p >= 0.99 * h_max
            c_s2 += err2
            c_n += 1
        else
            g_s2 += err2
            g_n += 1
        end
        if 1.05 * m_fine < m_p < 0.95 * m_coarse
            n_interm += 1
        end
    end

    return (;
            density_rms_coarse=c_n > 0 ? sqrt(c_s2 / c_n) : nothing,
            density_rms_graded=g_n > 0 ? sqrt(g_s2 / g_n) : nothing,
            density_rms_fine=f_n > 0 ? sqrt(f_s2 / f_n) : nothing,
            intermediate_mass_fraction=n_interm / length(particles))
end

function _evaluate_static_viscosity(semi, v_ode, u_ode, t, U_max, G, H, fluid_density)
    TP.update_systems_and_nhs(v_ode, u_ode, semi, t)
    system = semi.systems[1]
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    coords = TP.current_coordinates(u, system)
    h0 = TP.initial_smoothing_length(system)
    sound_speed_val = system.sound_speed

    n_total = size(v, 2)
    vel_exact = [_poiseuille_exact_velocity(U_max, H, TP.current_coords(u, system, a))
                 for a in 1:n_total]
    acc = zeros(2, n_total)
    w_total = zeros(n_total)
    w_contrast = zeros(n_total)

    TP.foreach_point_neighbor(system, system, coords, coords, semi;
                              points=TP.each_integrated_particle(system)) do a,
                                                                             neighbor,
                                                                             pos_diff,
                                                                             distance
        TP.skip_zero_distance(system) && distance < TP.almostzero(h0) && return

        grad_kernel = TP.symmetric_kernel_grad(system, system, pos_diff, distance, a,
                                               neighbor)
        rho_a = @inbounds TP.current_density(v, system, a)
        rho_b = @inbounds TP.current_density(v, system, neighbor)
        m_a = @inbounds TP.hydrodynamic_mass(system, a)
        m_b = @inbounds TP.hydrodynamic_mass(system, neighbor)
        v_a = vel_exact[a]
        v_b = vel_exact[neighbor]

        dv_pair = @inbounds TP.add_dv_viscosity(zero(v_a), system, system, v, v,
                                                a, neighbor, pos_diff, distance,
                                                sound_speed_val, m_a, m_b, rho_a, rho_b,
                                                v_a, v_b, grad_kernel)
        @inbounds begin
            acc[1, a] += dv_pair[1]
            acc[2, a] += dv_pair[2]
            diss = max(0.0, -m_a * TP.dot(dv_pair, v_a - v_b))
            w_total[a] += diss
            w_contrast[a] += diss * log(m_a / m_b)^2
        end
    end

    active = TP.each_active_particle(system)
    a_exact_x = -G / fluid_density
    target = TP.SVector(a_exact_x, 0.0)
    m_sum = 0.0
    ax_sum = 0.0
    ax2_sum = 0.0
    err_num = 0.0
    err_den = 0.0
    wt = 0.0
    wc = 0.0
    n_core = 0

    for a in active
        x = TP.current_coords(u, system, a)
        (0.4 < x[1] < 0.65 && abs(x[2] - H / 2) < 0.08) || continue

        m_a = TP.hydrodynamic_mass(system, a)
        aa = TP.SVector(acc[1, a], acc[2, a])
        m_sum += m_a
        ax_sum += m_a * aa[1]
        ax2_sum += m_a * aa[1]^2
        err_num += m_a * sum(abs2, aa - target)
        err_den += m_a * sum(abs2, target)
        wt += w_total[a]
        wc += w_contrast[a]
        n_core += 1
    end

    ax_mean = m_sum > 0 ? ax_sum / m_sum : NaN
    ax_var = m_sum > 0 ? max(0.0, ax2_sum / m_sum - ax_mean^2) : NaN

    return Dict("t" => t,
                "n_particles" => n_core,
                "mean_accel_ratio" => ax_mean / a_exact_x,
                "accel_std_G" => sqrt(ax_var) / abs(a_exact_x),
                "accel_l2_error" => err_den > 0 ? sqrt(err_num / err_den) : NaN,
                "rms_mass_contrast_pct" => wt > 0 ? 100 * sqrt(wc / wt) : 0.0)
end

function _static_viscosity_callback(times, U_max, G, H, fluid_density, results)
    fired = falses(length(times))

    function condition(u, t, integrator)
        for i in eachindex(times)
            if !fired[i] && abs(t - times[i]) < 1e-10
                return true
            end
        end
        return false
    end

    function affect!(integrator)
        for i in eachindex(times)
            if !fired[i] && abs(integrator.t - times[i]) < 1e-10
                fired[i] = true
                push!(results,
                      _evaluate_static_viscosity(integrator.p.semi, integrator.u.x[1],
                                                 integrator.u.x[2], integrator.t,
                                                 U_max, G, H, fluid_density))
            end
        end
        return integrator
    end

    function initialize(cb, u, t, integrator)
        for t_check in times
            TP.SciMLBase.add_tstop!(integrator, Float64(t_check))
        end
    end

    return TP.SciMLBase.DiscreteCallback(condition, affect!; initialize,
                                         save_positions=(false, false))
end

function _nearest_x_flux_error(x_profile, target_x)
    isempty(x_profile) && return nothing
    _, idx = findmin(row -> abs(row["x"] - target_x), x_profile)
    return x_profile[idx]["flux_error"]
end

# ==========================================================================================
# ==== Execute Single Run (with commit-aware cache)
# ==========================================================================================
refined = case != :uniform
eff_ratio = refined ? resolution_ratio : 1
actual_min_spacing = max_spacing / eff_ratio

resolved_run_name = isempty(run_name) ?
                    _default_run_name(case, max_spacing, actual_min_spacing, eff_ratio,
                                      viscosity, refinement_shifting,
                                      particle_shifting_technique,
                                      split_velocity_gradient) :
                    run_name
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
        @printf("[cached] %-48s v_l2=%.3f%%  dpdx_err=%+.2f%%\n",
                resolved_run_name, 100 * s["v_l2"], 100 * s["dpdx_error"])
    end
end

if isnothing(run_result)
    U_max = 1.5 * mean_velocity
    nu = mean_velocity * channel_height / reynolds_number
    G = 8 * fluid_density * nu * U_max / channel_height^2

    h_min = smoothing_length_ratio * actual_min_spacing
    h_max = smoothing_length_ratio * max_spacing
    m_fine = fluid_density * actual_min_spacing^2
    m_coarse = fluid_density * max_spacing^2

    pst_obj = _resolve_pst(refined, fluid_density, particle_shifting_technique)

    time_series = Dict{String, Any}[]
    static_viscosity_results = Dict{String, Any}[]
    x_sums = zeros(5, n_x_bins)
    n_win_samples = Ref(0)
    last_sampled_t = Ref(NaN)

    function _sample_recorder(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        TP.system_indices(system, semi) == 1 || return nothing
        t == last_sampled_t[] && return nothing
        last_sampled_t[] = t

        errs = _compute_poiseuille_errors(system, v_ode, u_ode, semi, U_max, G,
                                          channel_height, channel_length, region,
                                          box_half_size)
        row = Dict{String, Any}("t" => t,
                                "v_l1" => errs.v_l1,
                                "v_l2" => errs.v_l2,
                                "v_l2_box" => errs.v_l2_box,
                                "p_l1" => errs.p_l1,
                                "p_l2" => errs.p_l2,
                                "dpdx" => errs.dpdx,
                                "dpdx_error" => errs.dpdx_error,
                                "n_particles" => errs.n_particles)
        if compute_region_density
            drms = _compute_region_density_rms(system, v_ode, semi, fluid_density,
                                               h_min, h_max, m_fine, m_coarse, refined)
            row["density_rms_coarse"] = drms.density_rms_coarse
            row["density_rms_graded"] = drms.density_rms_graded
            row["density_rms_fine"] = drms.density_rms_fine
            row["intermediate_mass_fraction"] = drms.intermediate_mass_fraction
        end
        if compute_x_profile && t >= t_window_start - 1e-10
            _accumulate_x_profile!(x_sums, system, v_ode, u_ode, semi, U_max,
                                   channel_height, channel_length, n_x_bins)
            n_win_samples[] += 1
        end
        push!(time_series, row)
        return errs.v_l2
    end

    pp_callback = PostprocessCallback(; dt=postprocess_dt, v_l2=_sample_recorder,
                                      write_csv=false)

    extra_cbs = Any[]
    if compute_static_viscosity
        sv_times = isnothing(static_viscosity_times) ? (t_end,) : static_viscosity_times
        push!(extra_cbs,
              _static_viscosity_callback(sv_times, U_max, G, channel_height, fluid_density,
                                         static_viscosity_results))
    end
    extra_cb_arg = isempty(extra_cbs) ? nothing : TP.SciMLBase.CallbackSet(extra_cbs...)

    overrides = (; tspan=(0.0, t_end),
                 channel_height,
                 channel_length,
                 reynolds_number,
                 fluid_density,
                 mean_velocity,
                 particle_spacing=max_spacing,
                 resolution_ratio=eff_ratio,
                 smoothing_length_ratio,
                 viscosity,
                 particle_shifting_technique=pst_obj,
                 update_strategy,
                 saving_callback=pp_callback,
                 info_callback=InfoCallback(interval=1000),
                 extra_callback=extra_cb_arg)

    if case == :uniform
        overrides = merge(overrides, (; refinement=nothing, refinement_callback=nothing))
    elseif case == :walls
        overrides = merge(overrides,
                          (;
                           pipe=_initial_tank(actual_min_spacing, channel_length,
                                              channel_height, fluid_density, U_max, G),
                           refinement_shifting,
                           split_velocity_gradient,
                           grading_ratio=refinement_spacing_ratio,
                           refinement_callback=ParticleRefinementCallback(interval=refinement_interval)))
    elseif case == :box
        box_logic = (system, particle, v, u,
                     semi) -> begin
            x = TP.current_coords(u, system, particle)
            return _in_box(x, channel_length, channel_height, box_half_size) ?
                   actual_min_spacing : max_spacing
        end
        refinement_obj = ParticleRefinement(; spacing_ratio=refinement_spacing_ratio,
                                            min_spacing=actual_min_spacing,
                                            max_spacing,
                                            smoothing_length_factor=smoothing_length_ratio,
                                            reference_density=fluid_density,
                                            refinement_criteria=(SpatialRefinementCriterion(),
                                                                 SolutionRefinementCriterion(box_logic)),
                                            splitting_pattern=HexagonalSplitting(),
                                            refinement_shifting=refinement_shifting,
                                            split_velocity_gradient)
        compact_sup = TP.compact_support(WendlandC2Kernel{2}(),
                                         smoothing_length_ratio * max_spacing)
        max_pts = max(400, 7 * ceil(Int, compact_sup / actual_min_spacing)^2)
        overrides = merge(overrides,
                          (;
                           pipe=_initial_tank(max_spacing, channel_length,
                                              channel_height, fluid_density, U_max, G),
                           min_spacing=max_spacing,
                           open_boundary_layers=6,
                           refinement=refinement_obj,
                           refinement_callback=ParticleRefinementCallback(interval=refinement_interval),
                           n_buffer_particles=2 * ceil(Int,
                                                   channel_length * channel_height /
                                                   actual_min_spacing^2),
                           max_points_per_cell=max_pts))
    else
        error("Unknown case: $case (expected :uniform, :box, or :walls)")
    end

    wall_time_s = @elapsed begin
        trixi_include(@__MODULE__,
                      joinpath(examples_dir(), "fluid",
                               "poiseuille_flow_2d_refinement.jl");
                      overrides...)
    end

    x_profile = Dict{String, Any}[]
    if compute_x_profile && n_win_samples[] > 0
        bin_dx = channel_length / n_x_bins
        ref_flux_sum = n_win_samples[] * bin_dx * channel_height * mean_velocity
        for bin in 1:n_x_bins
            V_b = x_sums[1, bin]
            push!(x_profile,
                  Dict("x" => (bin - 0.5) * bin_dx,
                       "v_l2" => x_sums[4, bin] > 0 ?
                                 sqrt(x_sums[3, bin] / x_sums[4, bin]) : NaN,
                       "v_bias" => V_b > 0 ? x_sums[2, bin] / (V_b * U_max) : NaN,
                       "flux_error" => x_sums[5, bin] / ref_flux_sum - 1))
        end
    end

    win_rows = filter(r -> r["t"] >= t_window_start - 1e-10, time_series)
    isempty(win_rows) && (win_rows = [time_series[end]])
    v_l2_vals = [r["v_l2"] for r in win_rows]

    summary = Dict{String, Any}("t_end" => time_series[end]["t"],
                                "t_window_start" => win_rows[1]["t"],
                                "n_window_samples" => length(win_rows),
                                "v_l1" => mean(r["v_l1"] for r in win_rows),
                                "v_l2" => mean(v_l2_vals),
                                "v_l2_box" => mean(r["v_l2_box"] for r in win_rows),
                                "p_l1" => mean(r["p_l1"] for r in win_rows),
                                "p_l2" => mean(r["p_l2"] for r in win_rows),
                                "dpdx_error" => mean(r["dpdx_error"] for r in win_rows),
                                "v_l2_osc_amp" => 0.5 *
                                                  (maximum(v_l2_vals) - minimum(v_l2_vals)),
                                "flux_error_x025" => _nearest_x_flux_error(x_profile, 0.25),
                                "flux_error_x050" => _nearest_x_flux_error(x_profile, 0.50),
                                "flux_error_x075" => _nearest_x_flux_error(x_profile, 0.75),
                                "n_particles_mean" => mean(r["n_particles"]
                                                           for r in win_rows))
    if compute_region_density
        for k in ("density_rms_coarse", "density_rms_graded", "density_rms_fine",
             "intermediate_mass_fraction")
            vals = [r[k] for r in win_rows if !isnothing(r[k])]
            summary[k] = isempty(vals) ? nothing : mean(vals)
        end
    end

    parameters = Dict{String, Any}("case" => string(case),
                                   "refined" => refined,
                                   "max_spacing" => max_spacing,
                                   "min_spacing" => actual_min_spacing,
                                   "resolution_ratio" => eff_ratio,
                                   "refinement_spacing_ratio" => refinement_spacing_ratio,
                                   "smoothing_length_ratio" => smoothing_length_ratio,
                                   "reynolds_number" => reynolds_number,
                                   "channel_height" => channel_height,
                                   "channel_length" => channel_length,
                                   "box_half_size" => collect(box_half_size),
                                   "region" => collect(region),
                                   "t_end" => t_end,
                                   "t_window_start" => t_window_start,
                                   "postprocess_dt" => postprocess_dt,
                                   "viscosity" => string(typeof(viscosity).name.name),
                                   "viscosity_epsilon" => viscosity.epsilon,
                                   "pst_equilibrium" => refinement_shifting.pst_equilibrium,
                                   "theta" => refinement_shifting.theta,
                                   "max_iterations" => refinement_shifting.max_iterations,
                                   "conserve_momentum" => refinement_shifting.conserve_momentum,
                                   "pst_haftu_density" => string(pst_obj.haftu_density),
                                   "pst_momentum_term" => !isnothing(pst_obj.momentum_equation_term),
                                   "split_velocity_gradient" => split_velocity_gradient,
                                   "refinement_interval" => refinement_interval,
                                   "update_strategy" => string(typeof(update_strategy).name.name)
                                   )

    metadata = Dict{String, Any}("run_name" => resolved_run_name,
                                 "git_commit" => git_info.commit,
                                 "git_dirty" => git_info.dirty,
                                 "julia_version" => string(VERSION),
                                 "n_threads" => Threads.nthreads(),
                                 "wall_time_s" => wall_time_s,
                                 "parameters" => parameters)

    run_result = Dict{String, Any}("metadata" => metadata,
                                   "summary" => summary,
                                   "static_viscosity" => static_viscosity_results,
                                   "x_profile" => x_profile,
                                   "time_series" => time_series)

    mkpath(dirname(resolved_run_file))
    open(resolved_run_file, "w") do io
        JSON.print(io, run_result, 2)
    end

    @printf("[done]   %-48s v_l2=%.3f%%  dpdx_err=%+.2f%%  (%.1fs)\n",
            resolved_run_name, 100 * summary["v_l2"], 100 * summary["dpdx_error"],
            wall_time_s)
end

run_result

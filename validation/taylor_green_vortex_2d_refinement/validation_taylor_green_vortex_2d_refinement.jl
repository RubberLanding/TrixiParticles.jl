# Base validation script for the 2D Taylor-Green Vortex with particle refinement (E1).
#
# Runs a single configuration (uniform or refined) via `trixi_include` of
# `examples/fluid/taylor_green_vortex_2d_refinement.jl` with:
# - Fair start: relax perturbed lattice over `[-t_relax, 0]`, then reset `(v, p)` to the
#   exact solution at `t = 0`.
# - Volume-weighted L1/L2 velocity and pressure errors over the whole domain and inside
#   the refined box `[box_min, box_max]`.
# - Global invariants: kinetic energy error and mean velocity drift.
# - Optional per-region density RMS (`compute_region_density = true`).
# - Optional static viscous operator check (`compute_static_viscosity = true`) using
#   TrixiParticles' own `add_dv_viscosity` dispatch on the exact velocity field.
# - Structured JSON output in `run_file_name` (default: `out/<run_name>.json`), with
#   commit-aware caching unless `force_rerun = true`.
#
# Designed to be called directly or via `trixi_include` from the `variation_*.jl` scripts
# with `replace_assignments_recursive=false`.

using TrixiParticles
using PointNeighbors: FullGridCellList
using JSON
using Printf
using Statistics: mean

const TP = TrixiParticles

# ==========================================================================================
# ==== Overridable Parameters (F1 / Setting I defaults)
# ==========================================================================================
n = 40
resolution_ratio = 2
refined = true

refinement_spacing_ratio = 1.2
smoothing_length_factor = 1.0
reynolds_number = 100.0
U = 1.0
sound_speed = 10.0
fluid_density = 1.0

box_min = (0.25, 0.20)
box_max = (0.65, 0.60)

t_relax = 0.2
t_end = 1.0
postprocess_dt = 0.025

viscosity = ViscosityMorris(; nu=U / reynolds_number, epsilon=1e-6)
refinement_shifting = ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false, conserve_momentum=true)
# `nothing` resolves to Setting I when `refined == true` and default Sun2019 when `false`.
particle_shifting_technique = nothing
# `nothing` resolves to `!isnothing(pst_obj)` (EDAC's default).
average_pressure_reduction = nothing
split_velocity_gradient = true
refinement_interval = 10
update_strategy = SerialUpdate()
kernel_grad_formulation = AverageKernelGrad()

compute_static_viscosity = false
static_viscosity_times = (0.0, 0.05)
compute_region_density = false
compute_region_errors = false
max_points_per_cell = nothing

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

function _timer_to_dict(to)
    children = Dict{String, Any}()
    for (k, child) in to.inner_timers
        startswith(k, "~") && continue
        children[k] = _timer_to_dict(child)
    end
    return Dict{String, Any}("time_s" => TP.TimerOutputs.time(to) / 1e9,
                             "ncalls" => TP.TimerOutputs.ncalls(to),
                             "children" => children)
end

function _timer_path_s(tree::Dict{String, Any}, keys...)
    cur = tree
    for k in keys
        children = get(cur, "children", nothing)
        isnothing(children) && return 0.0
        haskey(children, k) || return 0.0
        cur = children[k]
    end
    return Float64(get(cur, "time_s", 0.0))
end

function _extract_timing_breakdown(to, sim_duration)
    tree = _timer_to_dict(to)
    total_timed_s = TP.TimerOutputs.tottime(to) / 1e9
    tree["total_timed_s"] = total_timed_s

    kick_s = _timer_path_s(tree, "kick!")
    drift_s = _timer_path_s(tree, "drift!")
    update_sys_nhs_s = _timer_path_s(tree, "kick!", "update systems and nhs")
    nhs_in_kick_s = _timer_path_s(tree, "kick!", "update systems and nhs", "update nhs")
    rhs_interaction_s = _timer_path_s(tree, "kick!", "system interaction")
    rhs_system_update_s = max(0.0, update_sys_nhs_s - nhs_in_kick_s)

    rhs_s = max(0.0, kick_s - nhs_in_kick_s) + drift_s
    nhs_s = nhs_in_kick_s
    refinement_s = _timer_path_s(tree, "refinement")
    refinement_startup_s = _timer_path_s(tree, "refinement startup")
    postprocess_s = _timer_path_s(tree, "apply postprocess cb")
    other_s = max(0.0,
                  total_timed_s - (rhs_s + nhs_s + refinement_s + refinement_startup_s +
                   postprocess_s))

    inv_sim = sim_duration > 0 ? 1.0 / sim_duration : 0.0
    inv_pct = total_timed_s > 0 ? 100.0 / total_timed_s : 0.0

    return (; tree,
            breakdown=Dict{String, Any}("total_timed_s" => total_timed_s,
                                        "rhs_s" => rhs_s,
                                        "rhs_interaction_s" => rhs_interaction_s,
                                        "rhs_system_update_s" => rhs_system_update_s,
                                        "drift_s" => drift_s,
                                        "nhs_s" => nhs_s,
                                        "refinement_s" => refinement_s,
                                        "refinement_startup_s" => refinement_startup_s,
                                        "postprocess_s" => postprocess_s,
                                        "other_s" => other_s,
                                        "rhs_s_per_sim_s" => rhs_s * inv_sim,
                                        "nhs_s_per_sim_s" => nhs_s * inv_sim,
                                        "refinement_s_per_sim_s" => refinement_s * inv_sim,
                                        "other_s_per_sim_s" => (other_s + postprocess_s +
                                                                refinement_startup_s) *
                                                               inv_sim,
                                        "rhs_pct" => rhs_s * inv_pct,
                                        "nhs_pct" => nhs_s * inv_pct,
                                        "refinement_pct" => refinement_s * inv_pct,
                                        "other_pct" => (other_s + postprocess_s +
                                                        refinement_startup_s) * inv_pct))
end

function _tgv_exact_velocity(U, b, x, t)
    return U * exp(b * t) *
           TP.SVector(-cos(2pi * x[1]) * sin(2pi * x[2]),
                      sin(2pi * x[1]) * cos(2pi * x[2]))
end

function _tgv_exact_pressure(U, b, x, t)
    return -U^2 * exp(2 * b * t) * (cos(4pi * x[1]) + cos(4pi * x[2])) / 4
end

_tgv_exact_ke(U, b, t) = U^2 / 4 * exp(2 * b * t)

function _in_box(x, box_min, box_max)
    return box_min[1] < x[1] < box_max[1] && box_min[2] < x[2] < box_max[2]
end

function _default_run_name(n, resolution_ratio, refined, viscosity, refinement_shifting,
                           particle_shifting_technique, split_velocity_gradient)
    visc_tag = viscosity isa ViscosityAdami ? "adami" :
               viscosity isa ViscosityMorris ? "morris" : "visc"
    if !refined
        return "uniform_n$(n)_$(visc_tag)"
    end
    grad_tag = split_velocity_gradient ? "grad" : "nograd"
    psteq_tag = refinement_shifting.pst_equilibrium ? "psteq" : "eq15"
    pst_tag = isnothing(particle_shifting_technique) ? "I" : "custompst"
    return "refined_n$(n)_$(n * resolution_ratio)_$(visc_tag)_$(psteq_tag)_$(pst_tag)_$(grad_tag)"
end

function _resolve_pst(refined, particle_shifting_technique)
    if !isnothing(particle_shifting_technique)
        return particle_shifting_technique
    end
    if refined
        return ConsistentShiftingSun2019(; sound_speed_factor=0.1, haftu_density=1.0,
                                         haftu_tensile_term=false,
                                         momentum_equation_term=nothing)
    end
    return ConsistentShiftingSun2019(; sound_speed_factor=0.1)
end

function _compute_tgv_errors(system, v_ode, u_ode, semi, t, U, b, box_min, box_max)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    particles = TP.each_active_particle(system)

    volume(p) = TP.hydrodynamic_mass(system, p) / TP.current_density(v, system, p)

    total_volume = 0.0
    total_mass = 0.0
    p_vol_sum = 0.0
    mom_sum = TP.SVector(0.0, 0.0)
    ke = 0.0

    for p in particles
        m = TP.hydrodynamic_mass(system, p)
        V = m / TP.current_density(v, system, p)
        vel = TP.current_velocity(v, system, p)
        total_volume += V
        total_mass += m
        p_vol_sum += V * TP.current_pressure(v, system, p)
        mom_sum += m * vel
        ke += 0.5 * m * sum(abs2, vel)
    end
    p_mean = p_vol_sum / total_volume

    d_sums = zeros(6)
    b_sums = zeros(6)
    d_pmax = 0.0
    b_pmax = 0.0
    b_vol = 0.0

    for p in particles
        x = TP.current_coords(u, system, p)
        V = volume(p)
        v_ex = _tgv_exact_velocity(U, b, x, t)
        v_diff = TP.current_velocity(v, system, p) - v_ex
        p_ex = _tgv_exact_pressure(U, b, x, t)
        p_diff = TP.current_pressure(v, system, p) - p_mean - p_ex

        dv1 = V * TP.norm(v_diff)
        ve1 = V * TP.norm(v_ex)
        dv2 = V * TP.dot(v_diff, v_diff)
        ve2 = V * TP.dot(v_ex, v_ex)
        dp1 = V * abs(p_diff)
        dp2 = V * p_diff^2

        d_sums[1] += dv1
        d_sums[2] += ve1
        d_sums[3] += dv2
        d_sums[4] += ve2
        d_sums[5] += dp1
        d_sums[6] += dp2
        d_pmax = max(d_pmax, abs(p_ex))

        if _in_box(x, box_min, box_max)
            b_sums[1] += dv1
            b_sums[2] += ve1
            b_sums[3] += dv2
            b_sums[4] += ve2
            b_sums[5] += dp1
            b_sums[6] += dp2
            b_pmax = max(b_pmax, abs(p_ex))
            b_vol += V
        end
    end

    ke_exact = _tgv_exact_ke(U, b, t)
    v_rms_exact = sqrt(2 * ke_exact / total_mass)
    mean_velocity_drift = TP.norm(mom_sum / total_mass) / v_rms_exact

    return (;
            v_l1=d_sums[1] / d_sums[2],
            v_l2=sqrt(d_sums[3] / d_sums[4]),
            p_l1=d_sums[5] / (total_volume * d_pmax),
            p_l2=sqrt(d_sums[6] / total_volume) / d_pmax,
            v_l1_box=b_sums[1] / b_sums[2],
            v_l2_box=sqrt(b_sums[3] / b_sums[4]),
            p_l1_box=b_sums[5] / (b_vol * b_pmax),
            p_l2_box=sqrt(b_sums[6] / b_vol) / b_pmax,
            kinetic_energy=ke,
            kinetic_energy_exact=ke_exact,
            kinetic_energy_error=(ke - ke_exact) / ke_exact,
            mean_velocity_drift,
            n_particles=length(particles))
end

function _compute_region_density_rms(system, v_ode, semi, fluid_density, h_min, h_max,
                                     is_refined)
    v = TP.wrap_v(v_ode, system, semi)
    particles = TP.each_active_particle(system)

    if !is_refined
        s2 = sum(p -> (TP.current_density(v, system, p) / fluid_density - 1)^2, particles)
        return (; density_rms_coarse=sqrt(s2 / length(particles)),
                density_rms_graded=nothing,
                density_rms_fine=nothing)
    end

    c_s2, c_n = 0.0, 0
    g_s2, g_n = 0.0, 0
    f_s2, f_n = 0.0, 0

    for p in particles
        h_p = TP.smoothing_length(system, p)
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
    end

    return (;
            density_rms_coarse=c_n > 0 ? sqrt(c_s2 / c_n) : nothing,
            density_rms_graded=g_n > 0 ? sqrt(g_s2 / g_n) : nothing,
            density_rms_fine=f_n > 0 ? sqrt(f_s2 / f_n) : nothing)
end

function _compute_region_errors(system, v_ode, u_ode, semi, t, U, b, h_min, h_max,
                                is_refined)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    particles = TP.each_active_particle(system)

    total_volume = 0.0
    p_vol_sum = 0.0
    for p in particles
        V = TP.hydrodynamic_mass(system, p) / TP.current_density(v, system, p)
        total_volume += V
        p_vol_sum += V * TP.current_pressure(v, system, p)
    end
    p_mean = p_vol_sum / total_volume
    p_amp = U^2 * exp(2 * b * t) / 2

    # Per-region accumulators: (dv2, ve2, dp2, vol, count)
    c_dv2, c_ve2, c_dp2, c_vol, c_n = 0.0, 0.0, 0.0, 0.0, 0
    g_dv2, g_ve2, g_dp2, g_vol, g_n = 0.0, 0.0, 0.0, 0.0, 0
    f_dv2, f_ve2, f_dp2, f_vol, f_n = 0.0, 0.0, 0.0, 0.0, 0

    for p in particles
        x = TP.current_coords(u, system, p)
        V = TP.hydrodynamic_mass(system, p) / TP.current_density(v, system, p)
        v_ex = _tgv_exact_velocity(U, b, x, t)
        v_diff = TP.current_velocity(v, system, p) - v_ex
        p_ex = _tgv_exact_pressure(U, b, x, t)
        p_diff = TP.current_pressure(v, system, p) - p_mean - p_ex

        dv2 = V * TP.dot(v_diff, v_diff)
        ve2 = V * TP.dot(v_ex, v_ex)
        dp2 = V * p_diff^2

        if !is_refined
            c_dv2 += dv2
            c_ve2 += ve2
            c_dp2 += dp2
            c_vol += V
            c_n += 1
        else
            h_p = TP.smoothing_length(system, p)
            if h_p <= 1.01 * h_min
                f_dv2 += dv2
                f_ve2 += ve2
                f_dp2 += dp2
                f_vol += V
                f_n += 1
            elseif h_p >= 0.99 * h_max
                c_dv2 += dv2
                c_ve2 += ve2
                c_dp2 += dp2
                c_vol += V
                c_n += 1
            else
                g_dv2 += dv2
                g_ve2 += ve2
                g_dp2 += dp2
                g_vol += V
                g_n += 1
            end
        end
    end

    rel_v(dv2, ve2, cnt) = (cnt > 0 && ve2 > 0) ? sqrt(dv2 / ve2) : nothing
    rel_p(dp2, vol,
          cnt) = (cnt > 0 && vol > 0 && p_amp > 0) ? sqrt(dp2 / vol) / p_amp :
                 nothing

    return (;
            v_l2_coarse=rel_v(c_dv2, c_ve2, c_n),
            v_l2_graded=rel_v(g_dv2, g_ve2, g_n),
            v_l2_fine=rel_v(f_dv2, f_ve2, f_n),
            p_l2_coarse=rel_p(c_dp2, c_vol, c_n),
            p_l2_graded=rel_p(g_dp2, g_vol, g_n),
            p_l2_fine=rel_p(f_dp2, f_vol, f_n),
            n_particles_coarse=c_n,
            n_particles_graded=g_n,
            n_particles_fine=f_n)
end

function _evaluate_static_viscosity(semi, v_ode, u_ode, t, U, b)
    TP.update_systems_and_nhs(v_ode, u_ode, semi, t)
    system = semi.systems[1]
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    coords = TP.current_coordinates(u, system)
    h0 = TP.initial_smoothing_length(system)
    sound_speed_val = system.sound_speed

    n_total = size(v, 2)
    vel_exact = [_tgv_exact_velocity(U, b, TP.current_coords(u, system, a), t)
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
    E_exact = 0.0
    P_visc = 0.0
    err_num = 0.0
    err_den = 0.0
    wt = 0.0
    wc = 0.0

    for a in active
        m_a = TP.hydrodynamic_mass(system, a)
        va = vel_exact[a]
        aa = TP.SVector(acc[1, a], acc[2, a])
        target = b * va
        E_exact += 0.5 * m_a * sum(abs2, va)
        P_visc += m_a * TP.dot(va, aa)
        err_num += m_a * sum(abs2, aa - target)
        err_den += m_a * sum(abs2, target)
        wt += w_total[a]
        wc += w_contrast[a]
    end

    return Dict("t" => t,
                "n_particles" => length(active),
                "power_ratio" => P_visc / (2 * abs(b) * E_exact),
                "accel_l2_error" => sqrt(err_num / err_den),
                "rms_mass_contrast_pct" => wt > 0 ? 100 * sqrt(wc / wt) : 0.0)
end

function _reset_to_exact_callback(U, b)
    done = Ref(false)
    condition(u, t, integrator) = !done[] && abs(t) < 1e-12

    function affect!(integrator)
        semi = integrator.p.semi
        system = semi.systems[1]
        v = TP.wrap_v(integrator.u.x[1], system, semi)
        u = TP.wrap_u(integrator.u.x[2], system, semi)
        pressure_row = size(v, 1)

        for p in TP.each_active_particle(system)
            x = TP.current_coords(u, system, p)
            v_ex = _tgv_exact_velocity(U, b, x, 0.0)
            v[1, p] = v_ex[1]
            v[2, p] = v_ex[2]
            v[pressure_row, p] = _tgv_exact_pressure(U, b, x, 0.0)
        end

        done[] = true
        return integrator
    end

    initialize(cb, u, t, integrator) = TP.SciMLBase.add_tstop!(integrator, 0.0)
    return TP.SciMLBase.DiscreteCallback(condition, affect!; initialize,
                                         save_positions=(false, false))
end

function _static_viscosity_callback(times, U, b, results)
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
                                                 integrator.u.x[2], integrator.t, U, b))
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

# ==========================================================================================
# ==== Execute Single Run (with commit-aware cache)
# ==========================================================================================
resolved_run_name = isempty(run_name) ?
                    _default_run_name(n, resolution_ratio, refined, viscosity,
                                      refinement_shifting, particle_shifting_technique,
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
        @printf("[cached] %-44s v_l2=%.3f%%  v_l2_box=%.3f%%  ke=%.2f%%\n",
                resolved_run_name, 100 * s["v_l2"], 100 * s["v_l2_box"],
                100 * s["kinetic_energy_error"])
    end
end

if isnothing(run_result)
    particle_spacing = 1.0 / n
    min_spacing = refined ? 1.0 / (n * resolution_ratio) : particle_spacing
    max_spacing = particle_spacing
    b_tgv = -8pi^2 / reynolds_number
    nu = U / reynolds_number

    h_min = smoothing_length_factor * min_spacing
    h_max = smoothing_length_factor * max_spacing
    dt_max = min(h_min / (4 * (sound_speed + U)), h_min^2 / (8 * nu))

    box_logic = (system, particle, v, u,
                 semi) -> begin
        pos = TP.current_coords(u, system, particle)
        return _in_box(pos, box_min, box_max) ? min_spacing : max_spacing
    end

    refinement_obj = refined ?
                     ParticleRefinement(; spacing_ratio=refinement_spacing_ratio,
                                        smoothing_length_factor, min_spacing, max_spacing,
                                        reference_density=fluid_density,
                                        refinement_shifting=refinement_shifting,
                                        split_velocity_gradient,
                                        kernel_grad_formulation,
                                        refinement_criteria=(SolutionRefinementCriterion(box_logic),)) :
                     nothing

    pst_obj = _resolve_pst(refined, particle_shifting_technique)
    avg_pressure_reduction = isnothing(average_pressure_reduction) ? !isnothing(pst_obj) :
                             Bool(average_pressure_reduction)

    min_corner = [0.0, 0.0]
    max_corner = [1.0, 1.0]
    resolved_max_points_per_cell = isnothing(max_points_per_cell) ?
                                   max(400, ceil(Int, 2.5 * (3 * resolution_ratio)^2)) :
                                   max_points_per_cell
    nhs_obj = GridNeighborhoodSearch{2}(; update_strategy,
                                        periodic_box=PeriodicBox(; min_corner, max_corner),
                                        cell_list=FullGridCellList(; min_corner, max_corner,
                                                                   max_points_per_cell=resolved_max_points_per_cell))

    time_series = Dict{String, Any}[]
    static_viscosity_results = Dict{String, Any}[]
    last_sampled_t = Ref(NaN)

    function _sample_recorder(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        TP.system_indices(system, semi) == 1 || return nothing
        t < -1e-12 && return nothing
        t == last_sampled_t[] && return nothing
        last_sampled_t[] = t

        errs = _compute_tgv_errors(system, v_ode, u_ode, semi, t, U, b_tgv, box_min,
                                   box_max)
        row = Dict{String, Any}("t" => t,
                                "v_l1" => errs.v_l1,
                                "v_l2" => errs.v_l2,
                                "p_l1" => errs.p_l1,
                                "p_l2" => errs.p_l2,
                                "v_l1_box" => errs.v_l1_box,
                                "v_l2_box" => errs.v_l2_box,
                                "p_l1_box" => errs.p_l1_box,
                                "p_l2_box" => errs.p_l2_box,
                                "kinetic_energy" => errs.kinetic_energy,
                                "kinetic_energy_exact" => errs.kinetic_energy_exact,
                                "kinetic_energy_error" => errs.kinetic_energy_error,
                                "mean_velocity_drift" => errs.mean_velocity_drift,
                                "n_particles" => errs.n_particles)
        if compute_region_density
            drms = _compute_region_density_rms(system, v_ode, semi, fluid_density,
                                               h_min, h_max, refined)
            row["density_rms_coarse"] = drms.density_rms_coarse
            row["density_rms_graded"] = drms.density_rms_graded
            row["density_rms_fine"] = drms.density_rms_fine
        end
        if compute_region_errors
            rerrs = _compute_region_errors(system, v_ode, u_ode, semi, t, U, b_tgv,
                                           h_min, h_max, refined)
            row["v_l2_coarse"] = rerrs.v_l2_coarse
            row["v_l2_graded"] = rerrs.v_l2_graded
            row["v_l2_fine"] = rerrs.v_l2_fine
            row["p_l2_coarse"] = rerrs.p_l2_coarse
            row["p_l2_graded"] = rerrs.p_l2_graded
            row["p_l2_fine"] = rerrs.p_l2_fine
            row["n_particles_coarse"] = rerrs.n_particles_coarse
            row["n_particles_graded"] = rerrs.n_particles_graded
            row["n_particles_fine"] = rerrs.n_particles_fine
        end
        push!(time_series, row)
        return errs.v_l2
    end

    pp_callback = PostprocessCallback(; dt=postprocess_dt, v_l2=_sample_recorder,
                                      write_csv=false)

    extra_cbs = Any[_reset_to_exact_callback(U, b_tgv)]
    if compute_static_viscosity
        push!(extra_cbs,
              _static_viscosity_callback(static_viscosity_times, U, b_tgv,
                                         static_viscosity_results))
    end
    push!(extra_cbs, InfoCallback(interval=1000))

    TP.reset_timer!(TP.timer())
    wall_time_s = @elapsed begin
        trixi_include(@__MODULE__,
                      joinpath(examples_dir(), "fluid",
                               "taylor_green_vortex_2d_refinement.jl");
                      tspan=(-t_relax, t_end),
                      particle_spacing, min_spacing, max_spacing,
                      reynolds_number, U, fluid_density, sound_speed,
                      smoothing_length_factor,
                      viscosity,
                      shifting_technique=pst_obj,
                      average_pressure_reduction=avg_pressure_reduction,
                      refinement=refinement_obj,
                      refinement_callback=refined ?
                                          ParticleRefinementCallback(interval=refinement_interval) :
                                          nothing,
                      n_buffer_particles=refined ? ceil(Int, 2 / min_spacing^2) : nothing,
                      nhs=nhs_obj,
                      dt_max,
                      saving_callback=nothing,
                      pp_callback,
                      info_callback=TP.SciMLBase.CallbackSet(extra_cbs...))
    end
    timing_info = _extract_timing_breakdown(TP.timer(), t_relax + t_end)

    t_win_start = min(0.25, t_end / 4)
    win_rows = filter(r -> r["t"] >= t_win_start - 1e-10, time_series)
    end_row = time_series[end]
    start_row = win_rows[1]
    dt_growth = end_row["t"] - start_row["t"]

    summary = Dict{String, Any}("t_end" => end_row["t"],
                                "t_window_start" => start_row["t"],
                                "v_l1" => end_row["v_l1"],
                                "v_l2" => end_row["v_l2"],
                                "p_l1" => end_row["p_l1"],
                                "p_l2" => end_row["p_l2"],
                                "v_l1_box" => end_row["v_l1_box"],
                                "v_l2_box" => end_row["v_l2_box"],
                                "p_l1_box" => end_row["p_l1_box"],
                                "p_l2_box" => end_row["p_l2_box"],
                                "v_l2_mean" => mean(r["v_l2"] for r in win_rows),
                                "v_l2_box_mean" => mean(r["v_l2_box"] for r in win_rows),
                                "growth_rate" => dt_growth > 0 ?
                                                 (end_row["v_l2"] - start_row["v_l2"]) /
                                                 dt_growth : 0.0,
                                "growth_rate_box" => dt_growth > 0 ?
                                                     (end_row["v_l2_box"] -
                                                      start_row["v_l2_box"]) / dt_growth :
                                                     0.0,
                                "kinetic_energy_error" => end_row["kinetic_energy_error"],
                                "mean_velocity_drift" => end_row["mean_velocity_drift"],
                                "n_particles_mean" => mean(r["n_particles"]
                                                           for r in time_series),
                                "timing_breakdown" => timing_info.breakdown)
    if compute_region_density
        summary["density_rms_coarse"] = end_row["density_rms_coarse"]
        summary["density_rms_graded"] = end_row["density_rms_graded"]
        summary["density_rms_fine"] = end_row["density_rms_fine"]
    end
    if compute_region_errors
        summary["v_l2_coarse"] = end_row["v_l2_coarse"]
        summary["v_l2_graded"] = end_row["v_l2_graded"]
        summary["v_l2_fine"] = end_row["v_l2_fine"]
        summary["p_l2_coarse"] = end_row["p_l2_coarse"]
        summary["p_l2_graded"] = end_row["p_l2_graded"]
        summary["p_l2_fine"] = end_row["p_l2_fine"]
        summary["n_particles_coarse"] = end_row["n_particles_coarse"]
        summary["n_particles_graded"] = end_row["n_particles_graded"]
        summary["n_particles_fine"] = end_row["n_particles_fine"]
    end

    parameters = Dict{String, Any}("n" => n,
                                   "resolution_ratio" => resolution_ratio,
                                   "refined" => refined,
                                   "min_spacing" => min_spacing,
                                   "max_spacing" => max_spacing,
                                   "refinement_spacing_ratio" => refinement_spacing_ratio,
                                   "smoothing_length_factor" => smoothing_length_factor,
                                   "reynolds_number" => reynolds_number,
                                   "box_min" => collect(box_min),
                                   "box_max" => collect(box_max),
                                   "t_relax" => t_relax,
                                   "t_end" => t_end,
                                   "postprocess_dt" => postprocess_dt,
                                   "viscosity" => string(typeof(viscosity).name.name),
                                   "viscosity_epsilon" => viscosity.epsilon,
                                   "pst_equilibrium" => refinement_shifting.pst_equilibrium,
                                   "theta" => refinement_shifting.theta,
                                   "max_iterations" => refinement_shifting.max_iterations,
                                   "conserve_momentum" => refinement_shifting.conserve_momentum,
                                   "pst_haftu_density" => string(pst_obj.haftu_density),
                                   "pst_momentum_term" => !isnothing(pst_obj.momentum_equation_term),
                                   "average_pressure_reduction" => avg_pressure_reduction,
                                   "split_velocity_gradient" => split_velocity_gradient,
                                   "refinement_interval" => refinement_interval,
                                   "update_strategy" => string(typeof(update_strategy).name.name),
                                   "kernel_grad_formulation" => string(typeof(kernel_grad_formulation).name.name)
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
                                   "timing" => timing_info.tree,
                                   "static_viscosity" => static_viscosity_results,
                                   "time_series" => time_series)

    mkpath(dirname(resolved_run_file))
    open(resolved_run_file, "w") do io
        JSON.print(io, run_result, 2)
    end

    @printf("[done]   %-44s v_l2=%.3f%%  v_l2_box=%.3f%%  ke=%.2f%%  (%.1fs)\n",
            resolved_run_name, 100 * summary["v_l2"], 100 * summary["v_l2_box"],
            100 * summary["kinetic_energy_error"], wall_time_s)
end

run_result

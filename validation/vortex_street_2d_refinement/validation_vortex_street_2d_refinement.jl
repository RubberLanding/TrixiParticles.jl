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
nhs_type = :grid              # :grid or :tree (`nhs_override` takes precedence if set)
tree_max_level = nothing      # `nothing` resolves to max(1, ceil(Int, log2(resolution_ratio))) when refined
nhs_override = nothing        # Optional NHS override (e.g. TreeNeighborhoodSearch)
kernel_grad_formulation = AverageKernelGrad()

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

function _default_run_name(resolution, resolution_ratio, criteria, sort_dt,
                           nhs_override, nhs_type, kernel_grad_formulation)
    sort_tag = isnothing(sort_dt) ? "_nosort" : ""
    nhs_tag = !isnothing(nhs_override) ? "_customnhs" :
              (nhs_type == :tree ? "_tree" : "")
    kgrad_tag = kernel_grad_formulation isa AverageSmoothingLengthKernelGrad ? "_avgh" : ""
    if resolution_ratio == 1
        return "uniform_D$(resolution)$(sort_tag)$(nhs_tag)$(kgrad_tag)"
    end
    return "refined_D$(resolution)_r$(resolution_ratio)_$(criteria)$(sort_tag)$(nhs_tag)$(kgrad_tag)"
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

function _timer_path_s(tree::AbstractDict{String, Any}, keys...)
    cur = tree
    for k in keys
        children = get(cur, "children", nothing)
        isnothing(children) && return 0.0
        haskey(children, k) || return 0.0
        cur = children[k]
    end
    return Float64(get(cur, "time_s", 0.0))
end

function _build_refinement_node(node::AbstractDict{String, Any}, ref_s, ref_ncalls,
                                n_particles_mean_all)
    t_s = Float64(get(node, "time_s", 0.0))
    ncalls = Int(get(node, "ncalls", 0))
    children_out = Dict{String, Any}()
    for (k, v) in get(node, "children", Dict{String, Any}())
        children_out[k] = _build_refinement_node(v, ref_s, ref_ncalls, n_particles_mean_all)
    end
    denom_call = ref_ncalls > 0 ? ref_ncalls : 0
    denom_pcall = (ref_ncalls > 0 && n_particles_mean_all > 0) ?
                  (n_particles_mean_all * ref_ncalls) : 0.0
    return Dict{String, Any}("time_s" => t_s,
                             "ncalls" => ncalls,
                             "pct_of_refinement" => ref_s > 0 ? 100.0 * t_s / ref_s : 0.0,
                             "ms_per_refinement_call" => denom_call > 0 ?
                                                         1e3 * t_s / denom_call : 0.0,
                             "us_per_particle_call" => denom_pcall > 0 ?
                                                       1e6 * t_s / denom_pcall : 0.0,
                             "children" => children_out)
end

function _phase_entry(t_s, ref_s, ref_ncalls, n_particles_mean_all)
    denom_pcall = (ref_ncalls > 0 && n_particles_mean_all > 0) ?
                  (n_particles_mean_all * ref_ncalls) : 0.0
    return Dict{String, Any}("time_s" => t_s,
                             "pct_of_refinement" => ref_s > 0 ? 100.0 * t_s / ref_s : 0.0,
                             "ms_per_call" => ref_ncalls > 0 ? 1e3 * t_s / ref_ncalls : 0.0,
                             "us_per_particle_call" => denom_pcall > 0 ?
                                                       1e6 * t_s / denom_pcall : 0.0)
end

function _substep_entry(t_s, parent_s, ref_ncalls, n_particles_mean_all)
    denom_pcall = (ref_ncalls > 0 && n_particles_mean_all > 0) ?
                  (n_particles_mean_all * ref_ncalls) : 0.0
    return Dict{String, Any}("time_s" => t_s,
                             "pct_of_parent" => parent_s > 0 ? 100.0 * t_s / parent_s : 0.0,
                             "ms_per_refinement_call" => ref_ncalls > 0 ?
                                                         1e3 * t_s / ref_ncalls : 0.0,
                             "us_per_particle_call" => denom_pcall > 0 ?
                                                       1e6 * t_s / denom_pcall : 0.0)
end

function _extract_timing_breakdown_from_tree(tree::AbstractDict{String, Any}, sim_duration,
                                             n_particles_mean_all)
    total_timed_s = Float64(get(tree, "total_timed_s", 0.0))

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
    sorting_s = _timer_path_s(tree, "sorting callback")
    postprocess_s = _timer_path_s(tree, "apply postprocess cb")
    other_s = max(0.0,
                  total_timed_s - (rhs_s + nhs_s + refinement_s + refinement_startup_s +
                   sorting_s + postprocess_s))
    other_total_s = other_s + sorting_s + postprocess_s + refinement_startup_s

    inv_sim = sim_duration > 0 ? 1.0 / sim_duration : 0.0
    inv_pct = total_timed_s > 0 ? 100.0 / total_timed_s : 0.0

    kick_ncalls = Int(get(get(tree["children"], "kick!", Dict{String, Any}()), "ncalls", 0))
    ref_ncalls = Int(get(get(tree["children"], "refinement", Dict{String, Any}()), "ncalls",
                         0))
    denom_stage = (n_particles_mean_all > 0 && kick_ncalls > 0) ?
                  (n_particles_mean_all * kick_ncalls) : 0.0
    to_ns_ps(t_s) = denom_stage > 0 ? 1e9 * t_s / denom_stage : 0.0
    ref_us_per_pcall = (n_particles_mean_all > 0 && ref_ncalls > 0) ?
                       1e6 * refinement_s / (n_particles_mean_all * ref_ncalls) : 0.0

    ref_children = Dict{String, Any}()
    refinement_breakdown = Dict{String, Any}()
    if haskey(tree["children"], "refinement")
        ref_node = tree["children"]["refinement"]
        for (k, v) in ref_node["children"]
            ref_children[k] = _build_refinement_node(v, refinement_s, ref_ncalls,
                                                     n_particles_mean_all)
        end

        shift_s = _timer_path_s(tree, "refinement", "shift")
        upd_sys_s = _timer_path_s(tree, "refinement", "update systems before") +
                    _timer_path_s(tree, "refinement", "update systems after")
        upd_shift_s = _timer_path_s(tree, "refinement", "update shifting")
        crit_s = _timer_path_s(tree, "refinement", "criteria")
        tspace_s = _timer_path_s(tree, "refinement", "target spacing")
        merge_before_s = _timer_path_s(tree, "refinement", "merge before splitting")
        merge_after_s = _timer_path_s(tree, "refinement", "merge after splitting")
        merge_s = merge_before_s + merge_after_s
        split_s = _timer_path_s(tree, "refinement", "split")
        ref_other_s = max(0.0,
                          refinement_s - (shift_s + upd_sys_s + upd_shift_s + crit_s +
                           tspace_s + merge_s + split_s))

        refinement_phases = Dict{String, Any}(
            "shift" => _phase_entry(shift_s, refinement_s, ref_ncalls,
                                    n_particles_mean_all),
            "update_systems" => _phase_entry(upd_sys_s, refinement_s, ref_ncalls,
                                             n_particles_mean_all),
            "update_shifting" => _phase_entry(upd_shift_s, refinement_s, ref_ncalls,
                                              n_particles_mean_all),
            "criteria" => _phase_entry(crit_s, refinement_s, ref_ncalls,
                                       n_particles_mean_all),
            "target_spacing" => _phase_entry(tspace_s, refinement_s, ref_ncalls,
                                             n_particles_mean_all),
            "merge" => _phase_entry(merge_s, refinement_s, ref_ncalls,
                                    n_particles_mean_all),
            "split" => _phase_entry(split_s, refinement_s, ref_ncalls,
                                    n_particles_mean_all),
            "other" => _phase_entry(ref_other_s, refinement_s, ref_ncalls,
                                    n_particles_mean_all)
        )

        # Shift substeps
        sh_comp_s = _timer_path_s(tree, "refinement", "shift", "compute shift")
        sh_apply_s = _timer_path_s(tree, "refinement", "shift", "apply shift")
        sh_apply_nhs_s = _timer_path_s(tree, "refinement", "shift", "apply shift",
                                       "update self nhs")
        sh_apply_other_s = max(0.0, sh_apply_s - sh_apply_nhs_s)
        sh_corr_s = _timer_path_s(tree, "refinement", "shift", "correct properties")
        sh_h_s = _timer_path_s(tree, "refinement", "shift", "smoothing lengths before") +
                 _timer_path_s(tree, "refinement", "shift", "smoothing lengths after")
        sh_nhs_s = _timer_path_s(tree, "refinement", "shift", "update nhs") +
                   _timer_path_s(tree, "refinement", "shift", "update search radii")
        sh_other_s = max(0.0,
                         shift_s - (sh_comp_s + sh_apply_nhs_s + sh_apply_other_s +
                          sh_corr_s + sh_h_s + sh_nhs_s))
        shift_substeps = Dict{String, Any}(
            "compute_shift" => _substep_entry(sh_comp_s, shift_s, ref_ncalls,
                                              n_particles_mean_all),
            "apply_shift_update_self_nhs" => _substep_entry(sh_apply_nhs_s, shift_s,
                                                            ref_ncalls,
                                                            n_particles_mean_all),
            "apply_shift_other" => _substep_entry(sh_apply_other_s, shift_s, ref_ncalls,
                                                  n_particles_mean_all),
            "correct_properties" => _substep_entry(sh_corr_s, shift_s, ref_ncalls,
                                                   n_particles_mean_all),
            "smoothing_lengths" => _substep_entry(sh_h_s, shift_s, ref_ncalls,
                                                  n_particles_mean_all),
            "update_nhs_and_radii" => _substep_entry(sh_nhs_s, shift_s, ref_ncalls,
                                                     n_particles_mean_all),
            "other" => _substep_entry(sh_other_s, shift_s, ref_ncalls,
                                      n_particles_mean_all)
        )

        # Merge substeps (before + after splitting combined)
        mg_partners_s = _timer_path_s(tree, "refinement", "merge before splitting",
                                      "merge partners") +
                        _timer_path_s(tree, "refinement", "merge after splitting",
                                      "merge partners")
        mg_self_nhs_s = _timer_path_s(tree, "refinement", "merge before splitting",
                                      "update self nhs") +
                        _timer_path_s(tree, "refinement", "merge after splitting",
                                      "update self nhs")
        mg_nhs_s = _timer_path_s(tree, "refinement", "merge before splitting",
                                 "update nhs") +
                   _timer_path_s(tree, "refinement", "merge after splitting", "update nhs")
        mg_apply_s = _timer_path_s(tree, "refinement", "merge before splitting",
                                   "apply merging") +
                     _timer_path_s(tree, "refinement", "merge before splitting",
                                   "count pairs") +
                     _timer_path_s(tree, "refinement", "merge after splitting",
                                   "apply merging") +
                     _timer_path_s(tree, "refinement", "merge after splitting",
                                   "count pairs")
        mg_other_s = max(0.0,
                         merge_s - (mg_partners_s + mg_self_nhs_s + mg_nhs_s + mg_apply_s))
        merge_substeps = Dict{String, Any}(
            "merge_partners" => _substep_entry(mg_partners_s, merge_s, ref_ncalls,
                                               n_particles_mean_all),
            "update_self_nhs" => _substep_entry(mg_self_nhs_s, merge_s, ref_ncalls,
                                                n_particles_mean_all),
            "update_nhs" => _substep_entry(mg_nhs_s, merge_s, ref_ncalls,
                                           n_particles_mean_all),
            "apply_merging_and_count" => _substep_entry(mg_apply_s, merge_s, ref_ncalls,
                                                        n_particles_mean_all),
            "other" => _substep_entry(mg_other_s, merge_s, ref_ncalls,
                                      n_particles_mean_all)
        )

        # Split substeps
        sp_cand_s = _timer_path_s(tree, "refinement", "split", "candidates")
        sp_apply_s = _timer_path_s(tree, "refinement", "split", "apply splitting")
        sp_nhs_s = _timer_path_s(tree, "refinement", "split", "update nhs")
        sp_resize_s = _timer_path_s(tree, "refinement", "split", "resize systems")
        sp_other_s = max(0.0,
                         split_s - (sp_cand_s + sp_apply_s + sp_nhs_s + sp_resize_s))
        split_substeps = Dict{String, Any}(
            "candidates" => _substep_entry(sp_cand_s, split_s, ref_ncalls,
                                           n_particles_mean_all),
            "apply_splitting" => _substep_entry(sp_apply_s, split_s, ref_ncalls,
                                                n_particles_mean_all),
            "update_nhs" => _substep_entry(sp_nhs_s, split_s, ref_ncalls,
                                           n_particles_mean_all),
            "resize_systems" => _substep_entry(sp_resize_s, split_s, ref_ncalls,
                                               n_particles_mean_all),
            "other" => _substep_entry(sp_other_s, split_s, ref_ncalls,
                                      n_particles_mean_all)
        )

        refinement_breakdown = Dict{String, Any}("total_s" => refinement_s,
                                                 "ncalls" => ref_ncalls,
                                                 "ms_per_call" => ref_ncalls > 0 ?
                                                                  1e3 * refinement_s /
                                                                  ref_ncalls : 0.0,
                                                 "us_per_particle_call" => ref_us_per_pcall,
                                                 "phases" => refinement_phases,
                                                 "shift_substeps" => shift_substeps,
                                                 "merge_substeps" => merge_substeps,
                                                 "split_substeps" => split_substeps,
                                                 "tree" => ref_children)
    end

    breakdown = Dict{String, Any}("total_timed_s" => total_timed_s,
                                  "kick_ncalls" => kick_ncalls,
                                  "refinement_ncalls" => ref_ncalls,
                                  "n_particles_mean_all" => n_particles_mean_all,
                                  "rhs_s" => rhs_s,
                                  "rhs_interaction_s" => rhs_interaction_s,
                                  "rhs_system_update_s" => rhs_system_update_s,
                                  "drift_s" => drift_s,
                                  "nhs_s" => nhs_s,
                                  "refinement_s" => refinement_s,
                                  "refinement_startup_s" => refinement_startup_s,
                                  "sorting_s" => sorting_s,
                                  "postprocess_s" => postprocess_s,
                                  "other_s" => other_s,
                                  "rhs_s_per_sim_s" => rhs_s * inv_sim,
                                  "rhs_interaction_s_per_sim_s" => rhs_interaction_s *
                                                                   inv_sim,
                                  "rhs_system_update_s_per_sim_s" => rhs_system_update_s *
                                                                     inv_sim,
                                  "drift_s_per_sim_s" => drift_s * inv_sim,
                                  "nhs_s_per_sim_s" => nhs_s * inv_sim,
                                  "refinement_s_per_sim_s" => refinement_s * inv_sim,
                                  "other_s_per_sim_s" => other_total_s * inv_sim,
                                  "rhs_pct" => rhs_s * inv_pct,
                                  "nhs_pct" => nhs_s * inv_pct,
                                  "refinement_pct" => refinement_s * inv_pct,
                                  "other_pct" => other_total_s * inv_pct,
                                  "rhs_ns_per_particle_stage" => to_ns_ps(rhs_s),
                                  "rhs_interaction_ns_per_particle_stage" => to_ns_ps(rhs_interaction_s),
                                  "rhs_system_update_ns_per_particle_stage" => to_ns_ps(rhs_system_update_s),
                                  "drift_ns_per_particle_stage" => to_ns_ps(drift_s),
                                  "nhs_ns_per_particle_stage" => to_ns_ps(nhs_s),
                                  "refinement_ns_per_particle_stage" => to_ns_ps(refinement_s),
                                  "other_ns_per_particle_stage" => to_ns_ps(other_total_s),
                                  "total_timed_ns_per_particle_stage" => to_ns_ps(total_timed_s),
                                  "refinement_us_per_particle_call" => ref_us_per_pcall,
                                  "refinement_children" => ref_children,
                                  "refinement_breakdown" => refinement_breakdown)
    return (; tree, breakdown)
end

function _extract_timing_breakdown(to, sim_duration, n_particles_mean_all)
    tree = _timer_to_dict(to)
    tree["total_timed_s"] = TP.TimerOutputs.tottime(to) / 1e9
    return _extract_timing_breakdown_from_tree(tree, sim_duration, n_particles_mean_all)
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

    TP.foreach_point_neighbor(fluid_system, wall_system,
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

resolved_sort_dt = (nhs_type == :tree && isnothing(nhs_override)) ? nothing : sort_dt
resolved_run_name = isempty(run_name) ?
                    _default_run_name(resolution, resolution_ratio, criteria,
                                      resolved_sort_dt,
                                      nhs_override, nhs_type, kernel_grad_formulation) :
                    run_name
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
    allow_dirty_cache = get(ENV, "ALLOW_DIRTY_CACHE", "0") == "1"
    if cached_commit == git_info.commit && (!git_info.dirty || allow_dirty_cache)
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
                           refinement_shifting=refinement_shifting,
                           split_velocity_gradient,
                           kernel_grad_formulation)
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

    resolved_max_level = isnothing(tree_max_level) ?
                         (refined ? max(1, ceil(Int, log2(resolution_ratio))) : 0) :
                         Int(tree_max_level)
    nhs = if !isnothing(nhs_override)
        nhs_override
    elseif nhs_type == :tree
        cell_list = TP.PointNeighbors.TreeCellList(; min_corner=setup_min_corner,
                                                   max_corner=setup_max_corner,
                                                   max_level=resolved_max_level)
        TP.PointNeighbors.TreeNeighborhoodSearch{2}(; cell_list,
                                                    update_strategy=resolved_update)
    elseif nhs_type == :grid
        cell_list = FullGridCellList(; min_corner=setup_min_corner,
                                     max_corner=setup_max_corner,
                                     max_points_per_cell=_cell_capacity(resolution_ratio))
        GridNeighborhoodSearch{2}(; cell_list, update_strategy=resolved_update)
    else
        error("Unknown nhs_type: $nhs_type (expected :grid or :tree)")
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
    extra_cb = isnothing(resolved_sort_dt) ? pp_cb :
               CallbackSet(pp_cb, SortingCallback(; dt=resolved_sort_dt))

    run_overrides = merge(base_overrides,
                          (; fluid_system, nhs, extra_callback=extra_cb))
    if refined
        run_overrides = merge(run_overrides,
                              (; refinement=refinement_obj,
                               refinement_callback=ParticleRefinementCallback(interval=refinement_interval)))
    end

    TP.reset_timer!(TP.timer())
    t_wall_start[] = time()
    wall_time_total_s = @elapsed begin
        run_mod = Module()
        trixi_include(run_mod, example_path; run_overrides...)
    end

    t_vec = Float64[r["t"] for r in time_series]
    cd_vec = Float64[r["cd"] for r in time_series]
    cl_vec = Float64[r["cl"] for r in time_series]
    vy_vec = Float64[r["wake_vy"] for r in time_series]
    n_particles_mean_all = isempty(time_series) ? 0.0 :
                           mean(r["n_particles"] for r in time_series)
    timing_info = _extract_timing_breakdown(TP.timer(), t_end, n_particles_mean_all)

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
                                      "wall_s_per_sim_s" => wall_time_total_s / t_end,
                                      "timing_breakdown" => timing_info.breakdown))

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
                                   "sort_dt" => resolved_sort_dt,
                                   "viscosity" => string(typeof(viscosity).name.name),
                                   "viscosity_epsilon" => viscosity.epsilon,
                                   "pst_equilibrium" => refinement_shifting.pst_equilibrium,
                                   "theta" => refinement_shifting.theta,
                                   "max_iterations" => refinement_shifting.max_iterations,
                                   "split_velocity_gradient" => split_velocity_gradient,
                                   "refinement_interval" => refinement_interval,
                                   "refinement_spacing_ratio" => refinement_spacing_ratio,
                                   "update_strategy" => string(typeof(resolved_update).name.name),
                                   "nhs_type" => isnothing(nhs_override) ?
                                                 string(nhs_type) :
                                                 "custom",
                                   "nhs_name" => string(typeof(nhs).name.name),
                                   "tree_max_level" => nhs_type == :tree ?
                                                       resolved_max_level : nothing,
                                   "kernel_grad_formulation" => string(typeof(kernel_grad_formulation).name.name)
                                   )

    metadata = Dict{String, Any}("run_name" => resolved_run_name,
                                 "git_commit" => git_info.commit,
                                 "git_dirty" => git_info.dirty,
                                 "julia_version" => string(VERSION),
                                 "n_threads" => Threads.nthreads(),
                                 "wall_time_s" => wall_time_total_s,
                                 "parameters" => parameters)

    run_result = Dict{String, Any}("metadata" => metadata,
                                   "summary" => summary,
                                   "timing" => timing_info.tree,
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

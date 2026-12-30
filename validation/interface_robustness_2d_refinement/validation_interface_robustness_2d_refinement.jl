# Base validation script for the 2D Interface Robustness study (R1-R5).
#
# Runs a single Poiseuille-channel interface configuration via `trixi_include` of
# `examples/fluid/poiseuille_flow_2d_refinement.jl` under F1 / Setting I defaults,
# recording both accuracy metrics (0.2 < x < 0.8 velocity/pressure L2, dpdx_error,
# streamwise x_profile) and robustness metrics (wall penetration count & deepest
# depth, mass_ratio, h_max_ratio, target_spacing range, cell occupancy, and
# 40x32 binned spacing fields at t0 and t_end).
#
# Errors (e.g. cell-capacity overflow in A4, particle-out-of-domain crashes in B5,
# or boundary-range checks on `refinement/interface-robustness`) are caught and
# recorded cleanly in the JSON output rather than aborting a sweep.
#
# Designed to be called directly or via `trixi_include` from
# `variation_interface_matrix.jl` with `replace_assignments_recursive=false`.

using TrixiParticles
using JSON
using Printf
using Statistics: mean

const TP = TrixiParticles

# ==========================================================================================
# ==== Overridable Parameters (F1 / Setting I defaults)
# ==========================================================================================
variant_id = "C"
category = "R1"

max_spacing = 0.02
resolution_ratio = 2
wall_spacing_factor = 2.0   # in units of actual_min_spacing = max_spacing / resolution_ratio
ob_spacing_factor = 2.0     # in units of actual_min_spacing
box_mode = :box             # :uniform, :box, :none, :half_height, :full_height, :long_full_height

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
postprocess_dt = 0.02

viscosity = ViscosityMorris(; nu=mean_velocity * channel_height / reynolds_number,
                            epsilon=1e-6)
refinement_shifting = ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false)
# `nothing` resolves to Setting I when `box_mode != :uniform` and default `ParticleShiftingTechnique()` otherwise.
particle_shifting_technique = nothing
split_velocity_gradient = true
refinement_interval = 10
refinement_spacing_ratio = 1.2
update_strategy = SerialUpdate()
max_points_per_cell = nothing

compute_x_profile = true
n_x_bins = 40
compute_spacing_grid = true
spacing_grid_size = (40, 32)
compute_velocity_profiles = true
profile_x = nothing             # defaults to channel_length / 2
n_profile_points = 100
compute_field_snapshot = true
interpolation_spacing = nothing # defaults to max_spacing / 4
save_vtk = false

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

function _poiseuille_exact_velocity(U_max, H, x)
    return TP.SVector(4 * U_max * x[2] * (H - x[2]) / H^2, 0.0)
end

_poiseuille_exact_pressure(G, L, x) = G * (L - x[1])

function _n_fit(size, spacing, what)
    n = round(Int, size / spacing)
    isapprox(n * spacing, size; rtol=1e-6) ||
        error("$what: $size is not a multiple of the spacing $spacing")
    return n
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

function _default_run_name(variant_id, max_spacing, actual_min_spacing, wall_spacing_factor,
                           ob_spacing_factor, box_mode)
    if box_mode == :uniform
        return "iface_$(variant_id)_uniform_dx$(max_spacing)"
    end
    return @sprintf("iface_%s_max%g_min%g_w%g_ob%g_%s",
                    variant_id, max_spacing, actual_min_spacing,
                    wall_spacing_factor, ob_spacing_factor, string(box_mode))
end

function _build_interface_geometry(max_spacing, actual_min_spacing, wall_spacing,
                                   ob_spacing, L, H, fluid_density, U_max, G)
    unit = actual_min_spacing / 4
    n_w = _n_fit(wall_spacing, unit, "wall spacing in units of dx_min/4")
    n_ob = _n_fit(ob_spacing, unit, "open boundary spacing in units of dx_min/4")
    n_max = _n_fit(max_spacing, unit, "max_spacing in units of dx_min/4")

    n_lcm = lcm(n_w, n_ob)
    n_zone = cld(6 * max(n_max, n_ob), n_lcm) * n_lcm
    open_boundary_layers = n_zone ÷ n_ob
    zone_width = open_boundary_layers * ob_spacing
    n_layers = max(4, ceil(Int, 3 * max_spacing / wall_spacing - 1e-9))

    _n_fit(L, wall_spacing, "channel length")
    _n_fit(H, wall_spacing, "channel height")
    _n_fit(H, ob_spacing, "zone height")
    _n_fit(zone_width, wall_spacing, "zone width")

    vel_fn = pos -> _poiseuille_exact_velocity(U_max, H, pos)
    pres_fn = pos -> _poiseuille_exact_pressure(G, L, pos)

    pipe = RectangularTank(max_spacing, (L, H), (L, H), fluid_density; n_layers,
                           velocity=vel_fn, pressure=pres_fn,
                           faces=(false, false, true, true), coordinates_eltype=Float64,
                           spacing_ratio=max_spacing / wall_spacing)

    zone_size = (zone_width, H)
    zone(min_coordinates) = RectangularTank(ob_spacing, zone_size, zone_size, fluid_density;
                                            n_layers, velocity=vel_fn, pressure=pres_fn,
                                            min_coordinates,
                                            faces=(false, false, true, true),
                                            coordinates_eltype=Float64,
                                            spacing_ratio=ob_spacing / wall_spacing)
    inlet = zone((-zone_width, 0.0))
    outlet = zone((L, 0.0))

    return (; pipe, inlet, outlet, open_boundary_layers, zone_width, n_layers)
end

function _build_refinement_criteria(box_mode, L, H, box_half_size, actual_min_spacing,
                                    max_spacing)
    if box_mode == :none
        return (SpatialRefinementCriterion(),)
    elseif box_mode == :box
        box_logic = (system, particle, v, u, semi) -> begin
            x = TP.current_coords(u, system, particle)
            return abs(x[1] - L / 2) < box_half_size[1] &&
                   abs(x[2] - H / 2) < box_half_size[2] ?
                   actual_min_spacing : max_spacing
        end
        return (SpatialRefinementCriterion(), SolutionRefinementCriterion(box_logic))
    elseif box_mode == :full_height
        full_logic = (system, particle, v, u, semi) -> begin
            x = TP.current_coords(u, system, particle)
            return abs(x[1] - L / 2) < box_half_size[1] ?
                   actual_min_spacing : max_spacing
        end
        return (SpatialRefinementCriterion(), SolutionRefinementCriterion(full_logic))
    elseif box_mode == :half_height
        half_logic = (system, particle, v, u, semi) -> begin
            x = TP.current_coords(u, system, particle)
            return abs(x[1] - L / 2) < box_half_size[1] && x[2] < H / 2 ?
                   actual_min_spacing : max_spacing
        end
        return (SpatialRefinementCriterion(), SolutionRefinementCriterion(half_logic))
    elseif box_mode == :long_full_height
        long_logic = (system, particle, v, u, semi) -> begin
            x = TP.current_coords(u, system, particle)
            return (0.05 * L < x[1] < 0.95 * L) ? actual_min_spacing : max_spacing
        end
        return (SpatialRefinementCriterion(), SolutionRefinementCriterion(long_logic))
    else
        error("Unknown box_mode: $box_mode")
    end
end

function _cell_occupancy(semi)
    cell_max = 0
    cell_cap = typemax(Int)
    searches = semi.neighborhood_search_handler.neighborhood_searches
    all_nhs = eltype(searches) <: AbstractVector ? reduce(vcat, searches) : searches
    for nhs in all_nhs
        nhs isa GridNeighborhoodSearch || continue
        cells = nhs.cell_list.cells
        cells isa TP.PointNeighbors.DynamicVectorOfVectors || continue
        cell_max = max(cell_max, Int(maximum(cells.lengths; init=0)))
        cell_cap = min(cell_cap, TP.PointNeighbors.max_points_per_cell(cells))
    end
    return (; cell_max, cell_cap=cell_cap == typemax(Int) ? nothing : cell_cap)
end

function _compute_sample_metrics(system, v_ode, u_ode, semi, U_max, G, H, L, region,
                                   fluid_density, actual_min_spacing, refined)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    particles = TP.each_active_particle(system)

    # sums[1:4]: v_l1 num/den, v_l2 num/den
    # sums[5:9]: least-squares fit ΣV, ΣVx, ΣVx², ΣVp, ΣVxp
    # sums[10:11]: p_l1 num, p_l2 num
    sums = zeros(11)

    n_particles = 0
    n_wall = 0
    wall_depth = 0.0
    x_deepest = NaN
    total_mass = 0.0
    h_max = 0.0
    n_fixed = 0
    t_min = Inf
    t_max = 0.0

    for p in particles
        x = TP.current_coords(u, system, p)
        m_p = TP.hydrodynamic_mass(system, p)
        V = m_p / TP.current_density(v, system, p)
        v_ex = _poiseuille_exact_velocity(U_max, H, x)
        v_diff = TP.current_velocity(v, system, p) - v_ex

        n_particles += 1
        if x[2] < 0 || x[2] > H
            n_wall += 1
        end
        d = max(-x[2], x[2] - H)
        if d > wall_depth
            wall_depth = d
            x_deepest = x[1]
        end
        total_mass += m_p
        h_max = max(h_max, TP.smoothing_length(system, p))

        if refined
            t_p = system.cache.target_spacing[p]
            t_min = min(t_min, t_p)
            t_max = max(t_max, t_p)
            n_fixed += Int(system.cache.is_fixed[p])
        end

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
    end

    denom_fit = sums[5] * sums[7] - sums[6]^2
    slope = denom_fit != 0 ? (sums[5] * sums[9] - sums[6] * sums[8]) / denom_fit : NaN
    p_ref = G * L

    i_ob = findfirst(x -> x isa TP.OpenBoundarySystem, semi.systems)
    n_ob = isnothing(i_ob) ? 0 : length(TP.each_active_particle(semi.systems[i_ob]))
    h_search = refined ? TP.search_smoothing_length(system) :
               TP.initial_smoothing_length(system)
    occ = _cell_occupancy(semi)

    return (;
            v_l1=sums[2] > 0 ? sums[1] / sums[2] : NaN,
            v_l2=sums[4] > 0 ? sqrt(sums[3] / sums[4]) : NaN,
            p_l1=sums[5] > 0 ? sums[10] / (sums[5] * p_ref) : NaN,
            p_l2=sums[5] > 0 ? sqrt(sums[11] / sums[5]) / p_ref : NaN,
            dpdx=slope,
            dpdx_error=(slope + G) / G,
            n_particles,
            n_wall,
            wall_depth=wall_depth / actual_min_spacing,
            x_deepest=n_wall > 0 ? x_deepest : nothing,
            mass_ratio=total_mass / (fluid_density * L * H),
            h_max_ratio=h_max / h_search,
            target_min=refined && isfinite(t_min) ? t_min / actual_min_spacing : nothing,
            target_max=refined && t_max > 0 ? t_max / actual_min_spacing : nothing,
            n_fixed=refined ? n_fixed : 0,
            n_ob,
            cell_max=occ.cell_max,
            cell_cap=occ.cell_cap)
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

function _compute_spacing_grid(system, u_ode, semi, L, H, actual_min_spacing,
                               smoothing_length_ratio, grid_size, refined)
    nx, ny = grid_size
    u = TP.wrap_u(u_ode, system, semi)
    counts = zeros(Int, nx, ny)
    target_sum = zeros(nx, ny)
    h_sum = zeros(nx, ny)
    h_ref = smoothing_length_ratio * actual_min_spacing

    for p in TP.each_active_particle(system)
        x = TP.current_coords(u, system, p)
        i = clamp(floor(Int, x[1] / (L / nx)) + 1, 1, nx)
        j = clamp(floor(Int, x[2] / (H / ny)) + 1, 1, ny)
        counts[i, j] += 1
        t_val = refined ? system.cache.target_spacing[p] / actual_min_spacing :
                TP.initial_smoothing_length(system) / h_ref
        target_sum[i, j] += t_val
        h_sum[i, j] += TP.smoothing_length(system, p) / h_ref
    end

    target_mean = Matrix{Union{Nothing, Float64}}(nothing, nx, ny)
    h_mean = Matrix{Union{Nothing, Float64}}(nothing, nx, ny)
    for j in 1:ny, i in 1:nx
        c = counts[i, j]
        if c > 0
            target_mean[i, j] = target_sum[i, j] / c
            h_mean[i, j] = h_sum[i, j] / c
        end
    end

    return Dict{String, Any}("nx" => nx, "ny" => ny,
                             "x_centers" => [(i - 0.5) * L / nx for i in 1:nx],
                             "y_centers" => [(j - 0.5) * H / ny for j in 1:ny],
                             "target_mean" => target_mean,
                             "h_mean" => h_mean,
                             "counts" => counts)
end

function _compute_velocity_profile(system, v_ode, u_ode, semi, x_pos, H, n_points)
    start_point = [Float64(x_pos), 0.0]
    end_point = [Float64(x_pos), Float64(H)]
    values = interpolate_line(start_point, end_point, n_points, semi, system, v_ode, u_ode;
                              cut_off_bnd=true, clip_negative_pressure=false,
                              include_wall_velocity=true)
    return Float64.(values.velocity[1, :])
end

function _compute_field_snapshot(fluid_system, v_ode, u_ode, semi, L, H,
                                 interp_spacing, smoothing_length_ratio, max_spacing, t;
                                 refined::Bool=false)
    v_fluid = TP.wrap_v(v_ode, fluid_system, semi)
    u_fluid = TP.wrap_u(u_ode, fluid_system, semi)
    active_particles = collect(TP.each_active_particle(fluid_system))
    n_active = length(active_particles)

    px = Vector{Float64}(undef, n_active)
    py = Vector{Float64}(undef, n_active)
    pvx = Vector{Float64}(undef, n_active)
    pvy = Vector{Float64}(undef, n_active)
    pvmag = Vector{Float64}(undef, n_active)
    pspacing = Vector{Float64}(undef, n_active)
    ptarget = Vector{Float64}(undef, n_active)
    pfixed = Vector{Bool}(undef, n_active)

    for (idx, p) in enumerate(active_particles)
        coords = TP.current_coords(u_fluid, fluid_system, p)
        vel = TP.current_velocity(v_fluid, fluid_system, p)
        px[idx] = coords[1]
        py[idx] = coords[2]
        pvx[idx] = vel[1]
        pvy[idx] = vel[2]
        pvmag[idx] = hypot(vel[1], vel[2])
        pspacing[idx] = TP.smoothing_length(fluid_system, p) / smoothing_length_ratio
        ptarget[idx] = refined ? Float64(fluid_system.cache.target_spacing[p]) : pspacing[idx]
        pfixed[idx] = refined ? Bool(fluid_system.cache.is_fixed[p]) : false
    end

    interpolated = interpolate_plane_2d([0.0, 0.0], [Float64(L), Float64(H)],
                                        Float64(interp_spacing), semi, fluid_system,
                                        v_ode, u_ode;
                                        cut_off_bnd=true,
                                        clip_negative_pressure=false,
                                        include_wall_velocity=true)
    ix = Float64.(interpolated.point_coords[1, :])
    iy = Float64.(interpolated.point_coords[2, :])
    ivx = Float64.(interpolated.velocity[1, :])
    ivy = Float64.(interpolated.velocity[2, :])
    ivmag = vec(sqrt.(sum(abs2, interpolated.velocity; dims=1)))

    return Dict{String, Any}("t" => Float64(t),
                             "channel_length" => Float64(L),
                             "channel_height" => Float64(H),
                             "max_spacing" => Float64(max_spacing),
                             "interpolation_spacing" => Float64(interp_spacing),
                             "particles" => Dict{String, Any}("x" => px,
                                                              "y" => py,
                                                              "v_x" => pvx,
                                                              "v_y" => pvy,
                                                              "v_mag" => pvmag,
                                                              "spacing" => pspacing,
                                                              "target_spacing" => ptarget,
                                                              "is_fixed" => pfixed),
                             "interpolated" => Dict{String, Any}("x" => ix,
                                                                 "y" => iy,
                                                                 "v_x" => ivx,
                                                                 "v_y" => ivy,
                                                                 "v_mag" => ivmag))
end

function _sanitize_json(x)
    if x isa AbstractFloat
        return isfinite(x) ? Float64(x) : nothing
    elseif x isa Dict
        return Dict{String, Any}(string(k) => _sanitize_json(v) for (k, v) in x)
    elseif x isa AbstractVector
        return [_sanitize_json(v) for v in x]
    elseif x isa AbstractMatrix
        # Store row-major nested arrays [row][col]
        return [[_sanitize_json(x[i, j]) for j in axes(x, 2)] for i in axes(x, 1)]
    else
        return x
    end
end

# ==========================================================================================
# ==== Execute Single Run (with commit-aware cache)
# ==========================================================================================
refined = box_mode != :uniform
eff_ratio = refined ? resolution_ratio : 1
actual_min_spacing = max_spacing / eff_ratio
wall_spacing = refined ? wall_spacing_factor * actual_min_spacing : max_spacing
ob_spacing = refined ? ob_spacing_factor * actual_min_spacing : max_spacing

resolved_run_name = isempty(run_name) ?
                    _default_run_name(variant_id, max_spacing, actual_min_spacing,
                                      wall_spacing_factor, ob_spacing_factor, box_mode) :
                    run_name
resolved_run_file = isempty(run_file_name) ?
                    joinpath(output_directory, "$(resolved_run_name).json") :
                    run_file_name
resolved_snapshot_file = replace(resolved_run_file, r"\.json$" => "_snapshot.json")
resolved_profile_x = isnothing(profile_x) ? channel_length / 2 : Float64(profile_x)
resolved_interp_spacing = isnothing(interpolation_spacing) ? max_spacing / 4 :
                          Float64(interpolation_spacing)

repo_dir = pkgdir(TrixiParticles)
git_info = _git_info(repo_dir)

run_result = nothing
if !force_rerun && isfile(resolved_run_file)
    cached = JSON.parsefile(resolved_run_file)
    meta = get(cached, "metadata", Dict())
    has_profiles = !compute_velocity_profiles || haskey(cached, "velocity_profiles")
    has_snapshot = !compute_field_snapshot || isfile(resolved_snapshot_file) ||
                   get(get(cached, "summary", Dict()), "status", "") != "completed"
    if !git_info.dirty && !get(meta, "git_dirty", true) &&
       get(meta, "git_commit", "") == git_info.commit &&
       has_profiles && has_snapshot
        run_result = cached
        s = run_result["summary"]
        @printf("[cached] %-42s status=%-9s v_l2=%s\n",
                resolved_run_name, get(s, "status", "unknown"),
                isnothing(s["v_l2"]) ? "n/a" : @sprintf("%.3f%%", 100 * s["v_l2"]))
    end
end

if isnothing(run_result)
    U_max = 1.5 * mean_velocity
    nu = mean_velocity * channel_height / reynolds_number
    G = 8 * fluid_density * nu * U_max / channel_height^2
    pst_obj = _resolve_pst(refined, fluid_density, particle_shifting_technique)

    time_series = Dict{String, Any}[]
    x_sums = zeros(5, n_x_bins)
    n_win_samples = Ref(0)
    last_sampled_t = Ref(NaN)
    spacing_t0 = Ref{Any}(nothing)
    spacing_tend = Ref{Any}(nothing)
    profile_times = Float64[]
    profile_vx_series = Vector{Float64}[]
    field_snapshot_ref = Ref{Any}(nothing)

    function _sample_recorder(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        TP.system_indices(system, semi) == 1 || return nothing
        t == last_sampled_t[] && return nothing
        last_sampled_t[] = t

        m = _compute_sample_metrics(system, v_ode, u_ode, semi, U_max, G,
                                    channel_height, channel_length, region,
                                    fluid_density, actual_min_spacing, refined)
        row = Dict{String, Any}("t" => t,
                                "v_l1" => m.v_l1,
                                "v_l2" => m.v_l2,
                                "p_l1" => m.p_l1,
                                "p_l2" => m.p_l2,
                                "dpdx" => m.dpdx,
                                "dpdx_error" => m.dpdx_error,
                                "n_particles" => m.n_particles,
                                "n_wall" => m.n_wall,
                                "wall_depth" => m.wall_depth,
                                "x_deepest" => m.x_deepest,
                                "mass_ratio" => m.mass_ratio,
                                "h_max_ratio" => m.h_max_ratio,
                                "target_min" => m.target_min,
                                "target_max" => m.target_max,
                                "n_fixed" => m.n_fixed,
                                "n_ob" => m.n_ob,
                                "cell_max" => m.cell_max,
                                "cell_cap" => m.cell_cap)
        push!(time_series, row)

        if compute_x_profile && t >= t_window_start - 1e-10
            _accumulate_x_profile!(x_sums, system, v_ode, u_ode, semi, U_max,
                                   channel_height, channel_length, n_x_bins)
            n_win_samples[] += 1
        end

        if compute_spacing_grid
            if isnothing(spacing_t0[]) && abs(t) < 1e-10
                spacing_t0[] = _compute_spacing_grid(system, u_ode, semi, channel_length,
                                                     channel_height, actual_min_spacing,
                                                     smoothing_length_ratio,
                                                     spacing_grid_size, refined)
            end
            spacing_tend[] = _compute_spacing_grid(system, u_ode, semi, channel_length,
                                                   channel_height, actual_min_spacing,
                                                   smoothing_length_ratio,
                                                   spacing_grid_size, refined)
        end
        if compute_velocity_profiles
            push!(profile_times, Float64(t))
            push!(profile_vx_series,
                  _compute_velocity_profile(system, v_ode, u_ode, semi,
                                            resolved_profile_x, channel_height,
                                            n_profile_points))
        end

        return m.v_l2
    end

    pp_callback = PostprocessCallback(; dt=postprocess_dt, v_l2=_sample_recorder,
                                      write_csv=false)
    combined_saving_callback = if save_vtk
        vtk_dir = joinpath(output_directory, "vtk_$(resolved_run_name)")
        TP.SciMLBase.CallbackSet(pp_callback,
                                 SolutionSavingCallback(; dt=postprocess_dt,
                                                        output_directory=vtk_dir))
    else
        pp_callback
    end

    status_ref = Ref("completed")
    error_ref = Ref{Union{Nothing, String}}(nothing)
    n_steps_ref = Ref{Union{Nothing, Int}}(nothing)

    wall_time_s = @elapsed begin
        try
            compact_sup = TP.compact_support(WendlandC2Kernel{2}(),
                                             smoothing_length_ratio * max_spacing)
            max_pts = isnothing(max_points_per_cell) ?
                      max(400, 7 * ceil(Int, compact_sup / actual_min_spacing)^2) :
                      max_points_per_cell

            base_overrides = (; tspan=(0.0, t_end),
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
                              max_points_per_cell=max_pts,
                              saving_callback=combined_saving_callback,
                              info_callback=InfoCallback(interval=1000))

            if !refined
                vel_fn = pos -> _poiseuille_exact_velocity(U_max, channel_height, pos)
                pres_fn = pos -> _poiseuille_exact_pressure(G, channel_length, pos)
                pipe = RectangularTank(max_spacing, (channel_length, channel_height),
                                       (channel_length, channel_height), fluid_density;
                                       n_layers=4, velocity=vel_fn, pressure=pres_fn,
                                       faces=(false, false, true, true),
                                       coordinates_eltype=Float64)
                inlet = RectangularTank(max_spacing, (6 * max_spacing, channel_height),
                                        (6 * max_spacing, channel_height), fluid_density;
                                        n_layers=4, velocity=vel_fn, pressure=pres_fn,
                                        min_coordinates=(-6 * max_spacing, 0.0),
                                        faces=(false, false, true, true),
                                        coordinates_eltype=Float64)
                outlet = RectangularTank(max_spacing, (6 * max_spacing, channel_height),
                                         (6 * max_spacing, channel_height), fluid_density;
                                         n_layers=4, velocity=vel_fn, pressure=pres_fn,
                                         min_coordinates=(channel_length, 0.0),
                                         faces=(false, false, true, true),
                                         coordinates_eltype=Float64)
                overrides = merge(base_overrides,
                                  (; pipe, inlet, outlet,
                                   min_spacing=max_spacing,
                                   min_smoothing_length=smoothing_length_ratio * max_spacing,
                                   open_boundary_layers=6,
                                   n_buffer_particles=2 * ceil(Int,
                                                               channel_length * channel_height /
                                                               max_spacing^2),
                                   refinement=nothing,
                                   refinement_callback=nothing))
            else
                geom = _build_interface_geometry(max_spacing, actual_min_spacing,
                                                 wall_spacing, ob_spacing,
                                                 channel_length, channel_height,
                                                 fluid_density, U_max, G)
                criteria = _build_refinement_criteria(box_mode, channel_length,
                                                      channel_height, box_half_size,
                                                      actual_min_spacing, max_spacing)
                refinement_obj = ParticleRefinement(; spacing_ratio=refinement_spacing_ratio,
                                                    min_spacing=actual_min_spacing,
                                                    max_spacing,
                                                    smoothing_length_factor=smoothing_length_ratio,
                                                    reference_density=fluid_density,
                                                    refinement_criteria=criteria,
                                                    splitting_pattern=HexagonalSplitting(),
                                                    refinement_shifting=refinement_shifting,
                                                    split_velocity_gradient)
                min_any = min(actual_min_spacing, wall_spacing, ob_spacing)
                overrides = merge(base_overrides,
                                  (; pipe=geom.pipe,
                                   inlet=geom.inlet,
                                   outlet=geom.outlet,
                                   min_spacing=ob_spacing,
                                   min_smoothing_length=smoothing_length_ratio * wall_spacing,
                                   open_boundary_layers=geom.open_boundary_layers,
                                   n_buffer_particles=2 * ceil(Int,
                                                               channel_length * channel_height /
                                                               min_any^2),
                                   refinement=refinement_obj,
                                   refinement_callback=ParticleRefinementCallback(interval=refinement_interval)))
            end

            sim_mod = Module()
            trixi_include(sim_mod,
                          joinpath(examples_dir(), "fluid",
                                   "poiseuille_flow_2d_refinement.jl");
                          overrides...)
            sol = Base.invokelatest(getglobal, sim_mod, :sol)
            if !isnothing(sol) && hasproperty(sol, :retcode)
                if !TP.SciMLBase.successful_retcode(sol.retcode)
                    status_ref[] = "retcode_failure"
                    error_ref[] = "retcode=$(sol.retcode)"
                end
                if hasproperty(sol, :stats) && hasproperty(sol.stats, :naccept)
                    n_steps_ref[] = sol.stats.naccept
                elseif hasproperty(sol, :destats) && hasproperty(sol.destats, :naccept)
                    n_steps_ref[] = sol.destats.naccept
                end
                if compute_field_snapshot && status_ref[] == "completed"
                    semi_sim = Base.invokelatest(getglobal, sim_mod, :semi)
                    fluid_sim = Base.invokelatest(getglobal, sim_mod, :fluid_system)
                    v_end, u_end = sol.u[end].x
                    field_snapshot_ref[] = _compute_field_snapshot(fluid_sim, v_end, u_end,
                                                                   semi_sim,
                                                                   channel_length,
                                                                   channel_height,
                                                                   resolved_interp_spacing,
                                                                   smoothing_length_ratio,
                                                                   max_spacing, sol.t[end];
                                                                   refined)
                end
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
    if compute_x_profile && n_win_samples[] > 0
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
    end

    win_rows = filter(r -> r["t"] >= t_window_start - 1e-10, time_series)
    if status == "completed" && isempty(win_rows) && !isempty(time_series)
        win_rows = [time_series[end]]
    end
    after_t0 = length(time_series) >= 2 ? time_series[2:end] : time_series

    if isempty(time_series)
        summary = Dict{String, Any}("status" => status,
                                    "error_message" => error_message,
                                    "t_end" => 0.0,
                                    "n_steps" => n_steps,
                                    "v_l1" => nothing,
                                    "v_l2" => nothing,
                                    "p_l1" => nothing,
                                    "p_l2" => nothing,
                                    "dpdx_error" => nothing,
                                    "n_wall_max" => nothing,
                                    "wall_depth_max" => nothing,
                                    "h_max_ratio" => nothing,
                                    "mass_ratio_min" => nothing,
                                    "mass_ratio_max" => nothing,
                                    "mass_ratio_end" => nothing,
                                    "cell_max" => nothing,
                                    "cell_cap" => nothing)
    else
        v_l2_vals = [r["v_l2"] for r in win_rows if isfinite(r["v_l2"])]
        v_l1_vals = [r["v_l1"] for r in win_rows if isfinite(r["v_l1"])]
        p_l1_vals = [r["p_l1"] for r in win_rows if isfinite(r["p_l1"])]
        p_l2_vals = [r["p_l2"] for r in win_rows if isfinite(r["p_l2"])]
        dpdx_vals = [r["dpdx_error"] for r in win_rows if isfinite(r["dpdx_error"])]
        cell_max_vals = [r["cell_max"] for r in time_series if !isnothing(r["cell_max"])]
        cell_cap_vals = [r["cell_cap"] for r in time_series if !isnothing(r["cell_cap"])]

        summary = Dict{String, Any}("status" => status,
                                    "error_message" => error_message,
                                    "t_end" => time_series[end]["t"],
                                    "t_window_start" => isempty(win_rows) ? nothing : win_rows[1]["t"],
                                    "n_window_samples" => length(win_rows),
                                    "n_steps" => n_steps,
                                    "v_l1" => isempty(v_l1_vals) ? nothing : mean(v_l1_vals),
                                    "v_l2" => isempty(v_l2_vals) ? nothing : mean(v_l2_vals),
                                    "p_l1" => isempty(p_l1_vals) ? nothing : mean(p_l1_vals),
                                    "p_l2" => isempty(p_l2_vals) ? nothing : mean(p_l2_vals),
                                    "dpdx_error" => isempty(dpdx_vals) ? nothing : mean(dpdx_vals),
                                    "n_particles_t0" => time_series[1]["n_particles"],
                                    "n_particles_end" => time_series[end]["n_particles"],
                                    "n_wall_max" => maximum(r["n_wall"] for r in time_series),
                                    "wall_depth_max" => maximum(r["wall_depth"] for r in time_series),
                                    "h_max_ratio" => maximum(r["h_max_ratio"] for r in time_series),
                                    "mass_ratio_min" => minimum(r["mass_ratio"] for r in after_t0),
                                    "mass_ratio_max" => maximum(r["mass_ratio"] for r in after_t0),
                                    "mass_ratio_end" => time_series[end]["mass_ratio"],
                                    "cell_max" => isempty(cell_max_vals) ? nothing : maximum(cell_max_vals),
                                    "cell_cap" => isempty(cell_cap_vals) ? nothing : minimum(cell_cap_vals))
    end

    parameters = Dict{String, Any}("variant_id" => variant_id,
                                   "category" => category,
                                   "box_mode" => string(box_mode),
                                   "refined" => refined,
                                   "max_spacing" => max_spacing,
                                   "min_spacing" => actual_min_spacing,
                                   "resolution_ratio" => eff_ratio,
                                   "wall_spacing_factor" => wall_spacing_factor,
                                   "ob_spacing_factor" => ob_spacing_factor,
                                   "wall_spacing" => wall_spacing,
                                   "ob_spacing" => ob_spacing,
                                   "refinement_spacing_ratio" => refinement_spacing_ratio,
                                   "smoothing_length_ratio" => smoothing_length_ratio,
                                   "reynolds_number" => reynolds_number,
                                   "channel_length" => channel_length,
                                   "channel_height" => channel_height,
                                   "mean_velocity" => mean_velocity,
                                   "U_max" => U_max,
                                   "profile_x" => resolved_profile_x,
                                   "interpolation_spacing" => resolved_interp_spacing,
                                   "t_end" => t_end,
                                   "t_window_start" => t_window_start,
                                   "postprocess_dt" => postprocess_dt,
                                   "viscosity" => string(typeof(viscosity).name.name),
                                   "viscosity_epsilon" => viscosity.epsilon,
                                   "pst_equilibrium" => refinement_shifting.pst_equilibrium,
                                   "theta" => refinement_shifting.theta,
                                   "max_iterations" => refinement_shifting.max_iterations,
                                   "split_velocity_gradient" => split_velocity_gradient,
                                   "refinement_interval" => refinement_interval,
                                   "update_strategy" => string(typeof(update_strategy).name.name))

    velocity_profiles = if compute_velocity_profiles && !isempty(profile_times)
        Dict{String, Any}("x" => resolved_profile_x,
                          "y_positions" => collect(range(0.0, channel_height;
                                                         length=n_profile_points)),
                          "times" => profile_times,
                          "v_x" => profile_vx_series)
    else
        nothing
    end

    snapshot_filename = nothing
    if !isnothing(field_snapshot_ref[])
        mkpath(dirname(resolved_snapshot_file))
        open(resolved_snapshot_file, "w") do io
            JSON.print(io, _sanitize_json(field_snapshot_ref[]))
        end
        snapshot_filename = basename(resolved_snapshot_file)
    end

    metadata = Dict{String, Any}("run_name" => resolved_run_name,
                                 "snapshot_file" => snapshot_filename,
                                 "git_commit" => git_info.commit,
                                 "git_dirty" => git_info.dirty,
                                 "julia_version" => string(VERSION),
                                 "n_threads" => Threads.nthreads(),
                                 "wall_time_s" => wall_time_s,
                                 "parameters" => parameters)

    run_result = _sanitize_json(Dict{String, Any}("metadata" => metadata,
                                               "summary" => summary,
                                               "x_profile" => x_profile,
                                               "velocity_profiles" => velocity_profiles,
                                               "spacing_t0" => spacing_t0[],
                                               "spacing_tend" => spacing_tend[],
                                               "time_series" => time_series))

    mkpath(dirname(resolved_run_file))
    open(resolved_run_file, "w") do io
        JSON.print(io, run_result, 2)
    end

    s = run_result["summary"]
    @printf("[done]   %-42s status=%-9s v_l2=%s  wall=%s  h_ratio=%s  (%.1fs)\n",
            resolved_run_name, s["status"],
            isnothing(s["v_l2"]) ? "n/a" : @sprintf("%.3f%%", 100 * s["v_l2"]),
            isnothing(s["n_wall_max"]) ? "n/a" : string(s["n_wall_max"]),
            isnothing(s["h_max_ratio"]) ? "n/a" : @sprintf("%.2f", s["h_max_ratio"]),
            wall_time_s)
end

run_result

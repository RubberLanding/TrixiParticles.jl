# Velocity profile and 2D field visualizations for Interface Robustness (R1-R5) validations.
#
# Generates 3 figures per selected variant (PNG + PDF in `plots/`):
#   1. velocity_profile_<variant>[_quick]     : v_x(y) at x = profile_x across timestamps vs
#                                               analytical Poiseuille solution (PR #1336 style)
#   2. velocity_interpolated_<variant>[_quick]: 2D interpolated |v| field via
#                                               `interpolate_plane_2d` (PR #1299 tutorial style)
#   3. velocity_particles_<variant>[_quick]   : 2D discrete particles colored by |v|
#                                               (PR #1299 tutorial style)
#
# Usage:
#   julia --project=run validation/interface_robustness_2d_refinement/plot_velocity_visualization.jl [options]
#
# Options:
#   --quick                  Use `_quick` run files
#   --variant=C              Variant ID(s) to plot (comma-separated, e.g. --variant=C,P,F1)
#   --all                    Plot all completed variants in the summary
#   --level=screen|fine      Resolution level (default: screen if available)
#   --times=0.0,0.06,...     Comma-separated timestamps for the velocity profile plot
#   --run-file=PATH          Plot a single run JSON directly (overrides summary lookup)
#   --in-dir=DIR             Input directory (default: validation/.../out)
#   --out-dir=DIR            Output directory (default: validation/.../plots)
#   --dpi=200                Figure DPI

include(joinpath(@__DIR__, "plot_common.jl"))

# ------------------------------------------------------------------------------
# Analytical Solution & Metrics (PR #1336 style)
# ------------------------------------------------------------------------------
poiseuille_analytical_vx(y, U_max, H) = 4 * U_max * y * (H - y) / H^2

function select_profile_times(available_times::Vector{Float64}, requested_times;
                              n_default=5)
    if !isnothing(requested_times) && !isempty(requested_times)
        indices = Int[]
        for t_req in requested_times
            idx = argmin(abs.(available_times .- t_req))
            if !(idx in indices)
                push!(indices, idx)
            end
        end
        return indices
    end

    n_avail = length(available_times)
    if n_avail <= n_default
        return collect(1:n_avail)
    end

    t_min, t_max = available_times[1], available_times[end]
    targets = collect(range(t_min, t_max; length=n_default))
    indices = Int[]
    for t_req in targets
        idx = argmin(abs.(available_times .- t_req))
        if !(idx in indices)
            push!(indices, idx)
        end
    end
    return indices
end

function compute_profile_rmsep(v_x_vec, y_positions, U_max, H)
    # Exclude endpoints y = 0 and y = H where analytical velocity is 0
    data_range = 2:(length(y_positions) - 1)
    N = length(data_range)
    N > 0 || return NaN

    res = sum(data_range; init=0.0) do j
        v_an = poiseuille_analytical_vx(y_positions[j], U_max, H)
        v_an < sqrt(eps()) && return 0.0
        v_sim = v_x_vec[j]
        isfinite(v_sim) || return 0.0
        rel_err = (v_an - v_sim) / v_an
        return rel_err^2 / N
    end
    return sqrt(res) * 100
end

# ------------------------------------------------------------------------------
# Figure 1: Velocity Profile Comparison Across Timestamps (PR #1336 style)
# ------------------------------------------------------------------------------
function plot_velocity_profiles_fig(run_data; requested_times=nothing, title_prefix="")
    vp = get(run_data, "velocity_profiles", nothing)
    if isnothing(vp)
        error("Run JSON has no `velocity_profiles` data. Re-run with `force_rerun=true` " *
              "and `compute_velocity_profiles=true`.")
    end

    params = get(run_data, "metadata", Dict())["parameters"]
    H = Float64(get(params, "channel_height", 0.4))
    U_max = Float64(get(params, "U_max", 1.5 * get(params, "mean_velocity", 1.0)))
    x_pos = Float64(vp["x"])

    positions = Float64.(vp["y_positions"])
    all_times = Float64.(vp["times"])
    all_vx = [Float64[isnothing(v) ? NaN : Float64(v) for v in row] for row in vp["v_x"]]

    sel_indices = select_profile_times(all_times, requested_times)
    times_sel = all_times[sel_indices]
    v_x_sel = all_vx[sel_indices]

    # Plot every second point when densely sampled, matching PR #1336
    step_idx = length(positions) >= 60 ? 2 : 1
    plot_indices = 1:step_idx:length(positions)
    v_x_mat = hcat([v[plot_indices] for v in v_x_sel]...)

    sim_labels = permutedims([@sprintf("TrixiP (%.3g s)", t) for t in times_sel])
    line_colors = cgrad(:coolwarm, max(2, length(times_sel)); categorical=true)

    vid = get(params, "variant_id", "")
    ttl = isempty(title_prefix) ?
          @sprintf("Poiseuille Flow 2D — %s (x = %.2f m)", vid, x_pos) :
          @sprintf("%s (x = %.2f m)", title_prefix, x_pos)

    p = scatter(positions[plot_indices], v_x_mat;
                label=sim_labels,
                markersize=5,
                markerstrokewidth=0.6,
                opacity=0.8,
                palette=line_colors.colors,
                legend_position=:outerright,
                size=(780, 420),
                title=ttl,
                xlabel="y position (m)",
                ylabel="x velocity (m/s)",
                xlims=extrema(positions),
                ylims=(-0.12 * U_max, 1.15 * U_max),
                left_margin=5Plots.mm,
                bottom_margin=5Plots.mm,
                framestyle=:axes,
                grid=true,
                gridalpha=0.18)

    y_dense = range(0.0, H; length=200)
    plot!(p, y_dense, poiseuille_analytical_vx.(y_dense, U_max, H);
          label="analytical",
          linewidth=3,
          linestyle=:dash,
          color=:black)

    rmsep_vals = [compute_profile_rmsep(v, positions, U_max, H) for v in v_x_sel]
    return p, times_sel, rmsep_vals
end

# ------------------------------------------------------------------------------
# Figure 2: Interpolated 2D Velocity Field (PR #1299 tutorial style)
# ------------------------------------------------------------------------------
function plot_interpolated_field_fig(snapshot; title_str="", fig_size=(900, 400))
    L = Float64(snapshot["channel_length"])
    H = Float64(snapshot["channel_height"])
    t = Float64(snapshot["t"])
    interp_dx = Float64(snapshot["interpolation_spacing"])

    interp = snapshot["interpolated"]
    ix = Float64.(interp["x"])
    iy = Float64.(interp["y"])
    ivmag = Float64[isnothing(v) ? NaN : Float64(v) for v in interp["v_mag"]]

    # Size square markers to tile the regular interpolation grid without gaps
    plot_w = 0.80 * fig_size[1]
    plot_h = 0.78 * fig_size[2]
    pixel_size = max(L / plot_w, H / plot_h)
    ms = max(1.8, 0.65 * interp_dx / pixel_size)

    ttl = isempty(title_str) ? @sprintf("Interpolated |v| (t = %.2f s)", t) : title_str

    p = scatter(ix, iy;
                marker_z=ivmag,
                color=:viridis,
                marker=:square,
                markerstrokewidth=0,
                markersize=ms,
                aspect_ratio=:equal,
                size=fig_size,
                xlims=(0.0, L),
                ylims=(0.0, H),
                xlabel="x",
                ylabel="y",
                label=nothing,
                colorbar=true,
                colorbar_title="|v|",
                grid=false,
                framestyle=:axes,
                left_margin=3Plots.mm,
                bottom_margin=3Plots.mm,
                title=ttl)
    return p
end

# ------------------------------------------------------------------------------
# Figure 3: Discrete Particles 2D Velocity Field (PR #1299 tutorial style)
# ------------------------------------------------------------------------------
function plot_particles_field_fig(snapshot; title_str="", fig_size=(900, 400))
    L = Float64(snapshot["channel_length"])
    H = Float64(snapshot["channel_height"])
    t = Float64(snapshot["t"])

    parts = snapshot["particles"]
    px = Float64.(parts["x"])
    py = Float64.(parts["y"])
    pvmag = Float64[isnothing(v) ? NaN : Float64(v) for v in parts["v_mag"]]
    pspacing = Float64.(parts["spacing"])

    # Match TrixiParticles' recipes_plots.jl marker sizing (radius = 0.5 * spacing / pixel_size),
    # generalized per particle so refined and coarse particles render at their local scale.
    plot_w = 0.80 * fig_size[1]
    plot_h = 0.78 * fig_size[2]
    pixel_size = max(L / plot_w, H / plot_h)
    ms_vec = clamp.(0.48 .* pspacing ./ pixel_size, 1.2, 12.0)

    ttl = isempty(title_str) ? @sprintf("Discrete Particles |v| (t = %.2f s)", t) : title_str

    p = scatter(px, py;
                marker_z=pvmag,
                color=:viridis,
                marker=:circle,
                markerstrokewidth=0,
                markersize=ms_vec,
                aspect_ratio=:equal,
                size=fig_size,
                xlims=(0.0, L),
                ylims=(0.0, H),
                xlabel="x",
                ylabel="y",
                legend=false,
                colorbar=true,
                colorbar_title="|v|",
                grid=false,
                framestyle=:axes,
                left_margin=3Plots.mm,
                bottom_margin=3Plots.mm,
                title=ttl)
    return p
end

# ------------------------------------------------------------------------------
# Live Helpers (Direct TrixiParticles API as in PR #1299 tut_visualization)
# ------------------------------------------------------------------------------
"""
    plot_particles_live(fluid_system, sol, semi; xlims=(0.0, 1.0), ylims=(0.0, 0.4), ...)

Plot discrete fluid particles directly from a live `TrixiParticles` solution using the
standard plotting recipe from `tut_visualization`.
"""
function plot_particles_live(fluid_system, sol, semi;
                             xlims=(0.0, 1.0), ylims=(0.0, 0.4),
                             size=(900, 400), title="")
    v_ode, u_ode = sol.u[end].x
    v_fluid = TrixiParticles.wrap_v(v_ode, fluid_system, semi)
    active_particles = TrixiParticles.each_active_particle(fluid_system)
    particle_velocity = TrixiParticles.current_velocity(v_fluid,
                                                        fluid_system)[:, active_particles]
    particle_velocity_magnitude = vec(sqrt.(sum(abs2, particle_velocity; dims=1)))

    return plot(fluid_system, v_ode, u_ode, semi;
                zcolor=particle_velocity_magnitude,
                color=:viridis,
                xlims=xlims,
                ylims=ylims,
                legend=false,
                xlabel="x",
                ylabel="y",
                colorbar=true,
                colorbar_title="|v|",
                size=size,
                left_margin=3Plots.mm,
                title=title)
end

"""
    plot_interpolated_live(fluid_system, sol, semi, interpolation_spacing; ...)

Interpolate the 2D velocity field via `interpolate_plane_2d` and plot `|v|` directly from
a live `TrixiParticles` solution, following `tut_visualization`.
"""
function plot_interpolated_live(fluid_system, sol, semi, interpolation_spacing;
                                domain_min=[0.0, 0.0], domain_max=[1.0, 0.4],
                                size=(900, 400), markersize=2.5, title="")
    interpolated = interpolate_plane_2d(domain_min, domain_max, interpolation_spacing,
                                        semi, fluid_system, sol;
                                        cut_off_bnd=true, include_wall_velocity=true)
    interpolated_velocity_magnitude = vec(sqrt.(sum(abs2, interpolated.velocity; dims=1)))

    return scatter(interpolated.point_coords[1, :],
                   interpolated.point_coords[2, :];
                   marker_z=interpolated_velocity_magnitude,
                   color=:viridis,
                   marker=:square,
                   markerstrokewidth=0,
                   markersize=markersize,
                   aspect_ratio=:equal,
                   size=size,
                   xlims=(domain_min[1], domain_max[1]),
                   ylims=(domain_min[2], domain_max[2]),
                   xlabel="x",
                   ylabel="y",
                   label=nothing,
                   colorbar=true,
                   colorbar_title="|v|",
                   grid=false,
                   left_margin=3Plots.mm,
                   title=title)
end

# ------------------------------------------------------------------------------
# CLI Driver
# ------------------------------------------------------------------------------
function parse_vis_args(args, script_dir)
    base = parse_plot_args(args, script_dir)
    variants = String[]
    plot_all = false
    level = nothing
    requested_times = nothing
    run_file = nothing

    for a in args
        if a == "--all"
            plot_all = true
        elseif startswith(a, "--variant=")
            val = split(a, "="; limit=2)[2]
            append!(variants, filter(!isempty, String.(strip.(split(val, ",")))))
        elseif startswith(a, "--level=")
            level = split(a, "="; limit=2)[2]
        elseif startswith(a, "--times=")
            val = split(a, "="; limit=2)[2]
            requested_times = [parse(Float64, strip(s)) for s in split(val, ",") if !isempty(strip(s))]
        elseif startswith(a, "--run-file=")
            run_file = split(a, "="; limit=2)[2]
        end
    end

    return (; base..., variants, plot_all, level, requested_times, run_file)
end

function plot_single_run(run_path, out_dir; suffix="", dpi=200, requested_times=nothing)
    run_data = JSON.parsefile(run_path)
    meta = get(run_data, "metadata", Dict())
    params = get(meta, "parameters", Dict())
    vid = get(params, "variant_id", replace(basename(run_path), r"\.json$" => ""))
    cat = get(params, "category", "")
    box_mode = get(params, "box_mode", "")
    label_tag = isempty(cat) ? vid : "$vid ($cat, $box_mode)"
    stem_tag = "$(vid)$(suffix)"

    # 1. Velocity profile comparison (PR #1336 style)
    if !isnothing(get(run_data, "velocity_profiles", nothing))
        p_prof, times_sel, rmsep_vals = plot_velocity_profiles_fig(run_data;
                                                                   requested_times,
                                                                   title_prefix="Poiseuille Flow 2D — $label_tag")
        save_figure(p_prof, out_dir, "velocity_profile_$(stem_tag)"; dpi)
        @printf("  [%s] Velocity profile RMSEP (%%):", vid)
        for (t, r) in zip(times_sel, rmsep_vals)
            @printf("  t=%.3gs: %.2f%%", t, r)
        end
        println()
    else
        @warn "Skipping velocity profile plot for $vid: `velocity_profiles` not found in $run_path"
    end

    # 2 & 3. 2D Interpolated & Discrete Particles field plots (PR #1299 tutorial style)
    snap_name = get(meta, "snapshot_file", nothing)
    snap_path = isnothing(snap_name) ?
                replace(run_path, r"\.json$" => "_snapshot.json") :
                joinpath(dirname(run_path), snap_name)

    if isfile(snap_path)
        snapshot = JSON.parsefile(snap_path)
        t_snap = Float64(snapshot["t"])

        p_interp = plot_interpolated_field_fig(snapshot;
                                               title_str=@sprintf("Interpolated |v| — %s (t = %.2f s)",
                                                                  label_tag, t_snap))
        save_figure(p_interp, out_dir, "velocity_interpolated_$(stem_tag)"; dpi)

        p_parts = plot_particles_field_fig(snapshot;
                                           title_str=@sprintf("Discrete Particles |v| — %s (t = %.2f s)",
                                                              label_tag, t_snap))
        save_figure(p_parts, out_dir, "velocity_particles_$(stem_tag)"; dpi)
    else
        @warn "Skipping 2D field plots for $vid: snapshot file not found at $snap_path"
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    apply_plot_defaults!()
    opts = parse_vis_args(ARGS, @__DIR__)

    if !isnothing(opts.run_file)
        isfile(opts.run_file) || error("Run file not found: $(opts.run_file)")
        plot_single_run(opts.run_file, opts.out_dir;
                        suffix=opts.suffix, dpi=opts.dpi,
                        requested_times=opts.requested_times)
    else
        hint = "julia --project=run -t 4 validation/interface_robustness_2d_refinement/variation_interface_matrix.jl" *
               (opts.quick ? " --quick" : "")
        summary_path = joinpath(opts.in_dir, "summary_interface_matrix$(opts.suffix).json")
        summary_data = load_json_or_hint(summary_path, hint)
        rows = summary_data["rows"]

        target_level = if !isnothing(opts.level)
            opts.level
        elseif any(r -> r["level"] == "screen", rows)
            "screen"
        else
            rows[1]["level"]
        end

        level_rows = filter(r -> r["level"] == target_level &&
                                 r["summary"]["status"] == "completed", rows)
        isempty(level_rows) && error("No completed runs found for level=$target_level in $summary_path")

        selected_rows = if opts.plot_all
            level_rows
        elseif !isempty(opts.variants)
            filter(r -> r["variant_id"] in opts.variants, level_rows)
        else
            c_rows = filter(r -> r["variant_id"] == "C", level_rows)
            isempty(c_rows) ? [first(level_rows)] : c_rows
        end

        isempty(selected_rows) &&
            error("None of the requested variants $(opts.variants) completed in level=$target_level")

        for r in selected_rows
            run_path = joinpath(opts.in_dir, "$(r["run_name"]).json")
            if !isfile(run_path)
                @warn "Missing run file: $run_path"
                continue
            end
            plot_single_run(run_path, opts.out_dir;
                            suffix=opts.suffix, dpi=opts.dpi,
                            requested_times=opts.requested_times)
        end
    end
end

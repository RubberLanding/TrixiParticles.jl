# Showcase plot for the one-sided solution-vs-spatial criterion conflict (`F1_half`).
#
# Generates `interface_half_height_conflict.{png,pdf}` in `plots/` with 4 panels:
#   (a) 2D discrete particles colored by actual spacing (dx / dx_min)
#   (b) Zoomed strip (0.40 <= x <= 0.60) colored by criterion role (fixed coarse / fixed fine / graded)
#   (c) 1D wall-normal spacing profile (0.45 <= x <= 0.55) showing step jump vs smooth ramp
#   (d) Streamwise velocity error profile at x = 0.5 vs mirrored profile (H - y)
#
# Usage:
#   julia --project=run validation/interface_robustness_2d_refinement/plot_half_height_conflict.jl [options]
#
# Options:
#   --run-file=PATH   Path to run JSON (default: out/iface_fine_F1_half.json)
#   --out-dir=DIR     Output directory (default: plots/)
#   --dpi=200         Output figure DPI

include(joinpath(@__DIR__, "plot_common.jl"))

function parse_conflict_args(args, script_dir)
    base = parse_plot_args(args, script_dir)
    run_file = joinpath(base.in_dir, "iface_fine_F1_half.json")
    for a in args
        if startswith(a, "--run-file=")
            run_file = split(a, "="; limit=2)[2]
        end
    end
    return (; base..., run_file)
end

poiseuille_exact_vx(y, U_max, H) = 4 * U_max * y * (H - y) / H^2

function build_conflict_figure(run_path; dpi=200)
    run_data = load_json_or_hint(
        run_path,
        "julia --project=run -t 4 -e 'using TrixiParticles; trixi_include(\"validation/interface_robustness_2d_refinement/validation_interface_robustness_2d_refinement.jl\"; variant_id=\"F1_half\", category=\"R5\", max_spacing=0.01, wall_spacing_factor=2.0, ob_spacing_factor=2.0, box_mode=:half_height, t_end=3.0, t_window_start=2.0, run_name=\"iface_fine_F1_half\", force_rerun=true)'"
    )

    meta = get(run_data, "metadata", Dict())
    params = get(meta, "parameters", Dict())
    snap_name = get(meta, "snapshot_file", nothing)
    snap_path = isnothing(snap_name) ?
                replace(run_path, r"\.json$" => "_snapshot.json") :
                joinpath(dirname(run_path), snap_name)
    isfile(snap_path) || error("Snapshot file not found: $snap_path")
    snapshot = JSON.parsefile(snap_path)

    L = Float64(snapshot["channel_length"])
    H = Float64(snapshot["channel_height"])
    t_snap = Float64(snapshot["t"])
    dx_min = Float64(params["min_spacing"])
    U_max = Float64(get(params, "U_max", 1.5 * get(params, "mean_velocity", 1.0)))

    parts = snapshot["particles"]
    px = Float64.(parts["x"])
    py = Float64.(parts["y"])
    pspacing = Float64.(parts["spacing"])
    ptarget = Float64.(parts["target_spacing"])
    pfixed = Bool.(parts["is_fixed"])

    spacing_ratio = pspacing ./ dx_min
    target_ratio = ptarget ./ dx_min

    # --------------------------------------------------------------------------
    # (a) 2D Discrete Particles colored by actual spacing (dx / dx_min)
    # --------------------------------------------------------------------------
    pa_w, pa_h = 540, 320
    pixel_size_a = max(L / (0.80 * pa_w), H / (0.78 * pa_h))
    ms_a = clamp.(0.48 .* pspacing ./ pixel_size_a, 1.0, 10.0)

    pa = scatter(px, py;
                 marker_z=spacing_ratio,
                 color=:viridis,
                 clims=(1.0, 2.0),
                 marker=:circle,
                 markerstrokewidth=0,
                 markersize=ms_a,
                 aspect_ratio=:equal,
                 xlims=(0.0, L),
                 ylims=(0.0, H),
                 xlabel="x",
                 ylabel="y",
                 legend=false,
                 colorbar=true,
                 colorbar_title="dx / dx_min",
                 grid=false,
                 title=@sprintf("(a) Actual spacing (t = %.2f s)", t_snap))

    # Overlay dashed rectangle for solution box [0.3, 0.7] x [0.0, 0.2]
    plot!(pa, [0.3, 0.7, 0.7, 0.3, 0.3], [0.0, 0.0, 0.2, 0.2, 0.0];
          color=COL_VERMILLION, linestyle=:dash, linewidth=1.6, label="")

    # --------------------------------------------------------------------------
    # (b) Zoomed Particle Strip (0.40 <= x <= 0.60) by Criterion Role
    # --------------------------------------------------------------------------
    mask_b = (px .>= 0.40) .& (px .<= 0.60)
    px_b = px[mask_b]
    py_b = py[mask_b]
    sp_b = pspacing[mask_b]
    tr_b = target_ratio[mask_b]
    fx_b = pfixed[mask_b]

    pb_w, pb_h = 360, 320
    pixel_size_b = max(0.20 / (0.55 * pb_w), H / (0.78 * pb_h))
    ms_b = clamp.(0.45 .* sp_b ./ pixel_size_b, 1.2, 10.0)

    is_fixed_coarse = fx_b .& (tr_b .> 1.5)
    is_fixed_fine = fx_b .& (tr_b .<= 1.5)
    is_graded = .!fx_b

    pb = plot(; aspect_ratio=:equal,
              xlims=(0.40, 0.60),
              ylims=(0.0, H),
              xticks=[0.40, 0.50, 0.60],
              xlabel="x",
              ylabel="y",
              title="(b) Criterion role (0.40 <= x <= 0.60)",
              legend=:outerright,
              grid=false)

    if any(is_graded)
        scatter!(pb, px_b[is_graded], py_b[is_graded];
                 color=COL_SKY, marker=:circle, markerstrokewidth=0,
                 markersize=ms_b[is_graded], label="Graded (free)")
    end
    if any(is_fixed_fine)
        scatter!(pb, px_b[is_fixed_fine], py_b[is_fixed_fine];
                 color=COL_BLUE, marker=:circle, markerstrokewidth=0,
                 markersize=ms_b[is_fixed_fine], label="Fixed fine (box)")
    end
    if any(is_fixed_coarse)
        scatter!(pb, px_b[is_fixed_coarse], py_b[is_fixed_coarse];
                 color=COL_VERMILLION, marker=:circle, markerstrokewidth=0,
                 markersize=ms_b[is_fixed_coarse], label="Fixed coarse (wall)")
    end
    hline!(pb, [0.2]; color=COL_BLACK, linestyle=:dash, linewidth=1.2, label="Box top (y = 0.2)")

    # --------------------------------------------------------------------------
    # (c) 1D Wall-Normal Spacing Profile (0.45 <= x <= 0.55)
    # --------------------------------------------------------------------------
    mask_c = (px .>= 0.45) .& (px .<= 0.55)
    py_c = py[mask_c]
    sr_c = spacing_ratio[mask_c]
    tr_c = target_ratio[mask_c]
    fx_c = pfixed[mask_c]

    perm_c = sortperm(py_c)
    py_c_sorted = py_c[perm_c]
    tr_c_sorted = tr_c[perm_c]

    pc = plot(; xlims=(0.0, H),
              ylims=(0.82, 2.15),
              xlabel="y",
              ylabel="Spacing / dx_min",
              title="(c) Wall-normal spacing (0.45 <= x <= 0.55)",
              legend=:bottomright)

    vspan!(pc, [0.0, 0.2]; color=COL_SKY, alpha=0.12, label="Solution box [0, 0.2]")
    hline!(pc, [1.0]; color=COL_GRAY, linestyle=:dash, linewidth=1.0, label="dx_min (1.0)")
    hline!(pc, [2.0]; color=COL_GRAY, linestyle=:dot, linewidth=1.0, label="dx_max (2.0)")

    if any(.!fx_c)
        scatter!(pc, py_c[.!fx_c], sr_c[.!fx_c];
                 color=COL_SKY, alpha=0.55, markerstrokewidth=0, markersize=2.8,
                 label="Actual dx (graded)")
    end
    if any(fx_c)
        scatter!(pc, py_c[fx_c], sr_c[fx_c];
                 color=COL_VERMILLION, alpha=0.55, markerstrokewidth=0, markersize=2.8,
                 label="Actual dx (fixed)")
    end
    plot!(pc, py_c_sorted, tr_c_sorted;
          color=COL_BLACK, linewidth=1.8, label="Target spacing")

    # --------------------------------------------------------------------------
    # (d) Velocity Error Profile at x = 0.5 (t = t_end) vs Mirrored (H - y)
    # --------------------------------------------------------------------------
    vp = get(run_data, "velocity_profiles", nothing)
    isnothing(vp) && error("Run JSON has no `velocity_profiles` data.")
    y_prof = Float64.(vp["y_positions"])
    vx_end = Float64[isnothing(v) ? NaN : Float64(v) for v in vp["v_x"][end]]
    t_prof = Float64(vp["times"][end])
    v_ex = poiseuille_exact_vx.(y_prof, U_max, H)

    err_pct = 100.0 .* (vx_end .- v_ex) ./ U_max
    err_mirrored = reverse(err_pct)

    pd = plot(; xlims=(0.0, H),
              ylims=(-0.95, 0.95),
              xlabel="y",
              ylabel="(v_x - v_exact) / U_max (%)",
              title=@sprintf("(d) Velocity error at x = %.2f (t = %.2f s)", Float64(vp["x"]), t_prof),
              legend=:topright)

    vspan!(pd, [0.0, 0.2]; color=COL_SKY, alpha=0.12, label="Solution box [0, 0.2]")
    hline!(pd, [0.0]; color=COL_BLACK, linestyle=:dot, linewidth=0.9, label="")
    plot!(pd, y_prof, err_pct; color=COL_BLUE, linewidth=2.0, label="v_sim - v_exact")
    plot!(pd, y_prof, err_mirrored; color=COL_GRAY, linestyle=:dash, linewidth=1.6,
          label="Mirrored (H - y)")

    fig = plot(pa, pb, pc, pd;
               layout=(2, 2),
               size=(1120, 740),
               margin=5Plots.mm)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    apply_plot_defaults!()
    opts = parse_conflict_args(ARGS, @__DIR__)
    fig = build_conflict_figure(opts.run_file; dpi=opts.dpi)
    save_figure(fig, opts.out_dir, "interface_half_height_conflict"; dpi=opts.dpi)
end

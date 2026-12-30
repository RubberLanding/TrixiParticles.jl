# Plot single-IC vertically graded inflow–fluid–outflow test figures.
#
# Generates 3 figures (PNG + PDF in `plots/`):
#   1. graded_inflow_spacing_fields[_quick] : 2x2 dx_eff_mean heatmaps (t=0 vs t_end)
#   2. graded_inflow_y_profiles[_quick]     : vertical dx_eff_mean(y) vs analytical & velocity error
#   3. graded_inflow_robustness[_quick]     : v_l2(t) & mass_ratio(t)
#
# Usage:
#   julia --project=run validation/graded_inflow_2d_refinement/plot_graded_inflow.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
opts = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/graded_inflow_2d_refinement/variation_graded_inflow.jl" *
       (opts.quick ? " --quick" : "")

summary_path = joinpath(opts.in_dir, "summary_graded_inflow$(opts.suffix).json")
summary_data = load_json_or_hint(summary_path, hint)

function _load_case(case_name)
    p = joinpath(opts.in_dir, "$(case_name)$(opts.suffix).json")
    return isfile(p) ? JSON.parsefile(p) : nothing
end

# ------------------------------------------------------------------------------
# Figure 1: 1x2 Effective Spacing Heatmaps (t=0 vs t_end for r=2)
# ------------------------------------------------------------------------------
hm_specs = [("graded_r2_ref", "spacing_t0", "r=2, refined (t = 0)", (1.0, 2.0)),
    ("graded_r2_ref", "spacing_tend", "r=2, refined (t = t_end)", (1.0, 2.0))]

hm_plots = Plots.Plot[]
for (cname, field, ttl, clim) in hm_specs
    d = _load_case(cname)
    if isnothing(d) || isempty(get(d, field, []))
        push!(hm_plots, plot(; title="$ttl (no data)", framestyle=:box))
        continue
    end
    bins = d[field]
    xs_u = sort(unique(Float64(b["x"]) for b in bins))
    ys_u = sort(unique(Float64(b["y"]) for b in bins))
    z = fill(NaN, length(ys_u), length(xs_u))
    x_idx = Dict(v => i for (i, v) in enumerate(xs_u))
    y_idx = Dict(v => j for (j, v) in enumerate(ys_u))
    for b in bins
        z[y_idx[Float64(b["y"])], x_idx[Float64(b["x"])]] = Float64(b["dx_eff_mean"])
    end
    push!(hm_plots,
          heatmap(xs_u, ys_u, z;
                  clims=clim, color=:viridis,
                  aspect_ratio=:equal, xlims=(0.0, 1.0), ylims=(0.0, 0.4),
                  xlabel="x", ylabel="y", title=ttl,
                  colorbar_title="dx_eff / dx_min"))
end

fig1 = plot(hm_plots...; layout=(1, 2), size=(940, 280), margin=3Plots.mm)
save_figure(fig1, opts.out_dir, "graded_inflow_spacing_fields$(opts.suffix)"; dpi=opts.dpi)

# ------------------------------------------------------------------------------
# Figure 2: Vertical Profiles across y in [0, H]
# ------------------------------------------------------------------------------
prof_specs = [("graded_r2_ref", "r=2, refined", COL_GREEN, :solid),
    ("graded_r2_noref", "r=2, no ref.", COL_ORANGE, :dash)]

py1 = plot(; xlabel="y", ylabel="Effective spacing dx_eff / dx_min",
           title="(a) Vertical spacing grading (0.2 < x < 0.8)",
           xlims=(0.0, 0.4), legend=:topright)
py2 = plot(; xlabel="y", ylabel="Velocity error (u - u_ex) / U_max",
           title="(b) Vertical velocity error profile",
           xlims=(0.0, 0.4), legend=:topright)
hline!(py2, [0.0]; color=COL_BLACK, linestyle=:dot, linewidth=0.8, label="")

# Plot analytical target curve for r=2 if present
for (cname, lbl, col) in [("graded_r2_ref", "r=2 target", COL_GRAY)]
    d = _load_case(cname)
    isnothing(d) && continue
    yp = get(d, "y_profile", [])
    isempty(yp) && continue
    yv = [Float64(r["y"]) for r in yp]
    tv = [Float64(r["target_analytical"]) for r in yp]
    plot!(py1, yv, tv; color=col, linestyle=:dot, linewidth=1.3, label=lbl)
end

for (cname, lbl, col, ls) in prof_specs
    d = _load_case(cname)
    isnothing(d) && continue
    yp = get(d, "y_profile", [])
    isempty(yp) && continue
    yv = Float64[]
    dxv = Float64[]
    uv = Float64[]
    for row in yp
        (isnothing(row["dx_eff_mean"]) || isnothing(row["u_err_norm"])) && continue
        push!(yv, Float64(row["y"]))
        push!(dxv, Float64(row["dx_eff_mean"]))
        push!(uv, Float64(row["u_err_norm"]))
    end
    isempty(yv) && continue
    plot!(py1, yv, dxv; color=col, linestyle=ls, label=lbl)
    plot!(py2, yv, uv; color=col, linestyle=ls, label=lbl)
end

fig2 = plot(py1, py2; layout=(1, 2), size=(940, 380), margin=4Plots.mm)
save_figure(fig2, opts.out_dir, "graded_inflow_y_profiles$(opts.suffix)"; dpi=opts.dpi)

# ------------------------------------------------------------------------------
# Figure 3: Time Evolution of Accuracy & Mass Conservation
# ------------------------------------------------------------------------------
pt1 = plot(; xlabel="Time t", ylabel="Velocity L2 error (%)",
           title="(a) Velocity L2 error over time", legend=:topright)
pt2 = plot(; xlabel="Time t", ylabel="Channel mass / (rho_0 L H)",
           title="(b) Channel mass conservation", legend=:topright)
hline!(pt2, [1.0]; color=COL_GRAY, linestyle=:dot, linewidth=0.9, label="Exact (1.0)")

for (cname, lbl, col, ls) in prof_specs
    d = _load_case(cname)
    isnothing(d) && continue
    ts = get(d, "time_series", [])
    isempty(ts) && continue
    tv = [Float64(r["t"]) for r in ts]
    vv = [100 * Float64(r["v_l2"]) for r in ts]
    mv = [Float64(r["mass_ratio"]) for r in ts]
    plot!(pt1, tv, vv; color=col, linestyle=ls, label=lbl)
    plot!(pt2, tv, mv; color=col, linestyle=ls, label=lbl)
end

fig3 = plot(pt1, pt2; layout=(1, 2), size=(940, 380), margin=4Plots.mm)
save_figure(fig3, opts.out_dir, "graded_inflow_robustness$(opts.suffix)"; dpi=opts.dpi)

# ------------------------------------------------------------------------------
# Figure 4: Particle-Level Start (t = 0) vs. End (t = t_end) Snapshots
# ------------------------------------------------------------------------------
snap_specs = [("graded_r2_ref", "snapshot_t0", "r=2, refined (t = 0)", 2.0),
    ("graded_r2_ref", "snapshot_tend", "r=2, refined (t = t_end)", 2.0)]

ms_per_unit = 148.0
snap_plots = Plots.Plot[]
for (cname, field, ttl, ratio_val) in snap_specs
    d = _load_case(cname)
    snap = isnothing(d) ? Dict() : get(d, field, Dict())
    walls = isnothing(d) ? Dict() : get(d, "wall_coords", Dict())
    if isempty(snap) || !haskey(snap, "fluid_x")
        push!(snap_plots, plot(; title="$ttl (no snapshot)", framestyle=:box))
        continue
    end

    min_spacing = Float64(get(get(get(d, "metadata", Dict()), "parameters", Dict()),
                              "min_spacing", 0.02 / ratio_val))
    all_x = vcat(Float64.(snap["ob_x"]), Float64.(snap["fluid_x"]))
    all_y = vcat(Float64.(snap["ob_y"]), Float64.(snap["fluid_y"]))
    all_dx = vcat(Float64.(snap["ob_dx"]), Float64.(snap["fluid_dx"]))
    all_dx_phys = all_dx .* min_spacing
    t_val = Float64(snap["t"])
    n_fl = length(snap["fluid_x"])
    n_ob = length(snap["ob_x"])

    p_snap = plot(; aspect_ratio=:equal, xlims=(-0.22, 1.22), ylims=(-0.08, 0.48),
                  xlabel="x", ylabel="y",
                  title=@sprintf("%s (t=%.2f, N_fl=%d, N_ob=%d)", ttl, t_val, n_fl, n_ob),
                  legend=false)

    if !isempty(walls) && haskey(walls, "x")
        scatter!(p_snap, Float64.(walls["x"]), Float64.(walls["y"]);
                 color=COL_GRAY, markersize=ms_per_unit * min_spacing,
                 markerstrokewidth=0, alpha=0.35)
    end

    scatter!(p_snap, all_x, all_y;
             zcolor=all_dx, color=:viridis, clims=(1.0, ratio_val),
             markersize=ms_per_unit .* all_dx_phys, markerstrokewidth=0.15,
             markerstrokecolor=COL_BLACK, colorbar_title="dx_eff / dx_min")

    vline!(p_snap, [0.0, 1.0]; color=COL_BLACK, linestyle=:dash, linewidth=1.2)
    push!(snap_plots, p_snap)
end

fig4 = plot(snap_plots...; layout=(1, 2), size=(1080, 290), margin=3Plots.mm)
save_figure(fig4, opts.out_dir, "graded_inflow_particles$(opts.suffix)"; dpi=opts.dpi)

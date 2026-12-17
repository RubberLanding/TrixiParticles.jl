# Plot Study 3: Child velocity gradient (`split_velocity_gradient`) in the refined Poiseuille box (E2).
#
# Usage:
#   julia --project=run validation/poiseuille_flow_2d_refinement/plot_child_velocity_gradient.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_child_velocity_gradient.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_child_velocity_gradient$(cfg.suffix).json"),
                            hint)
max_spacings = Float64.(summary["max_spacings"])
t_end = summary["t_end"]
rows_by_dx = Dict(Float64(r["max_spacing"]) => r for r in summary["rows"])

u_runs = Dict{Float64, Any}()
runs = Dict{Tuple{Float64, String}, Any}()
for dx in max_spacings
    u_runs[dx] = load_json_or_hint(joinpath(cfg.in_dir,
                                            "study3_uniform_dx$(dx)$(cfg.suffix).json"),
                                   hint)
    for gtag in ("nograd", "grad")
        runs[(dx, gtag)] = load_json_or_hint(joinpath(cfg.in_dir,
                                                      "study3_box_max$(dx)_min$(dx / 2)_$(gtag)$(cfg.suffix).json"),
                                             hint)
    end
end

level_colors = [COL_BLUE, COL_VERMILLION, COL_GREEN, COL_PURPLE, COL_ORANGE]

# (a) Region & box v_l2: nograd vs grad
s_specs = [("nograd", "v_l2", "nograd (region)", COL_BLUE, 0.45),
           ("grad", "v_l2", "grad (region)", COL_BLUE, 0.95),
           ("nograd", "v_l2_box", "nograd (box)", COL_VERMILLION, 0.45),
           ("grad", "v_l2_box", "grad (box)", COL_VERMILLION, 0.95)]

series_vals = [[100 * rows_by_dx[dx][gt][m] for dx in max_spacings]
               for (gt, m, _, _, _) in s_specs]
series_anns = [[@sprintf("%.2f", 100 * rows_by_dx[dx][gt][m]) for dx in max_spacings]
               for (gt, m, _, _, _) in s_specs]
max_y = maximum(maximum.(series_vals))

p1 = plot(; title="(a) Steady-window v_l2 (delta_L2 annotated)", titlelocation=:left,
          ylabel="velocity L2 error [%]",
          xticks=(1:length(max_spacings), ["dx=$(dx)" for dx in max_spacings]),
          ylims=(0, max_y * 1.32), legend=:topright)
grouped_bars!(p1, 1:length(max_spacings), series_vals,
              [s[3] for s in s_specs], [s[4] for s in s_specs];
              annots=series_anns, alphas=[s[5] for s in s_specs], annot_fontsize=6)

for (i, dx) in enumerate(max_spacings)
    delta = rows_by_dx[dx]["relative_v_l2_change_pct"]
    y_top = 100 * max(rows_by_dx[dx]["nograd"]["v_l2"], rows_by_dx[dx]["grad"]["v_l2"])
    annotate!(p1, i - 0.18, y_top * 1.13,
              text(@sprintf("%+.1f%%", delta), 8, :center, COL_GRAY))
end

# (b) Streamwise v_l2(x) profile showing entrance jump removal
p2 = plot(; title="(b) Streamwise v_l2(x) (box entrance at x=0.3)", titlelocation=:left,
          xlabel="x", ylabel="bin velocity L2 error [%]", ylims=(0, Inf), legend=:best)
vline!(p2, [0.3, 0.7]; color=COL_GRAY, linestyle=:dot, linewidth=1.0, label="box bounds")
for (i, dx) in enumerate(max_spacings)
    col = level_colors[mod1(i, length(level_colors))]
    xp0 = runs[(dx, "nograd")]["x_profile"]
    xp1 = runs[(dx, "grad")]["x_profile"]
    plot!(p2, [r["x"] for r in xp0], [100 * r["v_l2"] for r in xp0];
          color=col, linestyle=:dash, label="dx=$dx nograd")
    plot!(p2, [r["x"] for r in xp1], [100 * r["v_l2"] for r in xp1];
          color=col, linestyle=:solid, label="dx=$dx grad")
end

# (c) v_l2(t) over time
p3 = plot(; title="(c) Region v_l2(t) over time", titlelocation=:left,
          xlabel="t", ylabel="velocity L2 error [%]", ylims=(0, Inf), legend=:best)
for (i, dx) in enumerate(max_spacings)
    col = level_colors[mod1(i, length(level_colors))]
    ts0 = runs[(dx, "nograd")]["time_series"]
    ts1 = runs[(dx, "grad")]["time_series"]
    plot!(p3, [r["t"] for r in ts0], [100 * r["v_l2"] for r in ts0];
          color=col, linestyle=:dash, label="dx=$dx nograd")
    plot!(p3, [r["t"] for r in ts1], [100 * r["v_l2"] for r in ts1];
          color=col, linestyle=:solid, label="dx=$dx grad")
end

plt = plot(p1, p2, p3; layout=(1, 3), size=(1550, 480), margin=6Plots.mm,
           plot_title="E2 Study 3: Child Velocity Gradient under Setting I (t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "study3_child_velocity_gradient$(cfg.suffix)"; dpi=cfg.dpi)

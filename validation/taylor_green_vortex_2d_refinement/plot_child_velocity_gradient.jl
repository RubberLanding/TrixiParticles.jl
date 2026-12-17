# Plot Study 3: Child velocity gradient (`split_velocity_gradient`) in the refined TGV (E1).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_child_velocity_gradient.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_child_velocity_gradient.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_child_velocity_gradient$(cfg.suffix).json"),
                            hint)
levels = Int.(summary["levels"])
t_end = summary["t_end"]
rows_by_n = Dict(Int(r["n"]) => r for r in summary["rows"])

runs = Dict{Tuple{Int, String}, Any}()
for n in levels, gtag in ("nograd", "grad")
    runs[(n, gtag)] = load_json_or_hint(joinpath(cfg.in_dir,
                                                 "study3_refined_n$(n)_$(2 * n)_$(gtag)$(cfg.suffix).json"),
                                        hint)
end

level_colors = [COL_BLUE, COL_VERMILLION, COL_GREEN, COL_PURPLE, COL_ORANGE]

# (a) Global & box v_l2 at t_end: nograd vs grad
s_specs = [("nograd", "v_l2", "nograd (global)", COL_BLUE, 0.45),
           ("grad", "v_l2", "grad (global)", COL_BLUE, 0.95),
           ("nograd", "v_l2_box", "nograd (box)", COL_VERMILLION, 0.45),
           ("grad", "v_l2_box", "grad (box)", COL_VERMILLION, 0.95)]

series_vals = [[100 * rows_by_n[n][gt][m] for n in levels] for (gt, m, _, _, _) in s_specs]
series_anns = [[@sprintf("%.2f", 100 * rows_by_n[n][gt][m]) for n in levels]
               for (gt, m, _, _, _) in s_specs]
max_y = maximum(maximum.(series_vals))

p1 = plot(; title="(a) Error at t = $t_end (delta_L2 annotated)", titlelocation=:left,
          ylabel="v_l2 error at t_end [%]",
          xticks=(1:length(levels), ["n=$(n)->$(2 * n)" for n in levels]),
          ylims=(0, max_y * 1.32), legend=:topright)
grouped_bars!(p1, 1:length(levels), series_vals,
              [s[3] for s in s_specs], [s[4] for s in s_specs];
              annots=series_anns, alphas=[s[5] for s in s_specs], annot_fontsize=6)

for (i, n) in enumerate(levels)
    delta = rows_by_n[n]["relative_v_l2_change_pct"]
    y_top = 100 * max(rows_by_n[n]["nograd"]["v_l2"], rows_by_n[n]["grad"]["v_l2"])
    annotate!(p1, i - 0.18, y_top * 1.13,
              text(@sprintf("%+.1f%%", delta), 8, :center, COL_GRAY))
end

# (b) Global v_l2 over time
p2 = plot(; title="(b) Global v_l2 over time", titlelocation=:left,
          xlabel="t", ylabel="global v_l2 error [%]", ylims=(0, Inf), legend=:best)
for (i, n) in enumerate(levels)
    col = level_colors[mod1(i, length(level_colors))]
    ts0 = runs[(n, "nograd")]["time_series"]
    ts1 = runs[(n, "grad")]["time_series"]
    plot!(p2, [r["t"] for r in ts0], [100 * r["v_l2"] for r in ts0];
          color=col, linestyle=:dash, label="n=$n nograd")
    plot!(p2, [r["t"] for r in ts1], [100 * r["v_l2"] for r in ts1];
          color=col, linestyle=:solid, label="n=$n grad")
end

# (c) Kinetic energy error over time
p3 = plot(; title="(c) Kinetic energy error over time", titlelocation=:left,
          xlabel="t", ylabel="kinetic energy error [%]", legend=:best)
plot!(p3, [0.0, t_end], [0.0, 0.0]; color=COL_GRAY, linewidth=0.8, label="")
for (i, n) in enumerate(levels)
    col = level_colors[mod1(i, length(level_colors))]
    ts0 = runs[(n, "nograd")]["time_series"]
    ts1 = runs[(n, "grad")]["time_series"]
    plot!(p3, [r["t"] for r in ts0], [100 * r["kinetic_energy_error"] for r in ts0];
          color=col, linestyle=:dash, label="n=$n nograd")
    plot!(p3, [r["t"] for r in ts1], [100 * r["kinetic_energy_error"] for r in ts1];
          color=col, linestyle=:solid, label="n=$n grad")
end

plt = plot(p1, p2, p3; layout=(1, 3), size=(1550, 480), margin=6Plots.mm,
           plot_title="E1 Study 3: Child Velocity Gradient under Setting I (t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "study3_child_velocity_gradient$(cfg.suffix)"; dpi=cfg.dpi)

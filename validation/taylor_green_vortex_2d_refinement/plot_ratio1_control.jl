# Plot Diagnostic Study: Ratio-1 matched-shifting control in the Taylor-Green vortex (E1).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_ratio1_control.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_ratio1_control.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_ratio1_control$(cfg.suffix).json"),
                            hint)
levels = Int.(summary["levels"])
t_end = summary["t_end"]
rows_by_n = Dict(Int(r["n"]) => r for r in summary["rows"])

u_runs = Dict(n => load_json_or_hint(joinpath(cfg.in_dir,
                                              "ratio1_uniform_n$(n)$(cfg.suffix).json"),
                                     hint) for n in levels)
c_runs = Dict(n => load_json_or_hint(joinpath(cfg.in_dir,
                                              "ratio1_control_n$(n)$(cfg.suffix).json"),
                                     hint) for n in levels)
r_runs = Dict(n => load_json_or_hint(joinpath(cfg.in_dir,
                                              "ratio1_refined_n$(n)_$(2 * n)$(cfg.suffix).json"),
                                     hint) for n in levels)

# (a) Global v_l2 & (b) Box v_l2 vs n (log-log)
function make_ratio1_conv_panel(u_key, c_key, r_key, title; show_legend=false)
    u_vals = [100 * rows_by_n[n][u_key] for n in levels]
    c_vals = [100 * rows_by_n[n][c_key] for n in levels]
    r_vals = [100 * rows_by_n[n][r_key] for n in levels]
    ymin = min(minimum(u_vals), minimum(c_vals), minimum(r_vals)) * 0.65
    ymax = max(maximum(u_vals), maximum(c_vals), maximum(r_vals)) * 1.35

    p = plot(; title, titlelocation=:left,
             xlabel="n (coarse particles per unit length)",
             ylabel="velocity L2 error [%]",
             xscale=:log10, yscale=:log10,
             xticks=(levels, string.(levels)),
             ylims=(ymin, ymax),
             legend=show_legend ? :bottomleft : false)

    plot!(p, levels, u_vals; color=COL_BLUE, marker=:circle, label="uniform")
    plot!(p, levels, c_vals; color=COL_GREEN, marker=:diamond,
          label="ratio-1 control (extra shifting, 0 splits)")
    plot!(p, levels, r_vals; color=COL_VERMILLION, marker=:square,
          label="refined (n -> 2n)")
    add_reference_slopes!(p, Float64(levels[1]), u_vals[1],
                          Float64(minimum(levels)), Float64(maximum(levels)))
    return p
end

p1 = make_ratio1_conv_panel("uniform_v_l2", "ratio1_v_l2", "refined_v_l2",
                            "(a) Global velocity L2 at t_end"; show_legend=true)
p2 = make_ratio1_conv_panel("uniform_v_l2_box", "ratio1_v_l2_box", "refined_v_l2_box",
                            "(b) Refined box velocity L2 at t_end"; show_legend=false)

# (c) Error decomposition at t_end [pp]
decomp_specs = [("shifting_effect", "shifting effect (ratio1 - uniform)", COL_GREEN),
                ("refinement_effect", "refinement effect (refined - ratio1)", COL_ORANGE),
                ("total_net", "total net (refined - uniform)", COL_VERMILLION)]
series_vals = [[100 * rows_by_n[n][k] for n in levels] for (k, _, _) in decomp_specs]
all_vals = reduce(vcat, series_vals)
y_min_c = min(0.0, minimum(all_vals))
y_max_c = max(0.0, maximum(all_vals))
y_span_c = max(y_max_c - y_min_c, 0.1)

p3 = plot(; title="(c) Global v_l2 error decomposition at t_end", titlelocation=:left,
          ylabel="v_l2 difference [pp]",
          xticks=(1:length(levels), ["n=$n" for n in levels]),
          ylims=(y_min_c - 0.22 * y_span_c, y_max_c + 0.25 * y_span_c),
          legend=:best)
plot!(p3, [0.4, length(levels) + 0.6], [0.0, 0.0]; color=COL_GRAY, linewidth=0.9, label="")
grouped_bars!(p3, 1:length(levels), series_vals,
              [s[2] for s in decomp_specs], [s[3] for s in decomp_specs])

n_series = length(series_vals)
w = 0.78 / n_series
for s in 1:n_series
    xs = [xc + (s - (n_series + 1) / 2) * w for xc in 1:length(levels)]
    for (x, y) in zip(xs, series_vals[s])
        va = y >= 0 ? :bottom : :top
        annotate!(p3, x, y, text(@sprintf("%+.2f", y), 6, va, COL_BLACK))
    end
end

# (d) Time evolution at finest n
n_finest = maximum(levels)
p4 = plot(; title="(d) n = $n_finest over time (solid: global, dashed: box)",
          titlelocation=:left, xlabel="t", ylabel="velocity L2 error [%]",
          ylims=(0, Inf), legend=:best)

for (run_dict, label, col) in [(u_runs[n_finest], "uniform", COL_BLUE),
                               (c_runs[n_finest], "ratio-1 control", COL_GREEN),
                               (r_runs[n_finest], "refined n=$(n_finest)->$(2 * n_finest)",
                                COL_VERMILLION)]
    ts = run_dict["time_series"]
    t = [r["t"] for r in ts]
    plot!(p4, t, [100 * r["v_l2"] for r in ts]; color=col, label=label)
    plot!(p4, t, [100 * r["v_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1260, 900), margin=6Plots.mm,
           plot_title="E1 Diagnostic: Ratio-1 Matched-Shifting Control (Setting I, t_end = $t_end)",
           plot_titlefontsize=10)
save_figure(plt, cfg.out_dir, "ratio1_control$(cfg.suffix)"; dpi=cfg.dpi)

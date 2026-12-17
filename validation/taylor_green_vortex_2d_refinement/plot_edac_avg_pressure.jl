# Plot Diagnostic Study: EDAC `average_pressure_reduction` check in the Taylor-Green vortex (E1).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_edac_avg_pressure.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_edac_avg_pressure.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_edac_avg_pressure$(cfg.suffix).json"),
                            hint)
n = Int(summary["n"])
t_end = summary["t_end"]

run_specs = [("uniform", "avgp_on", "uniform (avg_p=true)", COL_BLUE, :solid),
             ("uniform", "avgp_off", "uniform (avg_p=false)", COL_SKY, :dash),
             ("refined", "avgp_on", "refined (avg_p=true)", COL_VERMILLION, :solid),
             ("refined", "avgp_off", "refined (avg_p=false)", COL_GREEN, :dash)]

runs = Dict{Tuple{String, String}, Any}()
for (mode, avg_tag, _, _, _) in run_specs
    tag = mode == "refined" ? "refined_n$(n)_$(2 * n)" : "uniform_n$(n)"
    runs[(mode, avg_tag)] = load_json_or_hint(joinpath(cfg.in_dir,
                                                       "edac_avgp_$(tag)_$(avg_tag)$(cfg.suffix).json"),
                                              hint)
end

# (a) Mean velocity drift over time (log10 y-axis)
p1 = plot(; title="(a) Mean velocity drift over time", titlelocation=:left,
          xlabel="t", ylabel="mean velocity drift [% of v_rms]",
          yscale=:log10, ylims=(1e-14, Inf), legend=:best)
for (mode, avg_tag, label, col, ls) in run_specs
    ts = runs[(mode, avg_tag)]["time_series"]
    t = [r["t"] for r in ts]
    drift_pct = [max(100 * r["mean_velocity_drift"], 1e-14) for r in ts]
    plot!(p1, t, drift_pct; color=col, linestyle=ls, label=label)
end

# (b) Velocity L2 error over time (solid: global, dashed: box)
p2 = plot(; title="(b) Velocity L2 (solid: global, dashed: box)", titlelocation=:left,
          xlabel="t", ylabel="velocity L2 error [%]", ylims=(0, Inf), legend=:best)
for (mode, avg_tag, label, col, _) in run_specs
    ts = runs[(mode, avg_tag)]["time_series"]
    t = [r["t"] for r in ts]
    ls_g = avg_tag == "avgp_on" ? :solid : :dot
    plot!(p2, t, [100 * r["v_l2"] for r in ts]; color=col, linestyle=ls_g, label=label)
    plot!(p2, t, [100 * r["v_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

# (c) Pressure L2 error over time (solid: global, dashed: box)
p3 = plot(; title="(c) Pressure L2 (solid: global, dashed: box)", titlelocation=:left,
          xlabel="t", ylabel="pressure L2 error [%]", ylims=(0, Inf), legend=:best)
for (mode, avg_tag, label, col, _) in run_specs
    ts = runs[(mode, avg_tag)]["time_series"]
    t = [r["t"] for r in ts]
    ls_g = avg_tag == "avgp_on" ? :solid : :dot
    plot!(p3, t, [100 * r["p_l2"] for r in ts]; color=col, linestyle=ls_g, label=label)
    plot!(p3, t, [100 * r["p_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

plt = plot(p1, p2, p3; layout=(1, 3), size=(1550, 480), margin=6Plots.mm,
           plot_title="E1 Diagnostic: EDAC average_pressure_reduction (n = $n, t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "edac_avg_pressure$(cfg.suffix)"; dpi=cfg.dpi)

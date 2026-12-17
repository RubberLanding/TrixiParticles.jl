# Plot 3-way viscosity comparison in the refined Taylor-Green vortex (E1).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_viscosity_3way.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_viscosity_3way.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_viscosity_3way$(cfg.suffix).json"),
                            hint)
n = summary["n"]
t_end = summary["t_end"]

visc_styles = [("adami_arith", "Adami (V_a²+V_b²)", COL_PURPLE, :solid, 1.8),
               ("morris", "Morris", COL_VERMILLION, :solid, 1.8),
               ("adami_geom", "Adami (2 V_a V_b)", COL_GREEN, :dashdot, 2.2)]

runs = Dict{Tuple{String, String}, Any}()
for row in summary["rows"]
    mode = row["mode"]
    visc = row["viscosity"]
    tag = mode == "refined" ? "refined_n$(n)_$(2 * n)" : "uniform_n$(n)"
    runs[(mode, visc)] = load_json_or_hint(joinpath(cfg.in_dir,
                                                    "viscosity_3way_$(tag)_$(visc)$(cfg.suffix).json"),
                                           hint)
end

# (a) Velocity L2 error over time
p1 = plot(; title="(a) Velocity L2 (solid: global, dashed: box)", titlelocation=:left,
          xlabel="t", ylabel="velocity L2 error [%]", ylims=(0, Inf), legend=:best)

ts_u = runs[("uniform", "morris")]["time_series"]
t_u = [r["t"] for r in ts_u]
plot!(p1, t_u, [100 * r["v_l2"] for r in ts_u]; color=COL_BLUE,
      label="uniform Morris")
plot!(p1, t_u, [100 * r["v_l2_box"] for r in ts_u]; color=COL_BLUE, linestyle=:dash,
      linewidth=1.2, label="")

ts_ua = runs[("uniform", "adami_arith")]["time_series"]
t_ua = [r["t"] for r in ts_ua]
plot!(p1, t_ua, [100 * r["v_l2"] for r in ts_ua]; color=COL_SKY, linestyle=:dot,
      linewidth=2.0, label="uniform Adami (V_a²+V_b²)")
plot!(p1, t_ua, [100 * r["v_l2_box"] for r in ts_ua]; color=COL_SKY, linestyle=:dash,
      linewidth=1.1, label="")

for (visc, label, col, ls, lw) in visc_styles
    ts = runs[("refined", visc)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p1, t, [100 * r["v_l2"] for r in ts]; color=col, linestyle=ls, linewidth=lw,
          label="refined $label")
    plot!(p1, t, [100 * r["v_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

# (b) Kinetic energy error over time
p2 = plot(; title="(b) Kinetic energy error over time", titlelocation=:left,
          xlabel="t", ylabel="kinetic energy error [%]", legend=:best)
plot!(p2, [0.0, t_end], [0.0, 0.0]; color=COL_GRAY, linewidth=0.8, label="")
plot!(p2, t_u, [100 * r["kinetic_energy_error"] for r in ts_u]; color=COL_BLUE,
      label="uniform Morris")
plot!(p2, t_ua, [100 * r["kinetic_energy_error"] for r in ts_ua]; color=COL_SKY,
      linestyle=:dot, linewidth=2.0, label="uniform Adami (V_a²+V_b²)")
for (visc, label, col, ls, lw) in visc_styles
    ts = runs[("refined", visc)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p2, t, [100 * r["kinetic_energy_error"] for r in ts]; color=col, linestyle=ls,
          linewidth=lw, label="refined $label")
end

# (c) Static viscous acceleration L2 error
bar_keys = ["adami_arith", "adami_geom", "morris"]
uni_err = [runs[("uniform", k)]["static_viscosity"][end]["accel_l2_error"]
           for k in bar_keys]
ref_err = [runs[("refined", k)]["static_viscosity"][end]["accel_l2_error"]
           for k in bar_keys]
uni_ann = [@sprintf("%.3f\nP=%+.3f",
                    runs[("uniform", k)]["static_viscosity"][end]["accel_l2_error"],
                    runs[("uniform", k)]["static_viscosity"][end]["power_ratio"])
           for k in bar_keys]
ref_ann = [@sprintf("%.3f\nP=%+.3f\ndm=%.0f%%",
                    runs[("refined", k)]["static_viscosity"][end]["accel_l2_error"],
                    runs[("refined", k)]["static_viscosity"][end]["power_ratio"],
                    runs[("refined", k)]["static_viscosity"][end]["rms_mass_contrast_pct"])
           for k in bar_keys]

ymax = max(maximum(uni_err), maximum(ref_err))
p3 = plot(; title="(c) Static viscous operator (exact v)", titlelocation=:left,
          ylabel="static viscous accel. L2 error",
          xticks=(1:3, ["Adami\n(V_a²+V_b²)", "Adami\n(2 V_a V_b)", "Morris"]),
          ylims=(0, ymax * 1.35), legend=:topright)
grouped_bars!(p3, 1:3, [uni_err, ref_err], ["uniform", "refined"],
              [COL_BLUE, COL_VERMILLION]; annots=[uni_ann, ref_ann], annot_fontsize=6)

plt = plot(p1, p2, p3; layout=(1, 3), size=(1550, 480), margin=6Plots.mm,
           plot_title="E1 3-Way Viscosity Comparison (n = $n, t_end = $t_end, eps = 1e-6)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "viscosity_3way$(cfg.suffix)"; dpi=cfg.dpi)

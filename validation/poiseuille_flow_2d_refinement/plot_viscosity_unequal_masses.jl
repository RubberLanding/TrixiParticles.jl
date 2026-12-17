# Plot Study 1: Viscosity with unequal masses in the refined Poiseuille box (E2).
#
# Usage:
#   julia --project=run validation/poiseuille_flow_2d_refinement/plot_viscosity_unequal_masses.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_viscosity_unequal_masses.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_viscosity_unequal_masses$(cfg.suffix).json"),
                            hint)
max_spacing = summary["max_spacing"]
t_end = summary["t_end"]

visc_styles = [("adami_eps1e-6", "Adami (eps=1e-6)", COL_PURPLE),
               ("morris_eps1e-6", "Morris (eps=1e-6)", COL_VERMILLION),
               ("morris_eps1e-2", "Morris (eps=1e-2)", COL_GREEN)]

runs = Dict{Tuple{String, String}, Any}()
for row in summary["rows"]
    c = row["case"]
    visc = row["viscosity"]
    mode = c == "uniform" ? "uniform_dx$(max_spacing)" :
           "box_max$(max_spacing)_min$(max_spacing / 2)"
    runs[(c, visc)] = load_json_or_hint(joinpath(cfg.in_dir,
                                                 "study1_$(mode)_$(visc)$(cfg.suffix).json"),
                                        hint)
end

# (a) Velocity L2 error over time
p1 = plot(; title="(a) Velocity L2 over time (solid: region, dashed: box)",
          titlelocation=:left, xlabel="t", ylabel="velocity L2 error [%]",
          ylims=(0, Inf), legend=:best)

ts_u = runs[("uniform", "morris_eps1e-6")]["time_series"]
t_u = [r["t"] for r in ts_u]
plot!(p1, t_u, [100 * r["v_l2"] for r in ts_u]; color=COL_BLUE,
      label="uniform Morris (eps=1e-6)")

ts_ua = runs[("uniform", "adami_eps1e-6")]["time_series"]
t_ua = [r["t"] for r in ts_ua]
plot!(p1, t_ua, [100 * r["v_l2"] for r in ts_ua]; color=COL_SKY, linestyle=:dot,
      linewidth=2.0, label="uniform Adami (eps=1e-6)")

for (visc, label, col) in visc_styles
    ts = runs[("box", visc)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p1, t, [100 * r["v_l2"] for r in ts]; color=col, label="box $label")
    plot!(p1, t, [100 * r["v_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

# (b) Streamwise v_l2(x) profile
p2 = plot(; title="(b) Streamwise v_l2(x) over steady window", titlelocation=:left,
          xlabel="x", ylabel="bin velocity L2 error [%]", ylims=(0, Inf), legend=:best)
xp_u = runs[("uniform", "morris_eps1e-6")]["x_profile"]
plot!(p2, [r["x"] for r in xp_u], [100 * r["v_l2"] for r in xp_u];
      color=COL_BLUE, label="uniform Morris (eps=1e-6)")
for (visc, label, col) in visc_styles
    xp = runs[("box", visc)]["x_profile"]
    plot!(p2, [r["x"] for r in xp], [100 * r["v_l2"] for r in xp];
          color=col, label="box $label")
end

# (c) Static viscous acceleration L2 error
visc_keys = [k for (k, _, _) in visc_styles]
uni_err = [runs[("uniform", k)]["static_viscosity"][end]["accel_l2_error"]
           for k in visc_keys]
box_err = [runs[("box", k)]["static_viscosity"][end]["accel_l2_error"]
           for k in visc_keys]
uni_ann = [@sprintf("%.3f\nstd=%.2fG",
                    runs[("uniform", k)]["static_viscosity"][end]["accel_l2_error"],
                    runs[("uniform", k)]["static_viscosity"][end]["accel_std_G"])
           for k in visc_keys]
box_ann = [@sprintf("%.3f\nstd=%.2fG\ndm=%.0f%%",
                    runs[("box", k)]["static_viscosity"][end]["accel_l2_error"],
                    runs[("box", k)]["static_viscosity"][end]["accel_std_G"],
                    runs[("box", k)]["static_viscosity"][end]["rms_mass_contrast_pct"])
           for k in visc_keys]

ymax = max(maximum(uni_err), maximum(box_err))
p3 = plot(; title="(c) Static viscous operator (exact v, core)", titlelocation=:left,
          ylabel="static viscous accel. L2 error",
          xticks=(1:3, ["Adami\n(1e-6)", "Morris\n(1e-6)", "Morris\n(1e-2)"]),
          ylims=(0, ymax * 1.38), legend=:topright)
grouped_bars!(p3, 1:3, [uni_err, box_err], ["uniform", "refined box"],
              [COL_BLUE, COL_VERMILLION]; annots=[uni_ann, box_ann], annot_fontsize=6)

plt = plot(p1, p2, p3; layout=(1, 3), size=(1550, 480), margin=6Plots.mm,
           plot_title="E2 Study 1: Viscosity with Unequal Masses (max_dx = $max_spacing, t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "study1_viscosity_unequal_masses$(cfg.suffix)"; dpi=cfg.dpi)

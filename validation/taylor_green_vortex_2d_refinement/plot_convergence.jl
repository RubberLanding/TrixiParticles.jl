# Plot Study 4: Uniform vs. refined convergence of the Taylor-Green vortex (E1, Setting I).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_convergence.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_convergence.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_convergence$(cfg.suffix).json"),
                            hint)
levels = Int.(summary["levels"])
t_end = summary["t_end"]
rows_by_n = Dict(Int(r["n"]) => r for r in summary["rows"])

u_runs = Dict(n => load_json_or_hint(joinpath(cfg.in_dir,
                                              "study4_uniform_n$(n)$(cfg.suffix).json"),
                                     hint) for n in levels)
r_runs = Dict(n => load_json_or_hint(joinpath(cfg.in_dir,
                                              "study4_refined_n$(n)_$(2 * n)$(cfg.suffix).json"),
                                     hint) for n in levels)

level_colors = [COL_BLUE, COL_VERMILLION, COL_GREEN, COL_PURPLE, COL_ORANGE]
dx_coarse = [1.0 / n for n in levels]
dx_fine = [1.0 / (2 * n) for n in levels]
all_dx = sort(unique(vcat(dx_coarse, dx_fine)); rev=true)
all_dx_labels = ["1/$(round(Int, 1 / d))" for d in all_dx]

# (a) Global v_l2 & (b) Box v_l2 vs dx_min
function make_conv_panel(u_key, r_key, net_key, title; show_legend=false)
    u_vals = [100 * rows_by_n[n][u_key] for n in levels]
    r_vals = [100 * rows_by_n[n][r_key] for n in levels]
    ymin = min(minimum(u_vals), minimum(r_vals)) * 0.65
    ymax = max(maximum(u_vals), maximum(r_vals)) * 1.35

    p = plot(; title, titlelocation=:left,
             xlabel="smallest particle spacing dx_min",
             ylabel="velocity L2 error [%]",
             xscale=:log10, yscale=:log10, xflip=true,
             xticks=(all_dx, all_dx_labels), xrotation=20,
             ylims=(ymin, ymax),
             legend=show_legend ? :bottomleft : false)

    plot!(p, dx_coarse, u_vals; color=COL_BLUE, marker=:circle,
          label="uniform (dx_min = 1/n)")
    plot!(p, dx_fine, r_vals; color=COL_VERMILLION, marker=:square,
          label="refined (dx_min = 1/(2n))")
    add_reference_slopes!(p, dx_coarse[1], u_vals[1], minimum(dx_fine), maximum(dx_coarse))

    for (n, dx_f, r_val) in zip(levels, dx_fine, r_vals)
        net_pp = 100 * rows_by_n[n][net_key]
        y_off = net_pp < 0 ? r_val * 0.78 : r_val * 1.24
        annotate!(p, dx_f, y_off, text(@sprintf("%+.2f pp", net_pp), 7, :center, COL_GRAY))
    end
    return p
end

p1 = make_conv_panel("uniform_v_l2", "refined_v_l2", "net_v_l2",
                     "(a) Global velocity L2 at t_end"; show_legend=true)
p2 = make_conv_panel("uniform_v_l2_box", "refined_v_l2_box", "net_v_l2_box",
                     "(b) Refined box velocity L2 at t_end"; show_legend=false)

# (c) Time evolution across levels
p3 = plot(; title="(c) Velocity L2 over time (dashed: uniform, solid: refined)",
          titlelocation=:left, xlabel="t", ylabel="global v_l2 error [%]",
          ylims=(0, Inf), legend=:best)
for (i, n) in enumerate(levels)
    col = level_colors[mod1(i, length(level_colors))]
    tu = u_runs[n]["time_series"]
    tr = r_runs[n]["time_series"]
    plot!(p3, [r["t"] for r in tu], [100 * r["v_l2"] for r in tu];
          color=col, linestyle=:dash, linewidth=1.3, label="uniform n=$n")
    plot!(p3, [r["t"] for r in tr], [100 * r["v_l2"] for r in tr];
          color=col, linestyle=:solid, linewidth=1.8, label="refined n=$(n)->$(2 * n)")
end

# (d) Residual mean velocity drift over time
n_finest = maximum(levels)
tu_f = u_runs[n_finest]["time_series"]
p4 = plot(; title="(d) Residual mean velocity drift (EDAC avg. pressure)",
          titlelocation=:left, xlabel="t", ylabel="mean velocity drift [% of v_rms]",
          ylims=(0, Inf), legend=:best)
plot!(p4, [r["t"] for r in tu_f], [100 * r["mean_velocity_drift"] for r in tu_f];
      color=COL_GRAY, linestyle=:dash, label="uniform n=$n_finest")
for (i, n) in enumerate(levels)
    col = level_colors[mod1(i, length(level_colors))]
    tr = r_runs[n]["time_series"]
    plot!(p4, [r["t"] for r in tr], [100 * r["mean_velocity_drift"] for r in tr];
          color=col, linestyle=:solid, label="refined n=$(n)->$(2 * n)")
end

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1260, 900), margin=6Plots.mm,
           plot_title="E1 Study 4: Uniform vs. Refined Convergence (Setting I, t_end = $t_end). Annotations: net = refined - uniform coarse",
           plot_titlefontsize=10)
save_figure(plt, cfg.out_dir, "study4_convergence$(cfg.suffix)"; dpi=cfg.dpi)

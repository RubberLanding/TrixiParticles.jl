# Plot Study 4: Uniform vs. refined convergence of plane Poiseuille flow (E2, Setting I).
#
# Usage:
#   julia --project=run validation/poiseuille_flow_2d_refinement/plot_convergence.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_convergence.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_convergence$(cfg.suffix).json"),
                            hint)
uniform_levels = Float64.(summary["uniform_levels"])
walls_levels = Float64.(summary["walls_max_levels"])
box_levels = Float64.(summary["box_max_levels"])
study_b_max = Float64(summary["study_b_max"])
study_b_ratios = Int.(summary["study_b_ratios"])
t_end = summary["t_end"]

u_runs = Dict(dx => load_json_or_hint(joinpath(cfg.in_dir,
                                               "study4_uniform_dx$(dx)$(cfg.suffix).json"),
                                      hint) for dx in uniform_levels)
w_runs = Dict(dx => load_json_or_hint(joinpath(cfg.in_dir,
                                               "study4_walls_max$(dx)_min$(dx / 2)_r2$(cfg.suffix).json"),
                                      hint) for dx in walls_levels)
b_runs = Dict(dx => load_json_or_hint(joinpath(cfg.in_dir,
                                               "study4_box_max$(dx)_min$(dx / 2)_r2$(cfg.suffix).json"),
                                      hint) for dx in box_levels)

# (a) Log-log convergence of v_l2 vs dx_min
u_vals = [100 * u_runs[dx]["summary"]["v_l2"] for dx in uniform_levels]
w_dx_min = [dx / 2 for dx in walls_levels]
w_vals = [100 * w_runs[dx]["summary"]["v_l2"] for dx in walls_levels]
b_dx_min = [dx / 2 for dx in box_levels]
b_vals = [100 * b_runs[dx]["summary"]["v_l2"] for dx in box_levels]

all_dx = sort(unique(vcat(uniform_levels, w_dx_min, b_dx_min)); rev=true)
all_dx_labels = [string(d) for d in all_dx]
ymin = min(minimum(u_vals), minimum(w_vals), minimum(b_vals)) * 0.65
ymax = max(maximum(u_vals), maximum(w_vals), maximum(b_vals)) * 1.35

p1 = plot(; title="(a) Steady-window v_l2 vs. dx_min (net = refined - uniform coarse)",
          titlelocation=:left, xlabel="smallest particle spacing dx_min",
          ylabel="velocity L2 error [%]",
          xscale=:log10, yscale=:log10, xflip=true,
          xticks=(all_dx, all_dx_labels), xrotation=20,
          ylims=(ymin, ymax), legend=:bottomleft)
plot!(p1, uniform_levels, u_vals; color=COL_BLUE, marker=:circle,
      label="uniform (dx_min = dx)")
plot!(p1, w_dx_min, w_vals; color=COL_VERMILLION, marker=:square,
      label="walls (dx_min = dx/2)")
plot!(p1, b_dx_min, b_vals; color=COL_ORANGE, marker=:diamond,
      label="box (dx_min = dx/2)")
add_reference_slopes!(p1, uniform_levels[1], u_vals[1],
                      minimum(all_dx), maximum(all_dx))

for row in summary["walls_rows"]
    dx_f = row["min_spacing"]
    y_val = 100 * row["walls_v_l2"]
    net_pp = 100 * row["net_v_l2"]
    annotate!(p1, dx_f, y_val * 1.24,
              text(@sprintf("%+.2f", net_pp), 7, :center, COL_VERMILLION))
end
for row in summary["box_rows"]
    dx_f = row["min_spacing"]
    y_val = 100 * row["box_v_l2"]
    net_pp = 100 * row["net_v_l2"]
    annotate!(p1, dx_f, y_val * 0.78,
              text(@sprintf("%+.2f", net_pp), 7, :center, COL_ORANGE))
end

# (b) Pressure-gradient error |dpdx_error| + Study B
dp_u = [abs(100 * u_runs[dx]["summary"]["dpdx_error"]) for dx in walls_levels]
dp_w = [abs(100 * w_runs[dx]["summary"]["dpdx_error"]) for dx in walls_levels]
dp_b = [haskey(b_runs, dx) ? abs(100 * b_runs[dx]["summary"]["dpdx_error"]) : 0.0
        for dx in walls_levels]
p2 = plot(; title="(b) Pressure-gradient error |dp/dx err| [%]", titlelocation=:left,
          ylabel="|dp/dx error| [%]",
          xticks=(1:length(walls_levels), ["max=$(dx)" for dx in walls_levels]),
          ylims=(0, max(maximum(dp_u), maximum(dp_w), maximum(dp_b), 0.5) * 1.3),
          legend=:topright)
grouped_bars!(p2, 1:length(walls_levels), [dp_u, dp_w, dp_b],
              ["uniform coarse", "walls (r=2)", "box (r=2)"],
              [COL_BLUE, COL_VERMILLION, COL_ORANGE];
              annots=[[@sprintf("%.2f", v) for v in dp_u],
                      [@sprintf("%.2f", v) for v in dp_w],
                      [haskey(b_runs, dx) ? @sprintf("%.2f", abs(100 * b_runs[dx]["summary"]["dpdx_error"])) : "n/a"
                       for dx in walls_levels]],
              annot_fontsize=6)

# (c) v_l2(t) time evolution
level_colors = [COL_BLUE, COL_VERMILLION, COL_GREEN, COL_PURPLE, COL_ORANGE]
p3 = plot(; title="(c) Velocity L2(t) (dashed: uniform, dot: box, solid: walls)",
          titlelocation=:left, xlabel="t", ylabel="velocity L2 error [%]",
          ylims=(0, Inf), legend=:best)
for (i, dx) in enumerate(walls_levels)
    col = level_colors[mod1(i, length(level_colors))]
    tu = u_runs[dx]["time_series"]
    tw = w_runs[dx]["time_series"]
    plot!(p3, [r["t"] for r in tu], [100 * r["v_l2"] for r in tu];
          color=col, linestyle=:dash, linewidth=1.3, label="uni dx=$dx")
    plot!(p3, [r["t"] for r in tw], [100 * r["v_l2"] for r in tw];
          color=col, linestyle=:solid, linewidth=1.8, label="walls dx=$dx")
    if haskey(b_runs, dx)
        tb = b_runs[dx]["time_series"]
        plot!(p3, [r["t"] for r in tb], [100 * r["v_l2"] for r in tb];
              color=col, linestyle=:dot, linewidth=1.6, label="box dx=$dx")
    end
end

# (d) Streamwise flux_error(x) at finest common box/walls level
common_dx = minimum(intersect(walls_levels, box_levels))
p4 = plot(; title="(d) Streamwise flux error(x) at max_dx = $common_dx",
          titlelocation=:left, xlabel="x", ylabel="mass flux error [%]", legend=:best)
hline!(p4, [0.0]; color=COL_GRAY, linewidth=0.8, label="")
xp_u = u_runs[common_dx]["x_profile"]
xp_w = w_runs[common_dx]["x_profile"]
xp_b = b_runs[common_dx]["x_profile"]
plot!(p4, [r["x"] for r in xp_u], [100 * r["flux_error"] for r in xp_u];
      color=COL_BLUE, linestyle=:dash, label="uniform dx=$common_dx")
plot!(p4, [r["x"] for r in xp_b], [100 * r["flux_error"] for r in xp_b];
      color=COL_ORANGE, label="box dx=$common_dx")
plot!(p4, [r["x"] for r in xp_w], [100 * r["flux_error"] for r in xp_w];
      color=COL_VERMILLION, label="walls dx=$common_dx")

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1260, 900), margin=6Plots.mm,
           plot_title="E2 Study 4: Uniform vs. Refined Convergence (Setting I, t_end = $t_end)",
           plot_titlefontsize=10)
save_figure(plt, cfg.out_dir, "study4_convergence$(cfg.suffix)"; dpi=cfg.dpi)

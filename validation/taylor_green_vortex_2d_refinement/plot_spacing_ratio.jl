# Plot Spacing-Ratio Sweep in the Taylor-Green vortex (E1, Setting I).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_spacing_ratio.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_spacing_ratio.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_spacing_ratio$(cfg.suffix).json"),
                            hint)
n = Int(summary["n"])
ratios = Int.(summary["ratios"])
t_end = summary["t_end"]
rows = summary["rows"]

row_uni = first(filter(r -> !r["refined"], rows))
rows_by_r = Dict(Int(r["resolution_ratio"]) => r for r in rows if r["refined"])

u_run = load_json_or_hint(joinpath(cfg.in_dir, "$(row_uni["run_name"]).json"), hint)
r_runs = Dict(r => load_json_or_hint(joinpath(cfg.in_dir, "$(rows_by_r[r]["run_name"]).json"),
                                     hint) for r in ratios)

ratio_colors = [COL_VERMILLION, COL_GREEN, COL_PURPLE, COL_ORANGE, COL_SKY]

# Helper to extract non-nothing (x, y_pct) pairs
function _valid_xy(xs, vals)
    ox = Float64[]
    oy = Float64[]
    for (x, v) in zip(xs, vals)
        if !isnothing(v)
            push!(ox, Float64(x))
            push!(oy, 100 * Float64(v))
        end
    end
    return ox, oy
end

# (a) Velocity L2 error at t_end by region vs. spacing ratio r
all_rows = vcat([row_uni], [rows_by_r[r] for r in ratios])
x_pos = collect(1:length(all_rows))
x_labels = vcat(["uni\n(1/$n)"], ["r=$r\n(1/$(n * r))" for r in ratios])

p1_ymax = maximum(100 * Float64(r[k]) for r in all_rows, k in ("v_l2", "v_l2_box", "v_l2_graded", "v_l2_coarse") if !isnothing(r[k]))
p1 = plot(; title="(a) Velocity L2 at t_end by region", titlelocation=:left,
          xlabel="spacing ratio r (dx_min)", ylabel="velocity L2 error [%]",
          xticks=(x_pos, x_labels), ylims=(0, p1_ymax * 1.15), legend=:best)

for (key, label, col, marker, ls) in [("v_l2", "global", COL_BLACK, :circle, :solid),
                                      ("v_l2_box", "refined box", COL_BLUE, :square, :solid),
                                      ("v_l2_graded", "transition (graded)", COL_VERMILLION,
                                       :diamond, :solid),
                                      ("v_l2_coarse", "coarse region", COL_GREEN,
                                       :utriangle, :dash)]
    xs, ys = _valid_xy(x_pos, [r[key] for r in all_rows])
    if !isempty(xs)
        plot!(p1, xs, ys; color=col, marker=marker, linestyle=ls, label=label)
    end
end

# (b) Refined box velocity L2 over time
p2_ymax = max(maximum(100 * Float64(row["v_l2_box"]) for row in u_run["time_series"]),
              maximum(100 * Float64(row["v_l2_box"]) for r in ratios for row in r_runs[r]["time_series"]))
p2 = plot(; title="(b) Refined box velocity L2 over time", titlelocation=:left,
          xlabel="t", ylabel="box velocity L2 error [%]",
          ylims=(0, p2_ymax * 1.15), legend=:best)

ts_u = u_run["time_series"]
plot!(p2, [r["t"] for r in ts_u], [100 * r["v_l2_box"] for r in ts_u];
      color=COL_BLUE, linestyle=:dash, linewidth=1.6, label="uniform (r=1)")
for (i, r) in enumerate(ratios)
    col = ratio_colors[mod1(i, length(ratio_colors))]
    ts = r_runs[r]["time_series"]
    n_mean = round(Int, rows_by_r[r]["n_particles_mean"])
    plot!(p2, [row["t"] for row in ts], [100 * row["v_l2_box"] for row in ts];
          color=col, linestyle=:solid, label="r=$r (N≈$n_mean)")
end

# (c) Transition-zone (graded) velocity L2 over time
p3_vals = vcat([100 * Float64(row["v_l2"]) for row in ts_u],
               [100 * Float64(row["v_l2_graded"]) for r in ratios for row in r_runs[r]["time_series"] if !isnothing(row["v_l2_graded"])])
p3 = plot(; title="(c) Transition-zone velocity L2 over time", titlelocation=:left,
          xlabel="t", ylabel="graded velocity L2 error [%]",
          ylims=(0, maximum(p3_vals) * 1.15), legend=:best)

plot!(p3, [r["t"] for r in ts_u], [100 * r["v_l2"] for r in ts_u];
      color=COL_BLUE, linestyle=:dash, linewidth=1.4, label="uniform global (ref)")
for (i, r) in enumerate(ratios)
    col = ratio_colors[mod1(i, length(ratio_colors))]
    ts = r_runs[r]["time_series"]
    xs, ys = _valid_xy([row["t"] for row in ts], [row["v_l2_graded"] for row in ts])
    if !isempty(xs)
        plot!(p3, xs, ys; color=col, linestyle=:solid, label="r=$r graded")
    end
end

# (d) Per-region density RMS at t_end across spacing ratios
reg_keys = [("density_rms_coarse", "coarse", COL_BLUE),
            ("density_rms_graded", "transition (graded)", COL_VERMILLION),
            ("density_rms_fine", "fine", COL_GREEN)]

series_vals = [[isnothing(rows_by_r[r][k]) ? 0.0 : 100 * Float64(rows_by_r[r][k])
                for r in ratios] for (k, _, _) in reg_keys]
series_ann = [[isnothing(rows_by_r[r][k]) ? "--" :
               @sprintf("%.2f", 100 * Float64(rows_by_r[r][k]))
               for r in ratios] for (k, _, _) in reg_keys]

uni_rho_pct = isnothing(row_uni["density_rms_coarse"]) ? 0.0 :
              100 * Float64(row_uni["density_rms_coarse"])
ymax_d = max(uni_rho_pct, maximum(maximum(sv) for sv in series_vals))

p4 = plot(; title="(d) Region density RMS at t_end", titlelocation=:left,
          xlabel="spacing ratio r", ylabel="density RMS [% of rho_0]",
          xticks=(1:length(ratios), ["r=$r" for r in ratios]),
          ylims=(0, max(ymax_d * 1.45, 0.1)), legend=:topright)

grouped_bars!(p4, 1:length(ratios), series_vals,
              [rk[2] for rk in reg_keys], [rk[3] for rk in reg_keys];
              annots=series_ann, annot_fontsize=7)
plot!(p4, [0.4, length(ratios) + 0.6], [uni_rho_pct, uni_rho_pct];
      color=COL_GRAY, linestyle=:dash, linewidth=1.2,
      label=@sprintf("uniform (%.2f%%)", uni_rho_pct))

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1260, 900), margin=6Plots.mm,
           plot_title="E1 Spacing-Ratio Sweep (fixed max_spacing = 1/$n, Setting I, t_end = $t_end)",
           plot_titlefontsize=10)
save_figure(plt, cfg.out_dir, "spacing_ratio$(cfg.suffix)"; dpi=cfg.dpi)

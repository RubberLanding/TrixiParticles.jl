# Plot Study 2: Shifting equilibrium & PST coupling in Poiseuille flow (E2).
#
# Usage:
#   julia --project=run validation/poiseuille_flow_2d_refinement/plot_shifting_equilibrium.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_shifting_equilibrium.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_shifting_equilibrium$(cfg.suffix).json"),
                            hint)
max_spacing = summary["max_spacing"]
t_end = summary["t_end"]
rows = summary["rows"]

variant_styles = [("eq15_default_pst", "Eq.15 + def. PST", COL_ORANGE),
                  ("psteq_default_pst", "pst_eq + def. PST", COL_PURPLE),
                  ("setting_I", "Setting I", COL_VERMILLION),
                  ("setting_F", "Setting F", COL_GREEN)]

by_key = Dict((String(r["case"]), String(r["variant"])) => r for r in rows)
runs = Dict{Tuple{String, String}, Any}()
runs[("uniform", "uniform")] = load_json_or_hint(joinpath(cfg.in_dir,
                                                          "study2_uniform_dx$(max_spacing)$(cfg.suffix).json"),
                                                 hint)
for r in rows
    c = String(r["case"])
    var = String(r["variant"])
    c == "uniform" && continue
    fname = "study2_$(c)_max$(max_spacing)_min$(max_spacing / 2)_$(var)$(cfg.suffix).json"
    runs[(c, var)] = load_json_or_hint(joinpath(cfg.in_dir, fname), hint)
end

u_v_l2_pct = 100 * by_key[("uniform", "uniform")]["v_l2"]

# (a) Window-mean v_l2 for :box vs :walls across variants
box_vals = [100 * by_key[("box", v)]["v_l2"] for (v, _, _) in variant_styles]
walls_vals = [100 * by_key[("walls", v)]["v_l2"] for (v, _, _) in variant_styles]
box_anns = [@sprintf("%.3f", val) for val in box_vals]
walls_anns = [@sprintf("%.3f", val) for val in walls_vals]
max_y = max(maximum(box_vals), maximum(walls_vals), u_v_l2_pct)

p1 = plot(; title="(a) Steady-window v_l2 (dashed: uniform = $(@sprintf("%.3f%%", u_v_l2_pct)))",
          titlelocation=:left, ylabel="velocity L2 error [%]",
          xticks=(1:length(variant_styles), [l for (_, l, _) in variant_styles]),
          xrotation=12, ylims=(0, max_y * 1.28), legend=:topright)
grouped_bars!(p1, 1:length(variant_styles), [box_vals, walls_vals],
              ["box", "walls"], [COL_ORANGE, COL_VERMILLION];
              annots=[box_anns, walls_anns], annot_fontsize=6)
hline!(p1, [u_v_l2_pct]; color=COL_BLUE, linestyle=:dash, linewidth=1.4,
       label="uniform coarse")

# (b) :walls v_l2(t) over time
p2 = plot(; title="(b) Walls series v_l2(t) over time", titlelocation=:left,
          xlabel="t", ylabel="velocity L2 error [%]", ylims=(0, Inf), legend=:best)
ts_u = runs[("uniform", "uniform")]["time_series"]
plot!(p2, [r["t"] for r in ts_u], [100 * r["v_l2"] for r in ts_u];
      color=COL_BLUE, linestyle=:dash, label="uniform coarse")
for (var, label, col) in variant_styles
    ts = runs[("walls", var)]["time_series"]
    plot!(p2, [r["t"] for r in ts], [100 * r["v_l2"] for r in ts];
          color=col, label=label)
end

# (c) :walls streamwise flux_error(x)
p3 = plot(; title="(c) Walls series streamwise flux error(x)", titlelocation=:left,
          xlabel="x", ylabel="mass flux error [%]", legend=:best)
hline!(p3, [0.0]; color=COL_GRAY, linewidth=0.8, label="")
xp_u = runs[("uniform", "uniform")]["x_profile"]
plot!(p3, [r["x"] for r in xp_u], [100 * r["flux_error"] for r in xp_u];
      color=COL_BLUE, linestyle=:dash, label="uniform coarse")
for (var, label, col) in variant_styles
    xp = runs[("walls", var)]["x_profile"]
    plot!(p3, [r["x"] for r in xp], [100 * r["flux_error"] for r in xp];
          color=col, label=label)
end

# (d) Per-region density RMS error for :box
regions = [("density_rms_coarse", "coarse"),
           ("density_rms_graded", "graded"),
           ("density_rms_fine", "fine")]
active_regions = [(rk, rl) for (rk, rl) in regions
                  if any(!isnothing(get(by_key[("box", s[1])], rk, nothing))
                         for s in variant_styles)]

series_vals = Vector{Vector{Float64}}()
series_annots = Vector{Vector{String}}()
for (var, _, _) in variant_styles
    local vals = Float64[]
    anns = String[]
    for (rk, _) in active_regions
        raw = get(by_key[("box", var)], rk, nothing)
        v = isnothing(raw) ? 0.0 : 100 * raw
        push!(vals, v)
        push!(anns, isnothing(raw) ? "n/a" : @sprintf("%.2f", v))
    end
    push!(series_vals, vals)
    push!(series_annots, anns)
end

max_rho = maximum(maximum.(series_vals); init=0.1)
p4 = plot(; title="(d) Box per-region density RMS error", titlelocation=:left,
          ylabel="density RMS error [%]",
          xticks=(1:length(active_regions), [rl for (_, rl) in active_regions]),
          ylims=(0, max(max_rho * 1.28, 0.1)), legend=:topleft)
grouped_bars!(p4, 1:length(active_regions), series_vals,
              [s[2] for s in variant_styles], [s[3] for s in variant_styles];
              annots=series_annots, annot_fontsize=6)

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1260, 880), margin=6Plots.mm,
           plot_title="E2 Study 2: Shifting Equilibrium & PST Coupling (max_dx = $max_spacing, t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "study2_shifting_equilibrium$(cfg.suffix)"; dpi=cfg.dpi)

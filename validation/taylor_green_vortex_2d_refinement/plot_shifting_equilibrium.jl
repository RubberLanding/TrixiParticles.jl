# Plot Study 2: Shifting equilibrium & PST coupling in the refined Taylor-Green vortex (E1).
#
# Panels: (a) global v_l2 vs. resolution, (b) v_l2(t) at finest n, (c) kinetic energy
# error over time, and (d) per-region density RMS (coarse, graded, fine).
# Takeaway: mismatched equilibria (`Eq.15 + default PST`) gain energy and diverge with
# resolution; `pst_eq + default PST` avoids blow-up but produces the largest density RMS
# in the graded/fine zones (weighting by `m_b / (rho_a + rho_b)` instead of `m_b / (2 rho_0)`);
# Setting I and Setting F align both shifters via `m_b / (2 rho_0)` (`haftu_density`) without
# the PST momentum term, achieving lower v_l2 than uniform and low density RMS.
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_shifting_equilibrium.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_shifting_equilibrium.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_shifting_equilibrium$(cfg.suffix).json"),
                            hint)
levels = Int.(summary["levels"])
t_end = summary["t_end"]
rows = summary["rows"]

variant_styles = [("uniform", "uniform", COL_BLUE, :circle),
                  ("eq15_default_pst", "Eq.15 + default PST", COL_ORANGE, :utriangle),
                  ("psteq_default_pst", "pst_eq + default PST", COL_PURPLE, :diamond),
                  ("setting_I", "Setting I", COL_VERMILLION, :square),
                  ("setting_F", "Setting F", COL_GREEN, :dtriangle)]

by_key = Dict((Int(r["n"]), String(r["variant"])) => r for r in rows)
runs = Dict{Tuple{Int, String}, Any}()
for r in rows
    local n = Int(r["n"])
    var = String(r["variant"])
    fname = var == "uniform" ? "study2_uniform_n$(n)$(cfg.suffix).json" :
            "study2_refined_n$(n)_$(2 * n)_$(var)$(cfg.suffix).json"
    runs[(n, var)] = load_json_or_hint(joinpath(cfg.in_dir, fname), hint)
end

n_finest = maximum(levels)

# (a) Global v_l2 vs resolution (or bar chart if single level)
if length(levels) >= 2
    p1 = plot(; title="(a) Global v_l2 at t = $t_end vs. resolution", titlelocation=:left,
              xlabel="n (coarse particles per unit length)",
              ylabel="global v_l2 error [%]",
              xscale=:log10, yscale=:log10,
              xticks=(levels, string.(levels)), legend=:bottomleft)
    for (var, label, col, mk) in variant_styles
        ys = [100 * by_key[(n, var)]["v_l2"] for n in levels]
        plot!(p1, levels, ys; color=col, marker=mk, label=label)
    end
    ref_y = 100 * by_key[(levels[1], "uniform")]["v_l2"]
    add_reference_slopes!(p1, Float64(levels[1]), ref_y, Float64(minimum(levels)),
                          Float64(maximum(levels)))
else
    n0 = levels[1]
    vals = [100 * by_key[(n0, var)]["v_l2"] for (var, _, _, _) in variant_styles]
    cols = [col for (_, _, col, _) in variant_styles]
    labels = [label for (_, label, _, _) in variant_styles]
    p1 = plot(; title="(a) Global v_l2 at t = $t_end (n = $n0)", titlelocation=:left,
              ylabel="global v_l2 error [%]",
              xticks=(1:length(labels), labels), xrotation=15,
              ylims=(0, maximum(vals) * 1.22), legend=false)
    bar!(p1, 1:length(vals), vals; color=cols, fillalpha=0.92, linecolor=cols)
    for (i, val) in enumerate(vals)
        annotate!(p1, i, val, text(@sprintf("%.2f%%", val), 7, :bottom, COL_BLACK))
    end
end

# (b) Velocity L2 over time at finest n
p2 = plot(; title="(b) n = $n_finest over time (solid: global, dashed: box)",
          titlelocation=:left, xlabel="t", ylabel="v_l2 error [%]",
          ylims=(0, Inf), legend=:best)
for (var, label, col, _) in variant_styles
    ts = runs[(n_finest, var)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p2, t, [100 * r["v_l2"] for r in ts]; color=col, label=label)
    plot!(p2, t, [100 * r["v_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

# (c) Kinetic energy error over time at finest n
p3 = plot(; title="(c) Kinetic energy error at n = $n_finest", titlelocation=:left,
          xlabel="t", ylabel="kinetic energy error [%]", legend=:best)
plot!(p3, [0.0, t_end], [0.0, 0.0]; color=COL_GRAY, linewidth=0.8, label="")
for (var, label, col, _) in variant_styles
    ts = runs[(n_finest, var)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p3, t, [100 * r["kinetic_energy_error"] for r in ts]; color=col, label=label)
end

# (d) Per-region density RMS error at finest n
regions = [("density_rms_coarse", "coarse"),
           ("density_rms_graded", "graded"),
           ("density_rms_fine", "fine")]
ref_styles = [s for s in variant_styles if s[1] != "uniform"]
active_regions = [(rk, rl) for (rk, rl) in regions
                  if any(!isnothing(get(by_key[(n_finest, s[1])], rk, nothing))
                         for s in ref_styles)]

series_vals = Vector{Vector{Float64}}()
series_annots = Vector{Vector{String}}()
for (var, _, _, _) in ref_styles
    local vals = Float64[]
    anns = String[]
    for (rk, _) in active_regions
        raw = get(by_key[(n_finest, var)], rk, nothing)
        v = isnothing(raw) ? 0.0 : 100 * raw
        push!(vals, v)
        push!(anns, isnothing(raw) ? "n/a" : @sprintf("%.2f", v))
    end
    push!(series_vals, vals)
    push!(series_annots, anns)
end

max_rho = maximum(maximum.(series_vals); init=0.1)
p4 = plot(; title="(d) Per-region density RMS at n = $n_finest, t = $t_end",
          titlelocation=:left, ylabel="density RMS error [%]",
          xticks=(1:length(active_regions), [rl for (_, rl) in active_regions]),
          ylims=(0, max(max_rho * 1.28, 0.1)), legend=:topleft)
grouped_bars!(p4, 1:length(active_regions), series_vals,
              [s[2] for s in ref_styles], [s[3] for s in ref_styles];
              annots=series_annots, annot_fontsize=6)

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1260, 880), margin=6Plots.mm,
           plot_title="E1 Study 2: Shifting Equilibrium & PST Coupling (t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "study2_shifting_equilibrium$(cfg.suffix)"; dpi=cfg.dpi)

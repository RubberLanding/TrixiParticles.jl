# Plot Study B: Spacing-ratio sweep & payoff at fixed D/dx_min (E3, Setting I).
#
# Usage:
#   julia --project=run validation/vortex_street_2d_refinement/plot_spacing_ratio.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_spacing_ratio.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_spacing_ratio$(cfg.suffix).json"),
                            hint)
resolution = Int(summary["resolution"])
rows = summary["rows"]

_f(x) = isnothing(x) ? NaN : Float64(x)

ratios = [Int(r["ratio"]) for r in rows]
cd_err = [abs(_f(r["cd_err_pct"])) for r in rows]
cl_err = [abs(_f(r["cl_err_pct"])) for r in rows]
st_err = [abs(_f(r["st_err_pct"])) for r in rows]
n_mean = [_f(r["n_particles_mean"]) / 1e3 for r in rows]
s_sim = [_f(r["wall_s_per_sim_s"]) for r in rows]

x_pos = 1:length(ratios)
x_lbl = ["r=$r" * (r == 1 ? "\n(uni)" : "") for r in ratios]

p1 = plot(; title="(a) Force & Strouhal error vs. d/200 ref",
          titlelocation=:left, xlabel="spacing ratio r", ylabel="|relative error| [%]",
          xticks=(x_pos, x_lbl), ylims=(0, Inf), legend=:topleft)
plot!(p1, x_pos, cd_err; color=COL_BLUE, marker=:circle, label="|Cd err|")
plot!(p1, x_pos, cl_err; color=COL_VERMILLION, marker=:square, label="|Cl_amp err|")
plot!(p1, x_pos, st_err; color=COL_GREEN, marker=:diamond, label="|St err|")

p2 = plot(; title="(b) Active particle count",
          titlelocation=:left, xlabel="spacing ratio r", ylabel="mean fluid particles [k]",
          xticks=(x_pos, x_lbl), ylims=(0, maximum(n_mean) * 1.2), legend=false)
bar!(p2, x_pos, n_mean; color=COL_SKY, linecolor=COL_BLUE, fillalpha=0.88, bar_width=0.55)
for (x, n, r) in zip(x_pos, n_mean, rows)
    annotate!(p2, x, n, text(@sprintf("%.1fk\n(%.1fx)", n, r["n_reduction"]), 7, :bottom, COL_BLACK))
end

p3 = plot(; title="(c) Wall-clock cost per simulated second",
          titlelocation=:left, xlabel="spacing ratio r", ylabel="wall time / sim s [s]",
          xticks=(x_pos, x_lbl), ylims=(0, maximum(s_sim) * 1.22), legend=false)
bar!(p3, x_pos, s_sim; color=COL_ORANGE, linecolor=COL_VERMILLION, fillalpha=0.88, bar_width=0.55)
for (x, s, r) in zip(x_pos, s_sim, rows)
    annotate!(p3, x, s, text(@sprintf("%.1fs\n(%.2fx)", s, r["speedup"]), 7, :bottom, COL_BLACK))
end

plt = plot(p1, p2, p3; layout=(1, 3), size=(1350, 440),
           plot_title="E3 Study B: Spacing Ratio & Payoff at D/dx_min = $resolution")
save_figure(plt, cfg.out_dir, "e3_spacing_ratio$(cfg.suffix)"; dpi=cfg.dpi)

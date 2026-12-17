# Plot Study C: Refinement criteria comparison (Spatial only vs. Spatial + Vorticity).
#
# Usage:
#   julia --project=run validation/vortex_street_2d_refinement/plot_criteria.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_criteria.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_criteria$(cfg.suffix).json"),
                            hint)
resolution = Int(summary["resolution"])
ratios = Int.(summary["ratios"])
t_end = Float64(summary["t_end"])
t_window_start = Float64(summary["t_window_start"])
rows = summary["rows"]

_f(x) = isnothing(x) ? NaN : Float64(x)

labels = [r["label"] for r in rows]
x_pos = 1:length(rows)

cd_err = [abs(_f(r["cd_err_pct"])) for r in rows]
cl_err = [abs(_f(r["cl_err_pct"])) for r in rows]
st_err = [abs(_f(r["st_err_pct"])) for r in rows]

p1 = plot(; title="(a) Accuracy vs. d/200 ref", titlelocation=:left,
          ylabel="|relative error| [%]", xticks=(x_pos, labels),
          ylims=(0, max(1.0, maximum(filter(!isnan, vcat(cd_err, cl_err, st_err)); init=1.0)) * 1.25),
          legend=:topright)
grouped_bars!(p1, x_pos, [cd_err, cl_err, st_err],
              ["|Cd err|", "|Cl_amp err|", "|St err|"],
              [COL_BLUE, COL_VERMILLION, COL_GREEN])

n_mean = [_f(r["n_particles_mean"]) / 1e3 for r in rows]
s_sim = [_f(r["wall_s_per_sim_s"]) for r in rows]
cols_bar = [r["criteria"] == "uniform" ? COL_BLUE :
            (r["criteria"] == "vorticity" ? COL_VERMILLION : COL_SKY) for r in rows]

p2 = plot(; title="(b) Mean particle count [k] & wall time [s/sim-s]",
          titlelocation=:left, ylabel="mean particles [k]",
          xticks=(x_pos, labels), ylims=(0, maximum(n_mean) * 1.25), legend=false)
bar!(p2, x_pos, n_mean; color=cols_bar, fillalpha=0.88, bar_width=0.55)
for (x, n, s) in zip(x_pos, n_mean, s_sim)
    annotate!(p2, x, n, text(@sprintf("%.1fk\n(%.1fs/s)", n, s), 7, :bottom, COL_BLACK))
end

# (c) Wake v_y(t) comparison at first ratio
r0 = ratios[1]
u_run = load_json_or_hint(joinpath(cfg.in_dir,
                                   "studyC_uniform_D$(resolution)$(cfg.suffix).json"), hint)
v_run = load_json_or_hint(joinpath(cfg.in_dir,
                                   "studyC_refined_D$(resolution)_r$(r0)_vorticity$(cfg.suffix).json"),
                          hint)
s_run = load_json_or_hint(joinpath(cfg.in_dir,
                                   "studyC_refined_D$(resolution)_r$(r0)_spatial$(cfg.suffix).json"),
                          hint)

p3 = plot(; title="(c) Wake centerline v_y(t) at r = $r0",
          titlelocation=:left, xlabel="t", ylabel="v_y at (7D, 10D)", legend=:best)
plot!(p3, [r["t"] for r in u_run["time_series"]], [r["wake_vy"] for r in u_run["time_series"]];
      color=COL_BLUE, linestyle=:dash, label="uniform D$resolution")
plot!(p3, [r["t"] for r in v_run["time_series"]], [r["wake_vy"] for r in v_run["time_series"]];
      color=COL_VERMILLION, label="spatial + vorticity")
plot!(p3, [r["t"] for r in s_run["time_series"]], [r["wake_vy"] for r in s_run["time_series"]];
      color=COL_SKY, label="spatial only")
xlims!(p3, (t_window_start, t_end))

plt = plot(p1, p2, p3; layout=(1, 3), size=(1350, 440),
           plot_title="E3 Study C: Refinement Criteria Comparison (D/dx_min = $resolution)")
save_figure(plt, cfg.out_dir, "e3_criteria$(cfg.suffix)"; dpi=cfg.dpi)

# Plot Study A: Uniform vs. refined convergence of 2D Vortex Street (E3, Setting I).
#
# Usage:
#   julia --project=run validation/vortex_street_2d_refinement/plot_convergence.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_convergence.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_convergence$(cfg.suffix).json"),
                            hint)
ratio = Int(summary["ratio"])
levels = Int.(summary["levels"])
uniform_levels = Int.(summary["uniform_levels"])
t_end = Float64(summary["t_end"])
t_window_start = Float64(summary["t_window_start"])

u_runs = Dict(res => load_json_or_hint(joinpath(cfg.in_dir,
                                                "studyA_uniform_D$(res)$(cfg.suffix).json"),
                                       hint) for res in uniform_levels)
r_runs = Dict(res => load_json_or_hint(joinpath(cfg.in_dir,
                                                "studyA_refined_D$(res)_r$(ratio)$(cfg.suffix).json"),
                                       hint) for res in levels)

refs = load_reference_metrics(cfg.in_dir; t_start=10.0, t_end=20.0)
ref200 = get(refs, "d200", nothing)
ref100 = get(refs, "d100", nothing)

_f(x) = isnothing(x) ? NaN : Float64(x)

# (a)-(c) Cd, Cl_amp, St vs D/dx_min
u_cd = [_f(u_runs[res]["summary"]["cd_mean"]) for res in uniform_levels]
r_cd = [_f(r_runs[res]["summary"]["cd_mean"]) for res in levels]
u_cl = [_f(u_runs[res]["summary"]["cl_amp"]) for res in uniform_levels]
r_cl = [_f(r_runs[res]["summary"]["cl_amp"]) for res in levels]
u_st = [_f(u_runs[res]["summary"]["strouhal"]) for res in uniform_levels]
r_st = [_f(r_runs[res]["summary"]["strouhal"]) for res in levels]

function _metric_panel(title, ylabel, u_x, u_y, r_x, r_y, ref_key)
    p = plot(; title, titlelocation=:left, xlabel="D / dx_min", ylabel,
             xticks=(sort(unique(vcat(u_x, r_x))), string.(sort(unique(vcat(u_x, r_x))))),
             legend=:best)
    if !isnothing(ref200)
        hline!(p, [ref200[ref_key]]; color=COL_GREEN, linestyle=:dash, linewidth=1.4,
               label="ref d/200")
    end
    if !isnothing(ref100)
        hline!(p, [ref100[ref_key]]; color=COL_PURPLE, linestyle=:dot, linewidth=1.4,
               label="ref d/100")
    end
    plot!(p, u_x, u_y; color=COL_BLUE, marker=:circle, label="uniform")
    plot!(p, r_x, r_y; color=COL_VERMILLION, marker=:square, label="refined (r=$ratio)")
    return p
end

p1 = _metric_panel("(a) Mean drag coefficient Cd", "Cd",
                   uniform_levels, u_cd, levels, r_cd, "cd_mean")
p2 = _metric_panel("(b) Lift amplitude Cl_amp", "Cl_amp",
                   uniform_levels, u_cl, levels, r_cl, "cl_amp")
p3 = _metric_panel("(c) Strouhal number St", "St",
                   uniform_levels, u_st, levels, r_st, "strouhal")

# (d) Cd(t) & Cl(t) at finest refined level vs uniform & reference
res_top = maximum(levels)
ts_r = r_runs[res_top]["time_series"]
ts_u = u_runs[res_top]["time_series"]
p4 = plot(; title="(d) Lift Cl(t) at D/dx_min = $res_top",
          titlelocation=:left, xlabel="t", ylabel="Cl", legend=:best)
if !isnothing(ref200) && !cfg.quick
    plot!(p4, ref200["t"], ref200["cl"]; color=COL_GREEN, linewidth=1.2, alpha=0.65,
          label="ref d/200")
end
plot!(p4, [r["t"] for r in ts_u], [r["cl"] for r in ts_u];
      color=COL_BLUE, linestyle=:dash, linewidth=1.4, label="uniform D$res_top")
plot!(p4, [r["t"] for r in ts_r], [r["cl"] for r in ts_r];
      color=COL_VERMILLION, linewidth=1.6, label="refined D$res_top (r=$ratio)")
xlims!(p4, (t_window_start, t_end))

plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1150, 820),
           plot_title="E3 Study A: Convergence (Setting I, ratio = $ratio)")
save_figure(plt, cfg.out_dir, "e3_convergence$(cfg.suffix)"; dpi=cfg.dpi)

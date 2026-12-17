# Plot Study 1: Viscosity with unequal masses in the refined Taylor-Green vortex (E1).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_viscosity_unequal_masses.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_viscosity_unequal_masses.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir,
                                     "summary_viscosity_unequal_masses$(cfg.suffix).json"),
                            hint)
n = summary["n"]
t_end = summary["t_end"]

visc_styles = [("adami_eps1e-6", "Adami (eps=1e-6)", COL_PURPLE),
               ("morris_eps1e-6", "Morris (eps=1e-6)", COL_VERMILLION),
               ("morris_eps1e-2", "Morris (eps=1e-2)", COL_GREEN)]

runs = Dict{Tuple{String, String}, Any}()
for row in summary["rows"]
    mode = row["mode"]
    visc = row["viscosity"]
    tag = mode == "refined" ? "refined_n$(n)_$(2 * n)" : "uniform_n$(n)"
    runs[(mode, visc)] = load_json_or_hint(joinpath(cfg.in_dir,
                                                    "study1_$(tag)_$(visc)$(cfg.suffix).json"),
                                           hint)
end

# (a) Velocity L2 error over time
# The 2D Taylor-Green vortex has a known analytical solution `v_exact(x, t)`.
# Plots the volume-weighted relative L2 velocity error between the simulation and the
# analytical solution, `sqrt(sum(V * ||v - v_exact||^2) / sum(V * ||v_exact||^2))` [%],
# over the full domain (solid) and inside the refined box (dashed).
p1 = plot(; title="(a) Velocity L2 (solid: global, dashed: box)", titlelocation=:left,
          xlabel="t", ylabel="velocity L2 error [%]", ylims=(0, Inf), legend=:best)

ts_u = runs[("uniform", "morris_eps1e-6")]["time_series"]
t_u = [r["t"] for r in ts_u]
plot!(p1, t_u, [100 * r["v_l2"] for r in ts_u]; color=COL_BLUE,
      label="uniform Morris (eps=1e-6)")
plot!(p1, t_u, [100 * r["v_l2_box"] for r in ts_u]; color=COL_BLUE, linestyle=:dash,
      linewidth=1.2, label="")

ts_ua = runs[("uniform", "adami_eps1e-6")]["time_series"]
t_ua = [r["t"] for r in ts_ua]
plot!(p1, t_ua, [100 * r["v_l2"] for r in ts_ua]; color=COL_SKY, linestyle=:dot,
      linewidth=2.0, label="uniform Adami (eps=1e-6)")
plot!(p1, t_ua, [100 * r["v_l2_box"] for r in ts_ua]; color=COL_SKY, linestyle=:dash,
      linewidth=1.1, label="")

for (visc, label, col) in visc_styles
    ts = runs[("refined", visc)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p1, t, [100 * r["v_l2"] for r in ts]; color=col, label="refined $label")
    plot!(p1, t, [100 * r["v_l2_box"] for r in ts]; color=col, linestyle=:dash,
          linewidth=1.2, label="")
end

# (b) Kinetic energy error over time
# Plots the relative kinetic energy error `(E_kin - E_exact) / E_exact` [%] over time,
# comparing the simulated total kinetic energy `sum(0.5 * m * ||v||^2)` against the
# analytical decaying kinetic energy `E_exact(t)` (negative = excess dissipation /
# over-damping, positive = under-dissipation).
p2 = plot(; title="(b) Kinetic energy error over time", titlelocation=:left,
          xlabel="t", ylabel="kinetic energy error [%]", legend=:best)
plot!(p2, [0.0, t_end], [0.0, 0.0]; color=COL_GRAY, linewidth=0.8, label="")
plot!(p2, t_u, [100 * r["kinetic_energy_error"] for r in ts_u]; color=COL_BLUE,
      label="uniform Morris (eps=1e-6)")
plot!(p2, t_ua, [100 * r["kinetic_energy_error"] for r in ts_ua]; color=COL_SKY,
      linestyle=:dot, linewidth=2.0, label="uniform Adami (eps=1e-6)")
for (visc, label, col) in visc_styles
    ts = runs[("refined", visc)]["time_series"]
    t = [r["t"] for r in ts]
    plot!(p2, t, [100 * r["kinetic_energy_error"] for r in ts]; color=col,
          label="refined $label")
end

# (c) Static viscous acceleration L2 error
# Evaluates TrixiParticles' discrete viscous operator (`add_dv_viscosity`) directly on
# the exact analytical velocity field at the simulated particle positions (isolating
# spatial operator error from time-integration error). Plots the mass-weighted relative
# L2 error between the discrete viscous acceleration `a_visc` and the exact analytical
# viscous acceleration `nu * laplacian(v_exact) = b * v_exact`, with bar annotations for
# the normalized viscous power ratio `P = P_visc / (2 |b| E_exact)` (exact = -1.0) and
# dissipation-weighted RMS pair mass contrast `dm`.
# Takeaway: on uniform particles all three match (~0.150, P ≈ -0.99), whereas on refined
# unequal-mass particles (dm ≈ 25-28%) Morris improves with resolution while Adami's
# error jumps ~3x and over-dissipates (P < -1) — proving the issue is an unequal-mass
# inconsistency in Adami's viscous operator itself, not a time-stepping/shifting artifact.
# Why: comparing the pairwise viscous terms (with `K_ab = (r_ab · ∇W_ab) / (r_ab^2 + eps h^2) * v_ab`):
#   Morris: `dv_a = sum_b [ m_b (mu_a + mu_b) / (rho_a rho_b) ] * K_ab`
#   Adami:  `dv_a = sum_b [ (V_a^2 + V_b^2) / m_a * 2 mu_a mu_b / (mu_a + mu_b) ] * K_ab`
# For constant `rho` and `mu`, Morris reduces to `(2 mu / rho) * sum_b V_b * K_ab` (consistent
# SPH volume quadrature even when `m_a != m_b`), whereas Adami reduces to
# `(2 mu / rho) * sum_b [(V_a^2 + V_b^2) / (2 V_a)] * K_ab`. Since
# `(V_a^2 + V_b^2) / (2 V_a) = V_b + (V_a - V_b)^2 / (2 V_a) > V_b` whenever `V_a != V_b`,
# Adami systematically inflates viscous forces across unequal-mass pairs, driving both the
# ~3x static operator error and excess dissipation (`P < -1`).
visc_keys = [k for (k, _, _) in visc_styles]
uni_err = [runs[("uniform", k)]["static_viscosity"][end]["accel_l2_error"]
           for k in visc_keys]
ref_err = [runs[("refined", k)]["static_viscosity"][end]["accel_l2_error"]
           for k in visc_keys]
uni_ann = [@sprintf("%.3f\nP=%+.3f",
                    runs[("uniform", k)]["static_viscosity"][end]["accel_l2_error"],
                    runs[("uniform", k)]["static_viscosity"][end]["power_ratio"])
           for k in visc_keys]
ref_ann = [@sprintf("%.3f\nP=%+.3f\ndm=%.0f%%",
                    runs[("refined", k)]["static_viscosity"][end]["accel_l2_error"],
                    runs[("refined", k)]["static_viscosity"][end]["power_ratio"],
                    runs[("refined", k)]["static_viscosity"][end]["rms_mass_contrast_pct"])
           for k in visc_keys]

ymax = max(maximum(uni_err), maximum(ref_err))
p3 = plot(; title="(c) Static viscous operator (exact v)", titlelocation=:left,
          ylabel="static viscous accel. L2 error",
          xticks=(1:3, ["Adami\n(1e-6)", "Morris\n(1e-6)", "Morris\n(1e-2)"]),
          ylims=(0, ymax * 1.35), legend=:topright)
grouped_bars!(p3, 1:3, [uni_err, ref_err], ["uniform", "refined"],
              [COL_BLUE, COL_VERMILLION]; annots=[uni_ann, ref_ann], annot_fontsize=6)

plt = plot(p1, p2, p3; layout=(1, 3), size=(1550, 480), margin=6Plots.mm,
           plot_title="E1 Study 1: Viscosity with Unequal Masses (n = $n, t_end = $t_end)",
           plot_titlefontsize=11)
save_figure(plt, cfg.out_dir, "study1_viscosity_unequal_masses$(cfg.suffix)"; dpi=cfg.dpi)

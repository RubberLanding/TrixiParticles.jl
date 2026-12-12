# Study 2: Shifting equilibrium and PST coupling in Poiseuille flow (E2).
#
# Compares across both `:box` and `:walls` configurations:
# - uniform baseline
# - eq15_default_pst: Eq. 15 refinement shift + default Sun2019 PST (with momentum term)
# - psteq_default_pst: pst_equilibrium=true refinement shift + default Sun2019 PST
# - setting_I: Eq. 15 refinement shift + Haftu-weighted Sun PST, momentum term off
# - setting_F: Eq. 15 refinement shift + full Eq. 15 PST, momentum term off
#
# Tracks per-region density RMS, intermediate mass fraction, oscillation amplitude,
# pressure-gradient error, and streamwise flux error.
#
# Usage:
#   julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_shifting_equilibrium.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_poiseuille_flow_2d_refinement.jl")

max_spacing = QUICK ? 0.02 : 0.01
fluid_density = 1000.0
t_end = QUICK ? 0.5 : 3.0
t_window_start = QUICK ? 0.25 : 2.0
suffix = QUICK ? "_quick" : ""

shifting_variants = [("eq15_default_pst",
                      ShiftingHaftu(; theta=0.5, max_iterations=100, pst_equilibrium=false),
                      ParticleShiftingTechnique()),
                     ("psteq_default_pst",
                      ShiftingHaftu(; theta=0.5, max_iterations=100, pst_equilibrium=true),
                      ParticleShiftingTechnique()),
                     ("setting_I",
                      ShiftingHaftu(; theta=0.5, max_iterations=100, pst_equilibrium=false),
                      ParticleShiftingTechnique(; haftu_density=fluid_density,
                                                haftu_tensile_term=false,
                                                momentum_equation_term=nothing)),
                     ("setting_F",
                      ShiftingHaftu(; theta=0.5, max_iterations=100, pst_equilibrium=false),
                      ParticleShiftingTechnique(; haftu_density=fluid_density,
                                                haftu_tensile_term=true,
                                                momentum_equation_term=nothing))]

u_name = "study2_uniform_dx$(max_spacing)$(suffix)"
u_res = trixi_include(@__MODULE__, BASE_VALIDATION;
                      replace_assignments_recursive=false,
                      case=:uniform, max_spacing, fluid_density,
                      t_end, t_window_start,
                      compute_region_density=true,
                      run_name=u_name, force_rerun=FORCE)

results = Dict{String, Any}[Dict("case" => "uniform", "variant" => "uniform",
                                 "refined" => false, "run" => u_res)]

for c in (:box, :walls), (label, ref_shift, pst) in shifting_variants
    r_name = "study2_$(c)_max$(max_spacing)_min$(max_spacing / 2)_$(label)$(suffix)"
    r_res = trixi_include(@__MODULE__, BASE_VALIDATION;
                          replace_assignments_recursive=false,
                          case=c, max_spacing, fluid_density,
                          t_end, t_window_start,
                          refinement_shifting=ref_shift,
                          particle_shifting_technique=pst,
                          compute_region_density=true,
                          run_name=r_name, force_rerun=FORCE)
    push!(results, Dict("case" => string(c), "variant" => label,
                        "refined" => true, "run" => r_res))
end

println("\n=== E2 Study 2: Shifting Equilibrium & PST Coupling (max_dx = $max_spacing, t_end = $t_end) ===")
@printf("%-7s %-18s | %7s %7s %7s %7s %7s | %7s %7s %7s %7s\n",
        "Case", "Variant", "v_l2(%)", "net(pp)", "osc(%)", "dpdx%", "fx75%",
        "rho_c%", "rho_g%", "rho_f%", "int_m%")
println("-"^108)

summary_rows = Dict{String, Any}[]
fmt_pct(val) = isnothing(val) ? "    n/a" : @sprintf("%7.3f", 100 * val)

u_v_l2 = u_res["summary"]["v_l2"]
for entry in results
    s = entry["run"]["summary"]
    net_pp = entry["refined"] ? 100 * (s["v_l2"] - u_v_l2) : 0.0
    rc = get(s, "density_rms_coarse", nothing)
    rg = get(s, "density_rms_graded", nothing)
    rf = get(s, "density_rms_fine", nothing)
    imf = get(s, "intermediate_mass_fraction", nothing)
    fx75 = get(s, "flux_error_x075", nothing)

    @printf("%-7s %-18s | %7.3f %+7.3f %7.3f %+7.2f %s | %s %s %s %s\n",
            entry["case"], entry["variant"],
            100 * s["v_l2"], net_pp, 100 * s["v_l2_osc_amp"], 100 * s["dpdx_error"],
            isnothing(fx75) ? "    n/a" : @sprintf("%+7.3f", 100 * fx75),
            fmt_pct(rc), fmt_pct(rg), fmt_pct(rf), fmt_pct(imf))

    push!(summary_rows,
          Dict("case" => entry["case"], "variant" => entry["variant"],
               "refined" => entry["refined"],
               "v_l2" => s["v_l2"], "v_l2_box" => s["v_l2_box"],
               "net_v_l2" => entry["refined"] ? s["v_l2"] - u_v_l2 : 0.0,
               "v_l2_osc_amp" => s["v_l2_osc_amp"],
               "dpdx_error" => s["dpdx_error"],
               "flux_error_x075" => fx75,
               "density_rms_coarse" => rc,
               "density_rms_graded" => rg,
               "density_rms_fine" => rf,
               "intermediate_mass_fraction" => imf))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_shifting_equilibrium$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "shifting_equilibrium", "quick" => QUICK,
                        "max_spacing" => max_spacing, "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

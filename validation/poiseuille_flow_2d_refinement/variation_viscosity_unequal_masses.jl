# Study 1: Viscosity with unequal masses in the refined Poiseuille box (E2).
#
# Compares `ViscosityAdami` vs. `ViscosityMorris` (with `epsilon=1e-6` and `0.01`)
# on both uniform and refined `:box` (ratio 2) arrangements, including static viscous
# acceleration error and force noise (`accel_std_G`) evaluated via TrixiParticles' own
# `add_dv_viscosity` dispatch on the exact Poiseuille velocity field.
#
# Usage:
#   julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_viscosity_unequal_masses.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_poiseuille_flow_2d_refinement.jl")

max_spacing = QUICK ? 0.02 : 0.01
t_end = QUICK ? 0.5 : 3.0
t_window_start = QUICK ? 0.25 : 2.0
static_viscosity_times = (t_end,)
nu = 0.004
suffix = QUICK ? "_quick" : ""

variants = [("adami_eps1e-6", ViscosityAdami(; nu, epsilon=1e-6)),
            ("morris_eps1e-6", ViscosityMorris(; nu, epsilon=1e-6)),
            ("morris_eps1e-2", ViscosityMorris(; nu, epsilon=0.01))]

results = Dict{String, Any}[]

for c in (:uniform, :box), (label, viscosity) in variants
    mode = c == :uniform ? "uniform_dx$(max_spacing)" :
           "box_max$(max_spacing)_min$(max_spacing / 2)"
    run_name = "study1_$(mode)_$(label)$(suffix)"
    res = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        case=c, max_spacing, viscosity,
                        t_end, t_window_start,
                        compute_static_viscosity=true,
                        static_viscosity_times,
                        run_name, force_rerun=FORCE)
    push!(results, Dict("label" => label, "case" => string(c), "run" => res))
end

println("\n=== E2 Study 1: Viscosity with Unequal Masses (max_dx = $max_spacing, t_end = $t_end) ===")
@printf("%-8s %-15s | %7s %7s %8s | %9s %8s %9s %8s\n",
        "Case", "Viscosity", "v_l2(%)", "box(%)", "dpdx(%)",
        "a_ratio", "std/G", "a_visc_L2", "dm(%)")
println("-"^95)

summary_rows = Dict{String, Any}[]
for entry in results
    r = entry["run"]
    s = r["summary"]
    sv_list = r["static_viscosity"]
    sv = isempty(sv_list) ? Dict() : sv_list[end]
    ar = get(sv, "mean_accel_ratio", NaN)
    sg = get(sv, "accel_std_G", NaN)
    ae = get(sv, "accel_l2_error", NaN)
    mc = get(sv, "rms_mass_contrast_pct", NaN)
    @printf("%-8s %-15s | %7.3f %7.3f %+8.2f | %9.4f %8.3f %9.3f %8.1f\n",
            entry["case"], entry["label"],
            100 * s["v_l2"], 100 * s["v_l2_box"], 100 * s["dpdx_error"],
            ar, sg, ae, mc)
    push!(summary_rows,
          Dict("case" => entry["case"], "viscosity" => entry["label"],
               "max_spacing" => max_spacing,
               "v_l2" => s["v_l2"], "v_l2_box" => s["v_l2_box"],
               "dpdx_error" => s["dpdx_error"],
               "static_viscosity" => sv_list))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_viscosity_unequal_masses$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "viscosity_unequal_masses", "quick" => QUICK,
                        "max_spacing" => max_spacing, "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

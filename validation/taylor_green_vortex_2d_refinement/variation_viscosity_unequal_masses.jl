# Study 1: Viscosity with unequal masses in the refined Taylor-Green vortex (E1).
#
# Compares `ViscosityAdami` vs. `ViscosityMorris` (with `epsilon=1e-6` and `0.01`)
# on both uniform and refined (ratio 2) arrangements, including static viscous power
# and acceleration L2 error evaluated via TrixiParticles' own `add_dv_viscosity` dispatch.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_viscosity_unequal_masses.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

n = QUICK ? 20 : 40
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.25 : 1.0
static_viscosity_times = (0.0, 0.05)
nu = 0.01
suffix = QUICK ? "_quick" : ""

variants = [("adami_eps1e-6", ViscosityAdami(; nu, epsilon=1e-6)),
            ("morris_eps1e-6", ViscosityMorris(; nu, epsilon=1e-6)),
            ("morris_eps1e-2", ViscosityMorris(; nu, epsilon=0.01))]

results = Dict{String, Any}[]

for refined in (false, true), (label, viscosity) in variants
    mode = refined ? "refined_n$(n)_$(2n)" : "uniform_n$(n)"
    run_name = "study1_$(mode)_$(label)$(suffix)"
    res = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        n, refined, viscosity, t_relax, t_end,
                        compute_static_viscosity=true,
                        static_viscosity_times,
                        run_name, force_rerun=FORCE)
    push!(results, Dict("label" => label, "refined" => refined, "run" => res))
end

println("\n=== Study 1: Viscosity with Unequal Masses (n = $n, t_end = $t_end) ===")
@printf("%-8s %-15s | %8s %8s %8s | %10s %11s %9s\n",
        "Mode", "Viscosity", "v_l2(%)", "box(%)", "dKE(%)",
        "P/(2|b|E)", "a_visc_L2", "dm_rms(%)")
println("-"^92)

summary_rows = Dict{String, Any}[]
for entry in results
    r = entry["run"]
    s = r["summary"]
    sv_list = r["static_viscosity"]
    # Report static diagnostic at t = 0.05 (or last available static time)
    sv = isempty(sv_list) ? Dict() : sv_list[end]
    mode = entry["refined"] ? "refined" : "uniform"
    pr = get(sv, "power_ratio", NaN)
    ae = get(sv, "accel_l2_error", NaN)
    mc = get(sv, "rms_mass_contrast_pct", NaN)
    @printf("%-8s %-15s | %8.3f %8.3f %+8.2f | %+10.4f %11.3f %9.1f\n",
            mode, entry["label"],
            100 * s["v_l2"], 100 * s["v_l2_box"], 100 * s["kinetic_energy_error"],
            pr, ae, mc)
    push!(summary_rows,
          Dict("mode" => mode, "viscosity" => entry["label"], "n" => n,
               "v_l2" => s["v_l2"], "v_l2_box" => s["v_l2_box"],
               "kinetic_energy_error" => s["kinetic_energy_error"],
               "static_viscosity" => sv_list))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_viscosity_unequal_masses$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "viscosity_unequal_masses", "quick" => QUICK,
                        "n" => n, "t_end" => t_end, "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

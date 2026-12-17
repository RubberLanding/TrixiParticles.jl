# Diagnostic Study: EDAC `average_pressure_reduction` check in the Taylor-Green vortex (E1).
#
# Compares `average_pressure_reduction = true` (default with shifting) vs. `false`
# on both `uniform` (`refined=false`) and `refined` (`resolution_ratio=2`) runs under
# Setting I to verify whether EDAC's non-antisymmetric neighbor-average pressure
# subtraction causes the remaining mean-velocity drift.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_edac_avg_pressure.jl [--quick] [--force]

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
suffix = QUICK ? "_quick" : ""

results = Dict{String, Any}[]

for refined in (false, true), avg_p in (true, false)
    mode = refined ? "refined_n$(n)_$(2n)" : "uniform_n$(n)"
    avg_tag = avg_p ? "avgp_on" : "avgp_off"
    run_name = "edac_avgp_$(mode)_$(avg_tag)$(suffix)"
    res = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        n, refined, average_pressure_reduction=avg_p,
                        t_relax, t_end,
                        run_name, force_rerun=FORCE)
    push!(results,
          Dict("refined" => refined, "mode" => refined ? "refined" : "uniform",
               "average_pressure_reduction" => avg_p, "avg_tag" => avg_tag,
               "run" => res))
end

println("\n=== EDAC average_pressure_reduction Check (n = $n, t_end = $t_end) ===")
@printf("%-8s %-9s | %11s %11s | %7s %7s %7s %7s %7s\n",
        "Mode", "avg_p_red", "drift_end%", "drift_max%",
        "v_l2%", "box%", "p_l2%", "dKE%", "rate%/t")
println("-"^95)

summary_rows = Dict{String, Any}[]
for entry in results
    r = entry["run"]
    s = r["summary"]
    ts = r["time_series"]
    drift_end = s["mean_velocity_drift"]
    drift_max = maximum(row["mean_velocity_drift"] for row in ts)

    @printf("%-8s %-9s | %11.2e %11.2e | %7.3f %7.3f %7.2f %+7.2f %+7.2f\n",
            entry["mode"], string(entry["average_pressure_reduction"]),
            100 * drift_end, 100 * drift_max,
            100 * s["v_l2"], 100 * s["v_l2_box"], 100 * s["p_l2"],
            100 * s["kinetic_energy_error"], 100 * s["growth_rate"])

    push!(summary_rows,
          Dict("mode" => entry["mode"],
               "refined" => entry["refined"],
               "average_pressure_reduction" => entry["average_pressure_reduction"],
               "avg_tag" => entry["avg_tag"],
               "n" => n,
               "mean_velocity_drift_end" => drift_end,
               "mean_velocity_drift_max" => drift_max,
               "v_l2" => s["v_l2"],
               "v_l2_box" => s["v_l2_box"],
               "p_l2" => s["p_l2"],
               "p_l2_box" => s["p_l2_box"],
               "kinetic_energy_error" => s["kinetic_energy_error"],
               "growth_rate" => s["growth_rate"]))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_edac_avg_pressure$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "edac_avg_pressure", "quick" => QUICK,
                        "n" => n, "t_end" => t_end, "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

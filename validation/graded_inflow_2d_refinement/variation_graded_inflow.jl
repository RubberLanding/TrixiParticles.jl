# Single-IC Vertically Graded Inflow–Fluid–Outflow Variation (F1 / Setting I, r=2).
#
# Runs resolution ratio 2 (0.02 -> 0.01) with smooth vertical grading in a single
# `InitialCondition` + single `OpenBoundarySystem`, comparing refinement ON
# (SolutionRefinementCriterion) vs. OFF.
#
# Usage:
#   julia --project=run -t 4 validation/graded_inflow_2d_refinement/variation_graded_inflow.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_graded_inflow_2d_refinement.jl")

t_end = QUICK ? 0.3 : 3.0
t_window_start = QUICK ? 0.15 : 2.0
suffix = QUICK ? "_quick" : ""

specs = [
    (name="graded_r2_ref", ratio=2, max_dx=0.02, refined=true),
    (name="graded_r2_noref", ratio=2, max_dx=0.02, refined=false)
]

summary_rows = Dict{String, Any}[]
for sp in specs
    run_name = "$(sp.name)$(suffix)"
    res = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        case_name=sp.name,
                        resolution_ratio=sp.ratio,
                        max_spacing=sp.max_dx,
                        refined=sp.refined,
                        t_end,
                        t_window_start,
                        run_name,
                        force_rerun=FORCE)
    push!(summary_rows,
          Dict("case_name" => sp.name,
               "run_name" => run_name,
               "resolution_ratio" => sp.ratio,
               "max_spacing" => sp.max_dx,
               "refined" => sp.refined,
               "summary" => res["summary"]))
end

println("\n=== Single-IC Vertically Graded Inflow–Fluid–Outflow (t_end = $t_end) ===")
@printf("%-16s %5s %7s | %-9s %5s | %7s %8s | %5s %6s %6s %13s | %11s %6s\n",
        "Case", "Ratio", "Refined", "Status", "t_end", "v_l2%", "dpdx%",
        "wall", "depth", "h_rat", "mass_min..max", "n_t0->end", "steps")
println("-"^118)

for row in summary_rows
    s = row["summary"]
    vl2 = isnothing(s["v_l2"]) ? "    n/a" : @sprintf("%6.3f%%", 100 * s["v_l2"])
    dp = isnothing(s["dpdx_error"]) ? "     n/a" :
         @sprintf("%+7.2f%%", 100 * s["dpdx_error"])
    nw = isnothing(s["n_wall_max"]) ? "--" : string(s["n_wall_max"])
    dep = isnothing(s["wall_depth_max"]) ? "   --" : @sprintf("%5.2f", s["wall_depth_max"])
    hr = isnothing(s["h_max_ratio"]) ? "   --" : @sprintf("%5.2f", s["h_max_ratio"])
    mr = (isnothing(s["mass_ratio_min"]) || isnothing(s["mass_ratio_max"])) ?
         "          n/a" : @sprintf("%.3f..%.3f", s["mass_ratio_min"], s["mass_ratio_max"])
    n_str = (isnothing(s["n_particles_t0"]) || isnothing(s["n_particles_end"])) ?
            "        n/a" : @sprintf("%5d->%-4d", s["n_particles_t0"], s["n_particles_end"])
    st_str = isnothing(s["n_steps"]) ? "    --" : @sprintf("%6d", s["n_steps"])

    @printf("%-16s %5d %7s | %-9s %5.2f | %7s %8s | %5s %6s %6s %13s | %11s %6s\n",
            row["case_name"], row["resolution_ratio"], string(row["refined"]),
            s["status"], s["t_end"], vl2, dp, nw, dep, hr, mr, n_str, st_str)
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_graded_inflow$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io,
               Dict("study" => "graded_inflow",
                    "quick" => QUICK,
                    "t_end" => t_end,
                    "t_window_start" => t_window_start,
                    "rows" => summary_rows),
               2)
end
println("Summary written to: $summary_path")

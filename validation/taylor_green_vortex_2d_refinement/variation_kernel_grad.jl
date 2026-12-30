# Kernel Derivative Formulation Comparison in the Taylor-Green Vortex (E1, Setting I).
#
# Compares `AverageKernelGrad()` (`(∇W(r, h_i) + ∇W(r, h_j)) / 2`) against
# `AverageSmoothingLengthKernelGrad()` (`∇W(r, h_ij)` with `h_ij = (h_i + h_j) / 2`)
# across spacing ratios r in {2, 4} for accuracy and speed.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_kernel_grad.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

n = QUICK ? 20 : 40
ratios = [2, 4]
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.25 : 1.0
suffix = QUICK ? "_quick" : ""

formulations = [
    ("avg_grad", "(∇W(h_i)+∇W(h_j))/2", AverageKernelGrad()),
    ("avg_h", "∇W(r, h_ij)", AverageSmoothingLengthKernelGrad()),
]

runs = Dict{Tuple{Int, String}, Any}()
for r in ratios, (tag, _, kgrad) in formulations
    rname = "kernel_grad_n$(n)_r$(r)_$(tag)$(suffix)"
    runs[(r, tag)] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                   replace_assignments_recursive=false,
                                   n, resolution_ratio=r, refined=true,
                                   kernel_grad_formulation=kgrad,
                                   t_relax, t_end,
                                   run_name=rname, force_rerun=FORCE)
end

println("\n=== Kernel Gradient Formulation Check (n = $n, t_end = $t_end) ===")
@printf("%-4s %-22s | %7s %7s %7s %7s %7s | %7s %7s %7s | %7s %7s\n",
        "r", "formulation", "v_l2%", "box%", "p_l2%", "p_box%", "dKE%",
        "wall[s]", "rhs[s]", "int[s]", "spd_all", "spd_int")
println("-"^118)

rows = Dict{String, Any}[]
for r in ratios
    base_run = runs[(r, "avg_grad")]
    base_wall = base_run["metadata"]["wall_time_s"]
    base_int = base_run["summary"]["timing_breakdown"]["rhs_interaction_s"]

    for (tag, label, _) in formulations
        run = runs[(r, tag)]
        s = run["summary"]
        tb = s["timing_breakdown"]
        wall_s = run["metadata"]["wall_time_s"]
        rhs_s = tb["rhs_s"]
        int_s = tb["rhs_interaction_s"]
        spd_all = base_wall / wall_s
        spd_int = int_s > 0 ? base_int / int_s : 1.0

        @printf("%-4d %-22s | %7.3f %7.3f %7.2f %7.2f %+7.2f | %7.2f %7.2f %7.2f | %6.2fx %6.2fx\n",
                r, label,
                100 * s["v_l2"], 100 * s["v_l2_box"],
                100 * s["p_l2"], 100 * s["p_l2_box"],
                100 * s["kinetic_energy_error"],
                wall_s, rhs_s, int_s, spd_all, spd_int)

        push!(rows,
              Dict("ratio" => r,
                   "tag" => tag,
                   "label" => label,
                   "n" => n,
                   "v_l2" => s["v_l2"],
                   "v_l2_box" => s["v_l2_box"],
                   "p_l2" => s["p_l2"],
                   "p_l2_box" => s["p_l2_box"],
                   "kinetic_energy_error" => s["kinetic_energy_error"],
                   "wall_time_s" => wall_s,
                   "rhs_s" => rhs_s,
                   "rhs_interaction_s" => int_s,
                   "speedup_wall" => spd_all,
                   "speedup_rhs_interaction" => spd_int,
                   "timing_breakdown" => tb))
    end
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_kernel_grad$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "kernel_grad", "quick" => QUICK,
                        "n" => n, "ratios" => ratios,
                        "t_relax" => t_relax, "t_end" => t_end,
                        "rows" => rows), 2)
end
println("Summary written to: $summary_path")

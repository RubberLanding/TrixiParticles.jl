# Study 3: Child velocity gradient (`split_velocity_gradient`) in the refined TGV (E1).
#
# Compares `split_velocity_gradient = false` (copied parent velocity) vs. `true`
# (linear gradient interpolation `v + (∇v) δ`) under Setting I.
#
# Why: when a parent particle splits, its children are placed at offsets `δ` around the
# parent. Copying the parent's velocity gives each child the wrong velocity for its new
# position, locally flattening the velocity field and losing kinetic energy. Adding
# `(∇v) δ` matches the local velocity gradient while still conserving momentum for
# symmetric splits, aiming to reduce splitting errors and excess energy loss.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_child_velocity_gradient.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

levels = QUICK ? (20,) : (20, 30, 40)
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.25 : 1.0
suffix = QUICK ? "_quick" : ""

results = Dict{Tuple{Int, Bool}, Any}()

for n in levels, grad in (false, true)
    grad_tag = grad ? "grad" : "nograd"
    run_name = "study3_refined_n$(n)_$(2n)_$(grad_tag)$(suffix)"
    res = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        n, refined=true, split_velocity_gradient=grad,
                        t_relax, t_end,
                        run_name, force_rerun=FORCE)
    results[(n, grad)] = res
end

println("\n=== Study 3: Child Velocity Gradient under Setting I (t_end = $t_end) ===")
@printf("%-4s | %8s %8s %8s %7s | %8s %8s %8s %7s | %9s\n",
        "n",
        "nograd%", "box(%)", "rate%/t", "dKE(%)",
        "grad%", "box(%)", "rate%/t", "dKE(%)",
        "delta_L2")
println("-"^98)

summary_rows = Dict{String, Any}[]
for n in levels
    s0 = results[(n, false)]["summary"]
    s1 = results[(n, true)]["summary"]
    rel_pct = 100 * (s1["v_l2"] - s0["v_l2"]) / s0["v_l2"]

    @printf("%-4d | %8.3f %8.3f %+8.2f %+7.2f | %8.3f %8.3f %+8.2f %+7.2f | %+8.1f%%\n",
            n,
            100 * s0["v_l2"], 100 * s0["v_l2_box"], 100 * s0["growth_rate"],
            100 * s0["kinetic_energy_error"],
            100 * s1["v_l2"], 100 * s1["v_l2_box"], 100 * s1["growth_rate"],
            100 * s1["kinetic_energy_error"],
            rel_pct)

    push!(summary_rows,
          Dict("n" => n,
               "nograd" => Dict("v_l2" => s0["v_l2"], "v_l2_box" => s0["v_l2_box"],
                                "growth_rate" => s0["growth_rate"],
                                "kinetic_energy_error" => s0["kinetic_energy_error"]),
               "grad" => Dict("v_l2" => s1["v_l2"], "v_l2_box" => s1["v_l2_box"],
                              "growth_rate" => s1["growth_rate"],
                              "kinetic_energy_error" => s1["kinetic_energy_error"]),
               "relative_v_l2_change_pct" => rel_pct))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_child_velocity_gradient$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "child_velocity_gradient", "quick" => QUICK,
                        "levels" => collect(levels), "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

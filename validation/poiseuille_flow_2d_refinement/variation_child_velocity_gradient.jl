# Study 3: Child velocity gradient (`split_velocity_gradient`) in the refined Poiseuille box (E2).
#
# Compares `split_velocity_gradient = false` (copied parent velocity) vs. `true`
# (linear gradient interpolation `v + (∇v) δ`) under Setting I across box levels,
# alongside uniform coarse runs so net error reduction can be reported.
#
# Usage:
#   julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_child_velocity_gradient.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_poiseuille_flow_2d_refinement.jl")

max_spacings = QUICK ? (0.02,) : (0.02, 0.01, 0.005)
t_end = QUICK ? 0.5 : 3.0
t_window_start = QUICK ? 0.25 : 2.0
suffix = QUICK ? "_quick" : ""

uniform_runs = Dict{Float64, Any}()
results = Dict{Tuple{Float64, Bool}, Any}()

for dx in max_spacings
    u_name = "study3_uniform_dx$(dx)$(suffix)"
    uniform_runs[dx] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                     replace_assignments_recursive=false,
                                     case=:uniform, max_spacing=dx,
                                     t_end, t_window_start,
                                     run_name=u_name, force_rerun=FORCE)

    for grad in (false, true)
        grad_tag = grad ? "grad" : "nograd"
        run_name = "study3_box_max$(dx)_min$(dx / 2)_$(grad_tag)$(suffix)"
        results[(dx, grad)] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                            replace_assignments_recursive=false,
                                            case=:box, max_spacing=dx,
                                            split_velocity_gradient=grad,
                                            t_end, t_window_start,
                                            run_name, force_rerun=FORCE)
    end
end

println("\n=== E2 Study 3: Child Velocity Gradient under Setting I (t_end = $t_end) ===")
@printf("%-7s | %7s | %7s %7s %7s | %7s %7s %7s | %9s\n",
        "max_dx", "uni(%)",
        "nograd%", "box(%)", "net(pp)",
        "grad%", "box(%)", "net(pp)",
        "delta_L2")
println("-"^88)

summary_rows = Dict{String, Any}[]
for dx in max_spacings
    su = uniform_runs[dx]["summary"]
    s0 = results[(dx, false)]["summary"]
    s1 = results[(dx, true)]["summary"]
    net0 = s0["v_l2"] - su["v_l2"]
    net1 = s1["v_l2"] - su["v_l2"]
    rel_pct = 100 * (s1["v_l2"] - s0["v_l2"]) / s0["v_l2"]

    @printf("%-7.4f | %7.3f | %7.3f %7.3f %+7.3f | %7.3f %7.3f %+7.3f | %+8.1f%%\n",
            dx, 100 * su["v_l2"],
            100 * s0["v_l2"], 100 * s0["v_l2_box"], 100 * net0,
            100 * s1["v_l2"], 100 * s1["v_l2_box"], 100 * net1,
            rel_pct)

    push!(summary_rows,
          Dict("max_spacing" => dx,
               "min_spacing" => dx / 2,
               "uniform_v_l2" => su["v_l2"],
               "nograd" => Dict("v_l2" => s0["v_l2"], "v_l2_box" => s0["v_l2_box"],
                                "net_v_l2" => net0, "dpdx_error" => s0["dpdx_error"]),
               "grad" => Dict("v_l2" => s1["v_l2"], "v_l2_box" => s1["v_l2_box"],
                              "net_v_l2" => net1, "dpdx_error" => s1["dpdx_error"]),
               "relative_v_l2_change_pct" => rel_pct))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_child_velocity_gradient$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "child_velocity_gradient", "quick" => QUICK,
                        "max_spacings" => collect(max_spacings), "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

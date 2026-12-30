# Study 4: Uniform vs. refined convergence of the Taylor-Green vortex (E1, Setting I).
#
# Runs uniform `n` and refined `n -> 2n` under full Setting I
# (`conserve_momentum=true`, `split_velocity_gradient=true`, `theta=0.5`, `max_iterations=100`),
# and reports net errors, empirical convergence orders, temporal growth rates, and
# residual mean velocity drift.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_convergence.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

levels = QUICK ? (20, 30) : (20, 30, 40, 80)
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.25 : 1.0
suffix = QUICK ? "_quick" : ""

uniform_runs = Dict{Int, Any}()
refined_runs = Dict{Int, Any}()

for n in levels
    u_name = "study4_uniform_n$(n)$(suffix)"
    uniform_runs[n] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                    replace_assignments_recursive=false,
                                    n, refined=false, t_relax, t_end,
                                    run_name=u_name, force_rerun=FORCE)

    r_name = "study4_refined_n$(n)_$(2n)$(suffix)"
    refined_runs[n] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                    replace_assignments_recursive=false,
                                    n, refined=true, t_relax, t_end,
                                    run_name=r_name, force_rerun=FORCE)
end

_conv_order(e1, e2, n1, n2) = (e1 > 0 && e2 > 0) ? log(e1 / e2) / log(n2 / n1) : NaN

println("\n=== Study 4: Uniform vs. Refined Convergence (Setting I, t_end = $t_end) ===")
@printf("%-7s | %7s %7s %5s | %7s %7s %5s | %7s %7s | %7s %7s | %7s\n",
        "n->2n",
        "uni(%)", "box(%)", "ord",
        "ref(%)", "box(%)", "ord",
        "net(pp)", "box(pp)",
        "rate%/t", "p_ref%", "drift%")
println("-"^108)

summary_rows = Dict{String, Any}[]
for i in eachindex(levels)
    local n = levels[i]
    su = uniform_runs[n]["summary"]
    sr = refined_runs[n]["summary"]

    u_ord = i == 1 ? NaN :
            _conv_order(uniform_runs[levels[i - 1]]["summary"]["v_l2"], su["v_l2"],
                        levels[i - 1], n)
    r_ord = i == 1 ? NaN :
            _conv_order(refined_runs[levels[i - 1]]["summary"]["v_l2"], sr["v_l2"],
                        levels[i - 1], n)
    r_ord_box = i == 1 ? NaN :
                _conv_order(refined_runs[levels[i - 1]]["summary"]["v_l2_box"],
                            sr["v_l2_box"], levels[i - 1], n)
    p_ord = i == 1 ? NaN :
            _conv_order(refined_runs[levels[i - 1]]["summary"]["p_l2"], sr["p_l2"],
                        levels[i - 1], n)

    net_glob = sr["v_l2"] - su["v_l2"]
    net_box = sr["v_l2_box"] - su["v_l2_box"]

    fmt_ord(o) = isnan(o) ? "   --" : @sprintf("%5.2f", o)
    @printf("%3d->%-3d | %7.3f %7.3f %s | %7.3f %7.3f %s | %+7.2f %+7.2f | %+7.2f %7.2f | %7.3f\n",
            n, 2n,
            100 * su["v_l2"], 100 * su["v_l2_box"], fmt_ord(u_ord),
            100 * sr["v_l2"], 100 * sr["v_l2_box"], fmt_ord(r_ord),
            100 * net_glob, 100 * net_box,
            100 * sr["growth_rate"], 100 * sr["p_l2"],
            100 * sr["mean_velocity_drift"])

    push!(summary_rows,
          Dict("n" => n, "n_fine" => 2n,
               "n_particles_uniform" => su["n_particles_mean"],
               "n_particles_refined" => sr["n_particles_mean"],
               "uniform_v_l2" => su["v_l2"], "uniform_v_l2_box" => su["v_l2_box"],
               "uniform_order" => isnan(u_ord) ? nothing : u_ord,
               "refined_v_l2" => sr["v_l2"], "refined_v_l2_box" => sr["v_l2_box"],
               "refined_order" => isnan(r_ord) ? nothing : r_ord,
               "refined_order_box" => isnan(r_ord_box) ? nothing : r_ord_box,
               "refined_p_l2" => sr["p_l2"],
               "refined_p_order" => isnan(p_ord) ? nothing : p_ord,
               "net_v_l2" => net_glob, "net_v_l2_box" => net_box,
               "ratio_v_l2" => sr["v_l2"] / su["v_l2"],
               "ratio_v_l2_box" => sr["v_l2_box"] / su["v_l2_box"],
               "refined_growth_rate" => sr["growth_rate"],
               "refined_mean_velocity_drift" => sr["mean_velocity_drift"]))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_convergence$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "convergence", "quick" => QUICK,
                        "levels" => collect(levels), "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

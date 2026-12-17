# Diagnostic Study: Ratio-1 matched-shifting control in the Taylor-Green vortex (E1).
#
# Runs `refined=true` with `resolution_ratio=1` (`min_spacing == max_spacing == 1/n`,
# same `ShiftingHaftu` every 10 steps + Setting I PST, zero splits/merges) alongside
# `uniform` (`refined=false`) and `refined` (`resolution_ratio=2`) to separate the
# accuracy change due to extra shifting (`ratio1 - uniform`) from the true
# splitting/merging/grading error (`refined - ratio1`).
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_ratio1_control.jl [--quick] [--force]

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
ratio1_runs = Dict{Int, Any}()
refined_runs = Dict{Int, Any}()

for n in levels
    u_name = "ratio1_uniform_n$(n)$(suffix)"
    uniform_runs[n] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                    replace_assignments_recursive=false,
                                    n, refined=false, t_relax, t_end,
                                    run_name=u_name, force_rerun=FORCE)

    c_name = "ratio1_control_n$(n)$(suffix)"
    ratio1_runs[n] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                   replace_assignments_recursive=false,
                                   n, refined=true, resolution_ratio=1,
                                   t_relax, t_end,
                                   run_name=c_name, force_rerun=FORCE)

    r_name = "ratio1_refined_n$(n)_$(2n)$(suffix)"
    refined_runs[n] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                    replace_assignments_recursive=false,
                                    n, refined=true, resolution_ratio=2,
                                    t_relax, t_end,
                                    run_name=r_name, force_rerun=FORCE)
end

_conv_order(e1, e2, n1, n2) = (e1 > 0 && e2 > 0) ? log(e1 / e2) / log(n2 / n1) : NaN
fmt_ord(o) = isnan(o) ? "   --" : @sprintf("%5.2f", o)

println("\n=== Ratio-1 Matched-Shifting Control (Setting I, t_end = $t_end) ===")
@printf("%-7s | %6s %6s %5s | %6s %6s %5s | %6s %6s %5s | %7s %7s %7s | %7s %7s | %7s %7s | %s\n",
        "n->2n",
        "uni%", "ubox%", "ord",
        "r1%", "r1bx%", "ord",
        "ref%", "rfbx%", "ord",
        "shf_pp", "ref_pp", "net_pp",
        "r1_rt%", "rf_rt%",
        "r1_dKE", "rf_dKE",
        "0-split")
println("-"^150)

summary_rows = Dict{String, Any}[]
for i in eachindex(levels)
    local n = levels[i]
    su = uniform_runs[n]["summary"]
    sc = ratio1_runs[n]["summary"]
    sr = refined_runs[n]["summary"]

    np_vals = [Int(r["n_particles"]) for r in ratio1_runs[n]["time_series"]]
    np_min = minimum(np_vals)
    np_max = maximum(np_vals)
    zero_splits_merges = (np_min == n^2 && np_max == n^2)
    if !zero_splits_merges
        @warn "Ratio-1 control particle count changed for n=$n: min=$np_min, max=$np_max (expected $(n^2))"
    end

    u_ord = i == 1 ? NaN :
            _conv_order(uniform_runs[levels[i - 1]]["summary"]["v_l2"], su["v_l2"],
                        levels[i - 1], n)
    c_ord = i == 1 ? NaN :
            _conv_order(ratio1_runs[levels[i - 1]]["summary"]["v_l2"], sc["v_l2"],
                        levels[i - 1], n)
    r_ord = i == 1 ? NaN :
            _conv_order(refined_runs[levels[i - 1]]["summary"]["v_l2"], sr["v_l2"],
                        levels[i - 1], n)

    u_ord_box = i == 1 ? NaN :
                _conv_order(uniform_runs[levels[i - 1]]["summary"]["v_l2_box"],
                            su["v_l2_box"], levels[i - 1], n)
    c_ord_box = i == 1 ? NaN :
                _conv_order(ratio1_runs[levels[i - 1]]["summary"]["v_l2_box"],
                            sc["v_l2_box"], levels[i - 1], n)
    r_ord_box = i == 1 ? NaN :
                _conv_order(refined_runs[levels[i - 1]]["summary"]["v_l2_box"],
                            sr["v_l2_box"], levels[i - 1], n)

    shifting_effect = sc["v_l2"] - su["v_l2"]
    refinement_effect = sr["v_l2"] - sc["v_l2"]
    total_net = sr["v_l2"] - su["v_l2"]

    shifting_effect_box = sc["v_l2_box"] - su["v_l2_box"]
    refinement_effect_box = sr["v_l2_box"] - sc["v_l2_box"]
    total_net_box = sr["v_l2_box"] - su["v_l2_box"]

    @printf("%3d->%-3d | %6.3f %6.3f %s | %6.3f %6.3f %s | %6.3f %6.3f %s | %+7.2f %+7.2f %+7.2f | %+7.2f %+7.2f | %+7.2f %+7.2f | %s\n",
            n, 2n,
            100 * su["v_l2"], 100 * su["v_l2_box"], fmt_ord(u_ord),
            100 * sc["v_l2"], 100 * sc["v_l2_box"], fmt_ord(c_ord),
            100 * sr["v_l2"], 100 * sr["v_l2_box"], fmt_ord(r_ord),
            100 * shifting_effect, 100 * refinement_effect, 100 * total_net,
            100 * sc["growth_rate"], 100 * sr["growth_rate"],
            100 * sc["kinetic_energy_error"], 100 * sr["kinetic_energy_error"],
            zero_splits_merges ? "yes" : "NO")

    push!(summary_rows,
          Dict("n" => n, "n_fine" => 2n,
               "ratio1_n_particles_min" => np_min,
               "ratio1_n_particles_max" => np_max,
               "zero_splits_merges" => zero_splits_merges,
               "uniform_v_l2" => su["v_l2"], "uniform_v_l2_box" => su["v_l2_box"],
               "uniform_order" => isnan(u_ord) ? nothing : u_ord,
               "uniform_order_box" => isnan(u_ord_box) ? nothing : u_ord_box,
               "ratio1_v_l2" => sc["v_l2"], "ratio1_v_l2_box" => sc["v_l2_box"],
               "ratio1_order" => isnan(c_ord) ? nothing : c_ord,
               "ratio1_order_box" => isnan(c_ord_box) ? nothing : c_ord_box,
               "ratio1_growth_rate" => sc["growth_rate"],
               "ratio1_kinetic_energy_error" => sc["kinetic_energy_error"],
               "ratio1_mean_velocity_drift" => sc["mean_velocity_drift"],
               "refined_v_l2" => sr["v_l2"], "refined_v_l2_box" => sr["v_l2_box"],
               "refined_order" => isnan(r_ord) ? nothing : r_ord,
               "refined_order_box" => isnan(r_ord_box) ? nothing : r_ord_box,
               "refined_growth_rate" => sr["growth_rate"],
               "refined_kinetic_energy_error" => sr["kinetic_energy_error"],
               "refined_mean_velocity_drift" => sr["mean_velocity_drift"],
               "shifting_effect" => shifting_effect,
               "refinement_effect" => refinement_effect,
               "total_net" => total_net,
               "shifting_effect_box" => shifting_effect_box,
               "refinement_effect_box" => refinement_effect_box,
               "total_net_box" => total_net_box))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_ratio1_control$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "ratio1_control", "quick" => QUICK,
                        "levels" => collect(levels), "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

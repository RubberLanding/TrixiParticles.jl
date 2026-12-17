# Study 4: Uniform vs. refined convergence of plane Poiseuille flow (E2, Setting I).
#
# Runs uniform coarse/fine bounds, the `:box` series (ratio 2), the `:walls` series
# (Study A, ratio 2), and Study B (ratio 1, 2, 4 at fixed `study_b_max`), and reports
# net errors, empirical convergence orders, pressure-gradient errors, and streamwise flux errors.
#
# Usage:
#   julia --project=run -t 4 validation/poiseuille_flow_2d_refinement/variation_convergence.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_poiseuille_flow_2d_refinement.jl")

walls_max_levels = QUICK ? [0.04, 0.02] : [0.04, 0.02, 0.01, 0.005]
box_max_levels = QUICK ? [0.02] : [0.02, 0.01, 0.005]
study_b_max = QUICK ? 0.04 : 0.02
study_b_ratios = [1, 2, 4]

t_end = QUICK ? 0.5 : 3.0
t_window_start = QUICK ? 0.25 : 2.0
suffix = QUICK ? "_quick" : ""

uniform_levels = sort(unique(vcat(walls_max_levels,
                                  [dx / 2 for dx in walls_max_levels],
                                  box_max_levels,
                                  [dx / 2 for dx in box_max_levels])); rev=true)

uniform_runs = Dict{Float64, Any}()
walls_runs = Dict{Tuple{Float64, Int}, Any}()
box_runs = Dict{Float64, Any}()

for dx in uniform_levels
    u_name = "study4_uniform_dx$(dx)$(suffix)"
    uniform_runs[dx] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                     replace_assignments_recursive=false,
                                     case=:uniform, max_spacing=dx,
                                     t_end, t_window_start,
                                     run_name=u_name, force_rerun=FORCE)
end

for dx in walls_max_levels
    r_name = "study4_walls_max$(dx)_min$(dx / 2)_r2$(suffix)"
    walls_runs[(dx, 2)] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                        replace_assignments_recursive=false,
                                        case=:walls, max_spacing=dx, resolution_ratio=2,
                                        t_end, t_window_start,
                                        run_name=r_name, force_rerun=FORCE)
end

for dx in box_max_levels
    b_name = "study4_box_max$(dx)_min$(dx / 2)_r2$(suffix)"
    box_runs[dx] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                 replace_assignments_recursive=false,
                                 case=:box, max_spacing=dx, resolution_ratio=2,
                                 t_end, t_window_start,
                                 run_name=b_name, force_rerun=FORCE)
end

for ratio in study_b_ratios
    ratio == 1 && continue
    haskey(walls_runs, (study_b_max, ratio)) && continue
    r_name = "study4_walls_max$(study_b_max)_min$(study_b_max / ratio)_r$(ratio)$(suffix)"
    walls_runs[(study_b_max, ratio)] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                                     replace_assignments_recursive=false,
                                                     case=:walls, max_spacing=study_b_max,
                                                     resolution_ratio=ratio,
                                                     t_end, t_window_start,
                                                     run_name=r_name, force_rerun=FORCE)
end

_conv_order(e1, e2, dx1, dx2) = (e1 > 0 && e2 > 0) ? log(e1 / e2) / log(dx1 / dx2) : NaN
fmt_ord(o) = isnan(o) ? "   --" : @sprintf("%5.2f", o)

println("\n=== E2 Study 4: Uniform vs. Refined Convergence (Setting I, t_end = $t_end) ===")
println("-- Refined Box Series --")
@printf("%-13s | %7s %5s | %7s %5s | %7s | %7s %7s\n",
        "max -> min", "uni(%)", "ord", "box(%)", "ord", "net(pp)", "dpdx%", "fx75%")
println("-"^78)

box_rows = Dict{String, Any}[]
for (i, dx) in enumerate(box_max_levels)
    su = uniform_runs[dx]["summary"]
    sb = box_runs[dx]["summary"]
    u_ord = i == 1 ? NaN :
            _conv_order(uniform_runs[box_max_levels[i - 1]]["summary"]["v_l2"], su["v_l2"],
                        box_max_levels[i - 1], dx)
    b_ord = i == 1 ? NaN :
            _conv_order(box_runs[box_max_levels[i - 1]]["summary"]["v_l2"], sb["v_l2"],
                        box_max_levels[i - 1], dx)
    net = sb["v_l2"] - su["v_l2"]
    fx75 = get(sb, "flux_error_x075", NaN)
    @printf("%-6.4f->%-5.4f | %7.3f %s | %7.3f %s | %+7.3f | %+7.2f %+7.3f\n",
            dx, dx / 2, 100 * su["v_l2"], fmt_ord(u_ord),
            100 * sb["v_l2"], fmt_ord(b_ord), 100 * net,
            100 * sb["dpdx_error"], 100 * fx75)
    push!(box_rows,
          Dict("max_spacing" => dx, "min_spacing" => dx / 2,
               "uniform_v_l2" => su["v_l2"], "box_v_l2" => sb["v_l2"],
               "uniform_order" => isnan(u_ord) ? nothing : u_ord,
               "box_order" => isnan(b_ord) ? nothing : b_ord,
               "net_v_l2" => net, "dpdx_error" => sb["dpdx_error"],
               "flux_error_x075" => fx75))
end

println("\n-- Refined at the Walls Series (Study A) --")
@printf("%-13s | %7s %5s | %7s %5s | %7s | %7s %7s\n",
        "max -> min", "uni(%)", "ord", "wall%", "ord", "net(pp)", "dpdx%", "fx75%")
println("-"^78)

walls_rows = Dict{String, Any}[]
for (i, dx) in enumerate(walls_max_levels)
    su = uniform_runs[dx]["summary"]
    sw = walls_runs[(dx, 2)]["summary"]
    u_ord = i == 1 ? NaN :
            _conv_order(uniform_runs[walls_max_levels[i - 1]]["summary"]["v_l2"],
                        su["v_l2"], walls_max_levels[i - 1], dx)
    w_ord = i == 1 ? NaN :
            _conv_order(walls_runs[(walls_max_levels[i - 1], 2)]["summary"]["v_l2"],
                        sw["v_l2"], walls_max_levels[i - 1], dx)
    net = sw["v_l2"] - su["v_l2"]
    fx75 = get(sw, "flux_error_x075", NaN)
    @printf("%-6.4f->%-5.4f | %7.3f %s | %7.3f %s | %+7.3f | %+7.2f %+7.3f\n",
            dx, dx / 2, 100 * su["v_l2"], fmt_ord(u_ord),
            100 * sw["v_l2"], fmt_ord(w_ord), 100 * net,
            100 * sw["dpdx_error"], 100 * fx75)
    push!(walls_rows,
          Dict("max_spacing" => dx, "min_spacing" => dx / 2,
               "uniform_v_l2" => su["v_l2"], "walls_v_l2" => sw["v_l2"],
               "uniform_order" => isnan(u_ord) ? nothing : u_ord,
               "walls_order" => isnan(w_ord) ? nothing : w_ord,
               "net_v_l2" => net, "dpdx_error" => sw["dpdx_error"],
               "flux_error_x075" => fx75))
end

println("\n-- Study B (max_spacing = $study_b_max, walls) --")
@printf("%-6s %-8s | %7s %7s %7s\n", "ratio", "min_dx", "v_l2(%)", "dpdx%", "fx75%")
println("-"^45)
study_b_rows = Dict{String, Any}[]
for ratio in study_b_ratios
    s = ratio == 1 ? uniform_runs[study_b_max]["summary"] :
        walls_runs[(study_b_max, ratio)]["summary"]
    fx75 = get(s, "flux_error_x075", NaN)
    @printf("%-6d %-8.4f | %7.3f %+7.2f %+7.3f\n",
            ratio, study_b_max / ratio, 100 * s["v_l2"], 100 * s["dpdx_error"], 100 * fx75)
    push!(study_b_rows,
          Dict("ratio" => ratio, "max_spacing" => study_b_max,
               "min_spacing" => study_b_max / ratio,
               "v_l2" => s["v_l2"], "dpdx_error" => s["dpdx_error"],
               "flux_error_x075" => fx75))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_convergence$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "convergence", "quick" => QUICK,
                        "uniform_levels" => uniform_levels,
                        "walls_max_levels" => walls_max_levels,
                        "box_max_levels" => box_max_levels,
                        "study_b_max" => study_b_max,
                        "study_b_ratios" => study_b_ratios,
                        "t_end" => t_end,
                        "box_rows" => box_rows,
                        "walls_rows" => walls_rows,
                        "study_b_rows" => study_b_rows), 2)
end
println("Summary written to: $summary_path")

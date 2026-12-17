# Study A: Uniform vs. refined convergence of the 2D Vortex Street (E3, Setting I).
#
# Runs uniform coarse/fine bounds and refined runs at fixed ratio r = 2, and compares
# Cd, Cl amplitude, and Strouhal number against the d/200 (and d/100) GPU references.
#
# Usage:
#   julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_convergence.jl [--quick] [--force] [--include-60]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const INCLUDE_60 = "--include-60" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__, "validation_vortex_street_2d_refinement.jl")

include(joinpath(@__DIR__, "plot_common.jl"))

ratio = 2
levels = QUICK ? [10] : (INCLUDE_60 ? [20, 40, 60] : [20, 40])
uniform_levels = sort(unique(vcat([div(res, ratio) for res in levels], levels)))

t_end = QUICK ? 0.4 : 20.0
t_window_start = QUICK ? 0.1 : 10.0
suffix = QUICK ? "_quick" : ""

uniform_runs = Dict{Int, Any}()
refined_runs = Dict{Int, Any}()

for res in uniform_levels
    u_name = "studyA_uniform_D$(res)$(suffix)"
    uniform_runs[res] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                      replace_assignments_recursive=false,
                                      resolution=res, resolution_ratio=1,
                                      t_end, t_window_start,
                                      run_name=u_name, force_rerun=FORCE)
end

for res in levels
    r_name = "studyA_refined_D$(res)_r$(ratio)$(suffix)"
    refined_runs[res] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                      replace_assignments_recursive=false,
                                      resolution=res, resolution_ratio=ratio,
                                      criteria=:vorticity,
                                      t_end, t_window_start,
                                      run_name=r_name, force_rerun=FORCE)
end

out_dir = joinpath(@__DIR__, "out")
refs = load_reference_metrics(out_dir; t_start=10.0, t_end=20.0)
ref200 = get(refs, "d200", nothing)
ref100 = get(refs, "d100", nothing)

_val(x) = isnothing(x) ? NaN : Float64(x)
_rel_err(v, r) = (isnothing(v) || isnothing(r) || isnan(_val(v)) || isnan(_val(r)) || r == 0) ?
                 NaN : 100.0 * (v - r) / r
fmt(x, d=4) = isnan(x) ? "    --" : Printf.format(Printf.Format("%$(d+3).$(d)f"), x)
fmt_pct(x) = isnan(x) ? "     --" : @sprintf("%+6.2f%%", x)

println("\n=== E3 Study A: Convergence (Setting I, ratio=$ratio, t_end=$t_end) ===")
if !isnothing(ref200)
    @printf("Reference d/200 [10,20]: Cd=%.4f, Cl_amp=%.4f, St=%.4f (N=%.0f)\n",
            ref200["cd_mean"], ref200["cl_amp"], ref200["strouhal"], ref200["n_particles_mean"])
end
if !isnothing(ref100)
    @printf("Reference d/100 [10,20]: Cd=%.4f, Cl_amp=%.4f, St=%.4f (N=%.0f)\n",
            ref100["cd_mean"], ref100["cl_amp"], ref100["strouhal"], ref100["n_particles_mean"])
end

@printf("%-22s | %7s %7s | %7s %7s | %7s %7s | %8s %7s\n",
        "case", "Cd", "err%", "Cl_amp", "err%", "St", "err%", "N_mean", "s/sim-s")
println("-"^95)

rows = Dict{String, Any}[]
function _print_and_record(label, kind, res, r_val, s)
    cd = _val(s["cd_mean"])
    cl = _val(s["cl_amp"])
    st = _val(s["strouhal"])
    cd_ref = isnothing(ref200) ? NaN : ref200["cd_mean"]
    cl_ref = isnothing(ref200) ? NaN : ref200["cl_amp"]
    st_ref = isnothing(ref200) ? NaN : ref200["strouhal"]
    cd_e = _rel_err(cd, cd_ref)
    cl_e = _rel_err(cl, cl_ref)
    st_e = _rel_err(st, st_ref)
    @printf("%-22s | %7.4f %s | %7.4f %s | %7.4f %s | %8.0f %7.1f\n",
            label, cd, fmt_pct(cd_e), cl, fmt_pct(cl_e), st, fmt_pct(st_e),
            s["n_particles_mean"], s["wall_s_per_sim_s"])
    push!(rows,
          Dict("label" => label, "kind" => kind, "resolution" => res, "ratio" => r_val,
               "cd_mean" => s["cd_mean"], "cl_amp" => s["cl_amp"],
               "cl_rms2" => s["cl_rms2"], "strouhal" => s["strouhal"],
               "strouhal_vy_fft" => s["strouhal_vy_fft"],
               "cd_err_pct" => isnan(cd_e) ? nothing : cd_e,
               "cl_err_pct" => isnan(cl_e) ? nothing : cl_e,
               "st_err_pct" => isnan(st_e) ? nothing : st_e,
               "n_particles_mean" => s["n_particles_mean"],
               "wall_s_per_sim_s" => s["wall_s_per_sim_s"],
               "window_first_half" => s["window_first_half"],
               "window_second_half" => s["window_second_half"]))
end

for res in uniform_levels
    _print_and_record("uniform D$res", "uniform", res, 1, uniform_runs[res]["summary"])
end
for res in levels
    _print_and_record("refined D$res (r=$ratio)", "refined", res, ratio, refined_runs[res]["summary"])
end

mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_convergence$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "convergence", "quick" => QUICK,
                        "ratio" => ratio, "levels" => levels,
                        "uniform_levels" => uniform_levels,
                        "t_end" => t_end, "t_window_start" => t_window_start,
                        "rows" => rows), 2)
end
println("Summary written to: $summary_path")

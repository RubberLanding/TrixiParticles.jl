# Study C: Refinement criteria comparison (Spatial only vs. Spatial + Vorticity).
#
# Usage:
#   julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_criteria.jl [--quick] [--force] [--ratio4]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const RATIO4 = "--ratio4" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__, "validation_vortex_street_2d_refinement.jl")

include(joinpath(@__DIR__, "plot_common.jl"))

resolution = QUICK ? 10 : 40
ratios = (!QUICK && RATIO4) ? [2, 4] : [2]
criteria_list = [:vorticity, :spatial]
t_end = QUICK ? 0.4 : 20.0
t_window_start = QUICK ? 0.1 : 10.0
suffix = QUICK ? "_quick" : ""

uni_run = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        resolution, resolution_ratio=1,
                        t_end, t_window_start,
                        run_name="studyC_uniform_D$(resolution)$(suffix)",
                        force_rerun=FORCE)

runs = Dict{Tuple{Int, Symbol}, Any}()
for r in ratios, crit in criteria_list
    rname = "studyC_refined_D$(resolution)_r$(r)_$(crit)$(suffix)"
    runs[(r, crit)] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                    replace_assignments_recursive=false,
                                    resolution, resolution_ratio=r,
                                    criteria=crit, t_end, t_window_start,
                                    run_name=rname, force_rerun=FORCE)
end

out_dir = joinpath(@__DIR__, "out")
refs = load_reference_metrics(out_dir; t_start=10.0, t_end=20.0)
ref200 = get(refs, "d200", nothing)

_val(x) = isnothing(x) ? NaN : Float64(x)
_rel_err(v, r) = (isnothing(v) || isnothing(r) || isnan(_val(v)) || isnan(_val(r)) || r == 0) ?
                 NaN : 100.0 * (v - r) / r
fmt_pct(x) = isnan(x) ? "     --" : @sprintf("%+6.2f%%", x)

println("\n=== E3 Study C: Criteria Comparison (D/dx_min=$resolution, t_end=$t_end) ===")
@printf("%-22s | %7s %7s | %7s %7s | %7s %7s | %8s %7s\n",
        "case", "Cd", "err%", "Cl_amp", "err%", "St", "err%", "N_mean", "s/sim-s")
println("-"^95)

rows = Dict{String, Any}[]
function _record(label, r_val, crit_str, s)
    cd = _val(s["cd_mean"])
    cl = _val(s["cl_amp"])
    st = _val(s["strouhal"])
    cd_e = _rel_err(cd, isnothing(ref200) ? NaN : ref200["cd_mean"])
    cl_e = _rel_err(cl, isnothing(ref200) ? NaN : ref200["cl_amp"])
    st_e = _rel_err(st, isnothing(ref200) ? NaN : ref200["strouhal"])
    @printf("%-22s | %7.4f %s | %7.4f %s | %7.4f %s | %8.0f %7.1f\n",
            label, cd, fmt_pct(cd_e), cl, fmt_pct(cl_e), st, fmt_pct(st_e),
            s["n_particles_mean"], s["wall_s_per_sim_s"])
    push!(rows,
          Dict("label" => label, "resolution" => resolution, "ratio" => r_val,
               "criteria" => crit_str,
               "cd_mean" => s["cd_mean"], "cl_amp" => s["cl_amp"],
               "cl_rms2" => s["cl_rms2"], "strouhal" => s["strouhal"],
               "cd_err_pct" => isnan(cd_e) ? nothing : cd_e,
               "cl_err_pct" => isnan(cl_e) ? nothing : cl_e,
               "st_err_pct" => isnan(st_e) ? nothing : st_e,
               "n_particles_mean" => s["n_particles_mean"],
               "wall_s_per_sim_s" => s["wall_s_per_sim_s"]))
end

_record("uniform D$resolution", 1, "uniform", uni_run["summary"])
for r in ratios, crit in criteria_list
    _record("r=$r $(crit)", r, string(crit), runs[(r, crit)]["summary"])
end

mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_criteria$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "criteria", "quick" => QUICK,
                        "resolution" => resolution, "ratios" => ratios,
                        "t_end" => t_end, "t_window_start" => t_window_start,
                        "rows" => rows), 2)
end
println("Summary written to: $summary_path")

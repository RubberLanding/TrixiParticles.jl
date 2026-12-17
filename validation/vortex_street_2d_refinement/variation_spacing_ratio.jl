# Study B: Spacing-ratio sweep & payoff at fixed D/dx_min (E3, Setting I).
#
# Usage:
#   julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_spacing_ratio.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__, "validation_vortex_street_2d_refinement.jl")

include(joinpath(@__DIR__, "plot_common.jl"))

resolution = QUICK ? 10 : 40
ratios = QUICK ? [1, 2, 4] : [1, 2, 4, 8]
t_end = QUICK ? 0.4 : 20.0
t_window_start = QUICK ? 0.1 : 10.0
suffix = QUICK ? "_quick" : ""

runs = Dict{Int, Any}()
for r in ratios
    rname = r == 1 ? "studyB_uniform_D$(resolution)$(suffix)" :
            "studyB_refined_D$(resolution)_r$(r)$(suffix)"
    runs[r] = trixi_include(@__MODULE__, BASE_VALIDATION;
                            replace_assignments_recursive=false,
                            resolution, resolution_ratio=r,
                            criteria=:vorticity, t_end, t_window_start,
                            run_name=rname, force_rerun=FORCE)
end

out_dir = joinpath(@__DIR__, "out")
refs = load_reference_metrics(out_dir; t_start=10.0, t_end=20.0)
ref200 = get(refs, "d200", nothing)

_val(x) = isnothing(x) ? NaN : Float64(x)
_rel_err(v, r) = (isnothing(v) || isnothing(r) || isnan(_val(v)) || isnan(_val(r)) || r == 0) ?
                 NaN : 100.0 * (v - r) / r
fmt_pct(x) = isnan(x) ? "     --" : @sprintf("%+6.2f%%", x)

uni_n = runs[1]["summary"]["n_particles_mean"]
uni_s = runs[1]["summary"]["wall_s_per_sim_s"]

println("\n=== E3 Study B: Spacing-Ratio & Payoff (D/dx_min=$resolution, t_end=$t_end) ===")
@printf("%-8s | %7s %7s | %7s %7s | %7s %7s | %8s %6s | %7s %6s\n",
        "ratio", "Cd", "err%", "Cl_amp", "err%", "St", "err%", "N_mean", "N_red", "s/sim-s", "speedup")
println("-"^100)

rows = Dict{String, Any}[]
for r in ratios
    s = runs[r]["summary"]
    cd = _val(s["cd_mean"])
    cl = _val(s["cl_amp"])
    st = _val(s["strouhal"])
    cd_e = _rel_err(cd, isnothing(ref200) ? NaN : ref200["cd_mean"])
    cl_e = _rel_err(cl, isnothing(ref200) ? NaN : ref200["cl_amp"])
    st_e = _rel_err(st, isnothing(ref200) ? NaN : ref200["strouhal"])
    n_red = uni_n / s["n_particles_mean"]
    speedup = uni_s / s["wall_s_per_sim_s"]
    @printf("r=%-6d | %7.4f %s | %7.4f %s | %7.4f %s | %8.0f %5.2fx | %7.1f %5.2fx\n",
            r, cd, fmt_pct(cd_e), cl, fmt_pct(cl_e), st, fmt_pct(st_e),
            s["n_particles_mean"], n_red, s["wall_s_per_sim_s"], speedup)
    push!(rows,
          Dict("ratio" => r, "resolution" => resolution,
               "cd_mean" => s["cd_mean"], "cl_amp" => s["cl_amp"],
               "cl_rms2" => s["cl_rms2"], "strouhal" => s["strouhal"],
               "cd_err_pct" => isnan(cd_e) ? nothing : cd_e,
               "cl_err_pct" => isnan(cl_e) ? nothing : cl_e,
               "st_err_pct" => isnan(st_e) ? nothing : st_e,
               "n_particles_mean" => s["n_particles_mean"],
               "n_reduction" => n_red,
               "wall_s_per_sim_s" => s["wall_s_per_sim_s"],
               "speedup" => speedup))
end

mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_spacing_ratio$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "spacing_ratio", "quick" => QUICK,
                        "resolution" => resolution, "ratios" => ratios,
                        "t_end" => t_end, "t_window_start" => t_window_start,
                        "rows" => rows), 2)
end
println("Summary written to: $summary_path")

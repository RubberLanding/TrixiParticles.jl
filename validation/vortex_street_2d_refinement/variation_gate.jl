# Gate: stability and timing check for E3 Vortex Street at Re = 200 (Setting I).
#
# Usage:
#   julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_gate.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__, "validation_vortex_street_2d_refinement.jl")

resolution = QUICK ? 10 : 40
ratios = QUICK ? [2, 4] : [2, 4, 8]
t_end = QUICK ? 0.4 : 3.0
t_window_start = QUICK ? 0.1 : 1.5
suffix = QUICK ? "_quick" : ""

runs = Dict{Int, Any}()
for r in ratios
    rname = "gate_D$(resolution)_r$(r)$(suffix)"
    runs[r] = trixi_include(@__MODULE__, BASE_VALIDATION;
                            replace_assignments_recursive=false,
                            resolution, resolution_ratio=r,
                            criteria=:vorticity, t_end, t_window_start,
                            run_name=rname, force_rerun=FORCE)
end

println("\n=== E3 Gate: Stability & Timing (D/dx_min = $resolution, t_end = $t_end) ===")
@printf("%-6s | %9s %9s | %8s | %8s %9s\n",
        "ratio", "N_mean", "N_light", "light%", "s/sim-s", "est_t20_h")
println("-"^62)

rows = Dict{String, Any}[]
for r in ratios
    s = runs[r]["summary"]
    n_mean = s["n_particles_mean"]
    n_light = s["n_light_mean"]
    light_pct = n_mean > 0 ? 100 * n_light / n_mean : 0.0
    s_per_s = s["wall_s_per_sim_s"]
    est_t20_h = s_per_s * 20.0 / 3600.0
    @printf("r=%-4d | %9.0f %9.0f | %7.2f%% | %8.1f %8.2fh\n",
            r, n_mean, n_light, light_pct, s_per_s, est_t20_h)
    push!(rows,
          Dict("ratio" => r, "n_particles_mean" => n_mean,
               "n_particles_max" => s["n_particles_max"],
               "n_light_mean" => n_light, "light_pct" => light_pct,
               "wall_time_total_s" => s["wall_time_total_s"],
               "wall_s_per_sim_s" => s_per_s, "est_t20_hours" => est_t20_h))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_gate$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "gate", "quick" => QUICK,
                        "resolution" => resolution, "ratios" => ratios,
                        "t_end" => t_end, "rows" => rows), 2)
end
println("Summary written to: $summary_path")

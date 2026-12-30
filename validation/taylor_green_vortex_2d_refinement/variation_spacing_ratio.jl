# Spacing-ratio sweep in the Taylor-Green vortex (E1, Setting I).
#
# Fixes `max_spacing = 1 / n` and decreases `min_spacing = 1 / (n * r)` across
# `r = 2, 4, 8` (alongside the uniform coarse baseline `r = 1`), recording global,
# box, and per-region (coarse, graded/transition, fine) velocity/pressure errors
# and density RMS to observe how transition-zone and box error develop with `r`.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_spacing_ratio.jl [--quick] [--force] [--n=40] [--ratios=2,4,8]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

function _parse_cli_options(args, quick)
    n = quick ? 20 : 40
    ratios = quick ? [2, 4] : [2, 4, 8]
    for a in args
        if startswith(a, "--n=")
            n = parse(Int, split(a, "="; limit=2)[2])
        elseif startswith(a, "--ratios=")
            ratios = parse.(Int, split(split(a, "="; limit=2)[2], ","))
        end
    end
    return (; n, ratios)
end

opts = _parse_cli_options(ARGS, QUICK)
n = opts.n
ratios = opts.ratios
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.1 : 1.0
suffix = QUICK ? "_quick" : ""

# Uniform coarse baseline (r = 1, refined = false)
u_name = "spacing_ratio_uniform_n$(n)$(suffix)"
uniform_run = trixi_include(@__MODULE__, BASE_VALIDATION;
                            replace_assignments_recursive=false,
                            n, resolution_ratio=1, refined=false,
                            t_relax, t_end,
                            compute_region_density=true,
                            compute_region_errors=true,
                            run_name=u_name, force_rerun=FORCE)

# Refined runs at fixed max_spacing = 1/n and decreasing min_spacing = 1/(n * r)
refined_runs = Dict{Int, Any}()
for r in ratios
    r_name = "spacing_ratio_refined_n$(n)_r$(r)$(suffix)"
    refined_runs[r] = trixi_include(@__MODULE__, BASE_VALIDATION;
                                    replace_assignments_recursive=false,
                                    n, resolution_ratio=r, refined=true,
                                    t_relax, t_end,
                                    compute_region_density=true,
                                    compute_region_errors=true,
                                    run_name=r_name, force_rerun=FORCE)
end

fmt_pct(v) = isnothing(v) ? "    --" : @sprintf("%6.3f", 100 * v)
fmt_pct2(v) = isnothing(v) ? "    --" : @sprintf("%6.2f", 100 * v)

println("\n=== E1 Spacing-Ratio Sweep (n = $n, max_spacing = 1/$n, Setting I, t_end = $t_end) ===")
@printf("%-16s | %6s %6s %6s %6s %6s | %6s %6s %6s | %6s %7s | %7s %7s\n",
        "Case", "glob%", "coar%", "grad%", "fine%", "box%",
        "p_gl%", "p_gr%", "p_bx%",
        "rho_g%", "dKE%", "N_tot", "wall(s)")
println("-"^126)

function _build_row(label, refined, r, run_dict, su_ref)
    s = run_dict["summary"]
    wall_s = run_dict["metadata"]["wall_time_s"]
    @printf("%-16s | %s %s %s %s %s | %s %s %s | %s %+7.2f | %7.0f %7.1f\n",
            label,
            fmt_pct(s["v_l2"]), fmt_pct(s["v_l2_coarse"]),
            fmt_pct(s["v_l2_graded"]), fmt_pct(s["v_l2_fine"]),
            fmt_pct(s["v_l2_box"]),
            fmt_pct2(s["p_l2"]), fmt_pct2(s["p_l2_graded"]), fmt_pct2(s["p_l2_box"]),
            fmt_pct(s["density_rms_graded"]),
            100 * s["kinetic_energy_error"],
            s["n_particles_mean"], wall_s)

    return Dict{String, Any}("label" => label,
                             "refined" => refined,
                             "resolution_ratio" => r,
                             "n" => n,
                             "n_fine" => n * r,
                             "min_spacing" => 1.0 / (n * r),
                             "max_spacing" => 1.0 / n,
                             "run_name" => run_dict["metadata"]["run_name"],
                             "wall_time_s" => wall_s,
                             "n_particles_mean" => s["n_particles_mean"],
                             "n_particles_coarse" => s["n_particles_coarse"],
                             "n_particles_graded" => s["n_particles_graded"],
                             "n_particles_fine" => s["n_particles_fine"],
                             "v_l2" => s["v_l2"],
                             "v_l2_coarse" => s["v_l2_coarse"],
                             "v_l2_graded" => s["v_l2_graded"],
                             "v_l2_fine" => s["v_l2_fine"],
                             "v_l2_box" => s["v_l2_box"],
                             "p_l2" => s["p_l2"],
                             "p_l2_coarse" => s["p_l2_coarse"],
                             "p_l2_graded" => s["p_l2_graded"],
                             "p_l2_fine" => s["p_l2_fine"],
                             "p_l2_box" => s["p_l2_box"],
                             "density_rms_coarse" => s["density_rms_coarse"],
                             "density_rms_graded" => s["density_rms_graded"],
                             "density_rms_fine" => s["density_rms_fine"],
                             "kinetic_energy_error" => s["kinetic_energy_error"],
                             "growth_rate" => s["growth_rate"],
                             "growth_rate_box" => s["growth_rate_box"],
                             "mean_velocity_drift" => s["mean_velocity_drift"],
                             "net_v_l2" => s["v_l2"] - su_ref["v_l2"],
                             "net_v_l2_box" => s["v_l2_box"] - su_ref["v_l2_box"])
end

su = uniform_run["summary"]
summary_rows = Dict{String, Any}[]
push!(summary_rows, _build_row("uniform (r=1)", false, 1, uniform_run, su))
for r in ratios
    push!(summary_rows,
          _build_row("refined r=$r", true, r, refined_runs[r], su))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_spacing_ratio$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io,
               Dict("study" => "spacing_ratio", "quick" => QUICK,
                    "n" => n, "max_spacing" => 1.0 / n,
                    "ratios" => ratios, "t_end" => t_end,
                    "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

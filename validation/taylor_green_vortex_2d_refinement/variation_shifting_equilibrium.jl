# Study 2: Shifting equilibrium and PST coupling in the refined Taylor-Green vortex (E1).
#
# Compares:
# - uniform baseline
# - eq15_default_pst: Eq. 15 refinement shift + default Sun2019 PST (with momentum term)
# - psteq_default_pst: pst_equilibrium=true refinement shift + default Sun2019 PST
# - setting_I: Eq. 15 refinement shift + Haftu-weighted Sun PST, momentum term off
# - setting_F: Eq. 15 refinement shift + full Eq. 15 PST, momentum term off
#
# Tracks per-region density RMS (coarse, graded, fine), KE error, and growth rate.
#
# Why: refined runs use two shifting steps — refinement shifting (`ShiftingHaftu`) and the
# per-step PST (`ConsistentShiftingSun2019`). If they target different equilibria
# (`eq15_default_pst`), they fight across the transition zone and the PST momentum term
# injects kinetic energy, causing the error to grow with resolution. Matching refinement
# shifting to the default PST (`psteq_default_pst`) stops the blow-up, but leaves larger
# density errors because default Sun2019 PST weights neighbors by `m_b / (rho_a + rho_b)`
# (current local densities) rather than `m_b / (2 rho_0)`. Setting I and Setting F instead
# give the PST the same constant-reference-density weight `m_b / (2 rho_0)` (`haftu_density`)
# and disable its momentum term, aiming for one consistent equilibrium with low density
# error and convergent velocity error.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_shifting_equilibrium.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

levels = QUICK ? (20,) : (40, 80)
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.25 : 1.0
suffix = QUICK ? "_quick" : ""

shifting_variants = [("eq15_default_pst",
                      ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false, conserve_momentum=true),
                      ConsistentShiftingSun2019(; sound_speed_factor=0.1)),
                     ("psteq_default_pst",
                      ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=true, conserve_momentum=true),
                      ConsistentShiftingSun2019(; sound_speed_factor=0.1)),
                     ("setting_I",
                      ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false, conserve_momentum=true),
                      ConsistentShiftingSun2019(; sound_speed_factor=0.1, haftu_density=1.0,
                                                haftu_tensile_term=false,
                                                momentum_equation_term=nothing)),
                     ("setting_F",
                      ShiftingHaftu(; theta=0.5, max_iterations=100,
                                    pst_equilibrium=false, conserve_momentum=true),
                      ConsistentShiftingSun2019(; sound_speed_factor=0.1, haftu_density=1.0,
                                                haftu_tensile_term=true,
                                                momentum_equation_term=nothing))]

uniform_by_n = Dict{Int, Any}()
results = Dict{String, Any}[]

for n in levels
    u_name = "study2_uniform_n$(n)$(suffix)"
    u_res = trixi_include(@__MODULE__, BASE_VALIDATION;
                          replace_assignments_recursive=false,
                          n, refined=false, t_relax, t_end,
                          compute_region_density=true,
                          run_name=u_name, force_rerun=FORCE)
    uniform_by_n[n] = u_res
    push!(results, Dict("n" => n, "variant" => "uniform", "refined" => false, "run" => u_res))

    for (label, ref_shift, pst) in shifting_variants
        r_name = "study2_refined_n$(n)_$(2n)_$(label)$(suffix)"
        r_res = trixi_include(@__MODULE__, BASE_VALIDATION;
                              replace_assignments_recursive=false,
                              n, refined=true, t_relax, t_end,
                              refinement_shifting=ref_shift,
                              particle_shifting_technique=pst,
                              compute_region_density=true,
                              run_name=r_name, force_rerun=FORCE)
        push!(results,
              Dict("n" => n, "variant" => label, "refined" => true, "run" => r_res))
    end
end

println("\n=== Study 2: Shifting Equilibrium & PST Coupling (t_end = $t_end) ===")
@printf("%-4s %-18s | %7s %7s %7s %8s %7s | %8s %8s %8s\n",
        "n", "Variant", "v_l2(%)", "box(%)", "net(pp)", "rate%/t", "dKE(%)",
        "rho_c(%)", "rho_g(%)", "rho_f(%)")
println("-"^103)

summary_rows = Dict{String, Any}[]
fmt_pct(val) = isnothing(val) ? "     n/a" : @sprintf("%8.3f", 100 * val)

for entry in results
    local n = entry["n"]
    s = entry["run"]["summary"]
    u_s = uniform_by_n[n]["summary"]
    net_pp = entry["refined"] ? 100 * (s["v_l2"] - u_s["v_l2"]) : 0.0
    rc = get(s, "density_rms_coarse", nothing)
    rg = get(s, "density_rms_graded", nothing)
    rf = get(s, "density_rms_fine", nothing)

    @printf("%-4d %-18s | %7.3f %7.3f %+7.2f %+8.2f %+7.2f | %s %s %s\n",
            n, entry["variant"],
            100 * s["v_l2"], 100 * s["v_l2_box"], net_pp,
            100 * s["growth_rate"], 100 * s["kinetic_energy_error"],
            fmt_pct(rc), fmt_pct(rg), fmt_pct(rf))

    push!(summary_rows,
          Dict("n" => n, "variant" => entry["variant"], "refined" => entry["refined"],
               "v_l2" => s["v_l2"], "v_l2_box" => s["v_l2_box"],
               "net_v_l2" => entry["refined"] ? s["v_l2"] - u_s["v_l2"] : 0.0,
               "growth_rate" => s["growth_rate"],
               "kinetic_energy_error" => s["kinetic_energy_error"],
               "density_rms_coarse" => rc,
               "density_rms_graded" => rg,
               "density_rms_fine" => rf))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_shifting_equilibrium$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "shifting_equilibrium", "quick" => QUICK,
                        "levels" => collect(levels), "t_end" => t_end,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

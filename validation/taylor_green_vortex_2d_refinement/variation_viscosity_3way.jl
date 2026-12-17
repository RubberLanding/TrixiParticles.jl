# 3-way viscosity comparison in the refined Taylor-Green vortex (E1).
#
# Compares `ViscosityAdami` (arithmetic volume average, V_a^2 + V_b^2) vs.
# `ViscosityAdamiGeometric` (geometric volume average, 2 * V_a * V_b = 2 * m_a * m_b / (rho_a * rho_b))
# vs. `ViscosityMorris`, all with `epsilon = 1e-6` on both uniform and refined (ratio 2)
# arrangements, including static viscous power and acceleration L2 error.
#
# Usage:
#   julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_viscosity_3way.jl [--quick] [--force]

using TrixiParticles
using JSON
using Printf

# Local geometric-volume Adami viscosity variant (keeps `src/` untouched for frozen commit F1).
struct ViscosityAdamiGeometric{ELTYPE}
    nu::ELTYPE
    epsilon::ELTYPE

    function ViscosityAdamiGeometric(; nu, epsilon=0.01)
        new{typeof(nu)}(nu, epsilon)
    end
end

@inline function TrixiParticles.kinematic_viscosity(system,
                                                    viscosity::ViscosityAdamiGeometric,
                                                    smoothing_length, sound_speed)
    return viscosity.nu
end

function TrixiParticles.add_system_data!(system_data, viscosity::ViscosityAdamiGeometric)
    system_data["viscosity_model"] = Dict{String, Any}()
    system_data["viscosity_model"]["model"] = TrixiParticles.type2string(viscosity)
    system_data["viscosity_model"]["nu"] = viscosity.nu
    system_data["viscosity_model"]["epsilon"] = viscosity.epsilon
end

@inline function (viscosity::ViscosityAdamiGeometric)(dv_particle, particle_system,
                                                      neighbor_system,
                                                      v_particle_system, v_neighbor_system,
                                                      particle, neighbor, pos_diff,
                                                      distance, sound_speed, m_a, m_b,
                                                      rho_a, rho_b, v_a, v_b, grad_kernel,
                                                      viscosity_correction=1)
    epsilon = viscosity.epsilon

    smoothing_length_particle = TrixiParticles.smoothing_length(particle_system, particle)
    smoothing_length_neighbor = TrixiParticles.smoothing_length(neighbor_system, neighbor)
    smoothing_length_average = (smoothing_length_particle + smoothing_length_neighbor) / 2

    nu_a = TrixiParticles.kinematic_viscosity(particle_system,
                                              TrixiParticles.viscosity_model(neighbor_system,
                                                                             particle_system),
                                              smoothing_length_particle, sound_speed)
    nu_b = TrixiParticles.kinematic_viscosity(neighbor_system,
                                              TrixiParticles.viscosity_model(particle_system,
                                                                             neighbor_system),
                                              smoothing_length_neighbor, sound_speed)

    v_a = TrixiParticles.viscous_velocity(v_particle_system, particle_system, particle, v_a)
    v_b = TrixiParticles.viscous_velocity(v_neighbor_system, neighbor_system, neighbor, v_b)
    v_diff = v_a - v_b

    eta_a = nu_a * rho_a
    eta_b = nu_b * rho_b

    volume_a = TrixiParticles.div_fast(m_a, rho_a)
    volume_b = TrixiParticles.div_fast(m_b, rho_b)

    tmp = TrixiParticles.div_fast(2 * eta_a * eta_b,
                                  (eta_a + eta_b) * (distance^2 + epsilon * smoothing_length_average^2) *
                                  m_a)

    visc = (2 * volume_a * volume_b) * TrixiParticles.dot(grad_kernel, pos_diff) * tmp
    dv_particle += viscosity_correction * visc * v_diff

    return dv_particle
end

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_taylor_green_vortex_2d_refinement.jl")

n = QUICK ? 20 : 40
t_relax = QUICK ? 0.05 : 0.2
t_end = QUICK ? 0.25 : 1.0
static_viscosity_times = (0.0, 0.05)
nu = 0.01
epsilon = 1e-6
suffix = QUICK ? "_quick" : ""

variants = [("adami_arith", ViscosityAdami(; nu, epsilon)),
            ("adami_geom", ViscosityAdamiGeometric(; nu, epsilon)),
            ("morris", ViscosityMorris(; nu, epsilon))]

results = Dict{String, Any}[]

for refined in (false, true), (label, viscosity) in variants
    mode = refined ? "refined_n$(n)_$(2n)" : "uniform_n$(n)"
    run_name = "viscosity_3way_$(mode)_$(label)$(suffix)"
    res = trixi_include(@__MODULE__, BASE_VALIDATION;
                        replace_assignments_recursive=false,
                        n, refined, viscosity, t_relax, t_end,
                        compute_static_viscosity=true,
                        static_viscosity_times,
                        run_name, force_rerun=FORCE)
    push!(results, Dict("label" => label, "refined" => refined, "run" => res))
end

println("\n=== 3-Way Viscosity Comparison (n = $n, t_end = $t_end, eps = $epsilon) ===")
@printf("%-8s %-15s | %8s %8s %8s | %10s %11s %9s\n",
        "Mode", "Viscosity", "v_l2(%)", "box(%)", "dKE(%)",
        "P/(2|b|E)", "a_visc_L2", "dm_rms(%)")
println("-"^92)

summary_rows = Dict{String, Any}[]
for entry in results
    r = entry["run"]
    s = r["summary"]
    sv_list = r["static_viscosity"]
    sv = isempty(sv_list) ? Dict() : sv_list[end]
    mode = entry["refined"] ? "refined" : "uniform"
    pr = get(sv, "power_ratio", NaN)
    ae = get(sv, "accel_l2_error", NaN)
    mc = get(sv, "rms_mass_contrast_pct", NaN)
    @printf("%-8s %-15s | %8.3f %8.3f %+8.2f | %+10.4f %11.3f %9.1f\n",
            mode, entry["label"],
            100 * s["v_l2"], 100 * s["v_l2_box"], 100 * s["kinetic_energy_error"],
            pr, ae, mc)
    push!(summary_rows,
          Dict("mode" => mode, "viscosity" => entry["label"], "n" => n,
               "v_l2" => s["v_l2"], "v_l2_box" => s["v_l2_box"],
               "kinetic_energy_error" => s["kinetic_energy_error"],
               "static_viscosity" => sv_list))
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_viscosity_3way$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "viscosity_3way", "quick" => QUICK,
                        "n" => n, "t_end" => t_end, "epsilon" => epsilon,
                        "rows" => summary_rows), 2)
end
println("Summary written to: $summary_path")

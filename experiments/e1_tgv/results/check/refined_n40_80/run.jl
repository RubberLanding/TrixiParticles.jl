# E1: Taylor-Green vortex, refined against uniform runs and the exact solution.
#
#   julia --project=run -t 8 experiments/e1_tgv/run.jl            # debug profile
#   julia --project=run -t 8 experiments/e1_tgv/run.jl --full     # thesis results
#   ... --full --only=n20                                            # a part of the sweep
#
# Claim: refinement is correct, i.e., the error of a refined run is at or below the error
# of the uniform run with the outside spacing, and decreases with the resolution.
#
# Runs (`n` = 1 / spacing):
# - uniform: n = 20, 30, 40, 80 (`uniform_n<n>`),
# - refined with resolution ratio 2: outside n, inside 2n, for n = 20, 30, 40, 80
#   (`refined_n<n>_<2n>`). The box [0.25, 0.65] × [0.20, 0.60] (`tgv.box_min/max`) is
#   refined. It is off-center and not symmetric to the vortices.
# Run from coarse to fine and evaluate after each level. Stop if the refined error is
# more than 10% above the uniform run with the outside spacing.
#
# Fair start of all runs (cf. Adami et al. 2013): the simulation runs from `-t_relax` to
# 0 to relax the perturbed lattice (after the refinement startup, if refined). At t = 0,
# velocity and pressure are set to the exact solution at the relaxed positions.
# Without this, only the refined runs start relaxed (the startup shifts the particles),
# while uniform runs lose energy to the shifting during the relaxation, and the startup
# leaves a velocity error of about 3% in the refined runs.
# See `dev/debug_tgv/README.md` on `refinement/debug-tgv` for the setup choices:
# `ViscosityMorris` (`ViscosityAdami` over-dissipates between particles of different
# mass) and `epsilon=1e-6` (0.01 under-dissipates about 0.7% at every resolution).
#
# Shifting of the refined runs: setting I of S1 (`dev/debug_shift/README.md` on
# `refinement/debug-shift`). The refinement shift is Eq. 15 of Haftu et al., converged
# (`pst_equilibrium=false`, θ = 0.5, 100 iterations, `conserve_momentum=true`). The PST of
# the time integration uses the neighbor weights of Eq. 15 with Sun's tensile term
# (`haftu_density=1`, `haftu_tensile_term=false`) and has no momentum equation term. The earlier
# `pst_equilibrium=true` moved the particles to an arrangement away from uniform density,
# which caused the error that didn't converge. The uniform runs keep the default PST of the
# example (`ConsistentShiftingSun2019(; sound_speed_factor=0.1)`).
# Known limitation: the mean velocity still drifts (the average pressure term of EDAC isn't
# antisymmetric either); `conserve_momentum` removes only the part of Eq. 37 (I, n = 40:
# L2 at t = 1 1.068 -> 0.950%, with the drift removed by hand 0.749%).
#
# `split_velocity_gradient=true` in the refined runs: the new particles of a split get the
# velocity v + (∇v) δ at their position instead of the velocity of the split particle.
# `--gradient=off` turns it off (prefix `nograd_`, for the comparison only).
#
# Profiles: `debug` (n = 20, short), `full` (thesis), `check` (n = 40 with the settings of
# `full`, to compare the setup with the S1 runs before the final runs).

include(joinpath(@__DIR__, "..", "common", "harness.jl"))
include(joinpath(@__DIR__, "tgv_quantities.jl"))

using PointNeighbors: FullGridCellList

example = joinpath(examples_dir(), "fluid", "taylor_green_vortex_2d_refinement.jl")

const split_velocity_gradient = !("--gradient=off" in ARGS)

if is_full_profile() || experiment_profile() == "check"
    levels = is_full_profile() ? [20, 30, 40, 80] : [40]
    t_relax = 0.2
    t_end = 1.0
    snapshot_times = [0.25, 0.5, 0.75, 1.0]
    snapshot_resolution = 0.005
else
    levels = [20]
    t_relax = 0.05
    t_end = 0.25
    snapshot_times = [0.25]
    snapshot_resolution = 0.02
end
# A multiple of the snapshot times and of `t_relax`, so that t = 0 is a sample
postprocess_dt = 0.025

# Grading between neighboring levels (C_r in Haftu et al.). With 1.05 (the example),
# the transition is about 22-25 outside spacings wide, so there are no coarse particles
# left at n = 20 and 40. 1.2 is the value of the other refinement examples.
refinement_spacing_ratio = 1.2

const reynolds_number = 100.0
const sound_speed = 10.0
const U = 1.0
tgv = TaylorGreenVortex(; U, reynolds_number)
nu = U / reynolds_number

# The smoothing length factor of the example (with the quintic spline kernel)
smoothing_length_factor = 1.0

# The time step limit (Eq. 31 in Haftu et al.) from the smallest smoothing length.
# Note that the example writes `smoothing_length / 4 * (sound_speed + U)`, which is
# h (c + U) / 4 instead of h / (4 (c + U)), so its CFL limit is never active there.
function dt_max(min_spacing)
    h = smoothing_length_factor * min_spacing
    return min(h / (4 * (sound_speed + U)), h^2 / (8 * nu))
end

function refinement(min_spacing, max_spacing)
    box_logic = (system, particle, v, u, semi) -> begin
        position = TrixiParticles.current_coords(u, system, particle)
        return in_box(tgv, position) ? min_spacing : max_spacing
    end

    # θ and the number of iterations: the package defaults, as in E2 (the shift has to
    # converge; θ = 1 with 20 iterations was 8.5% worse in E2's box). `conserve_momentum`:
    # the velocity correction of Eq. 37 doesn't conserve momentum, which makes the mean
    # velocity drift in the periodic box; the option removes its net momentum (only
    # correct without inflow and outflow, so E1 only).
    shifting_technique = ShiftingHaftu(; theta=0.5, max_iterations=100,
                                       pst_equilibrium=false, conserve_momentum=true)

    return ParticleRefinement(; spacing_ratio=refinement_spacing_ratio,
                              smoothing_length_factor, min_spacing, max_spacing,
                              reference_density=1.0, shifting_technique,
                              split_velocity_gradient,
                              refinement_criteria=(SolutionRefinementCriterion(box_logic),))
end

# The PST of the time integration. The sound speed factor is the one of the example (0.1 as
# a `Float64`, not the `Float32` default of `ConsistentShiftingSun2019`).
function particle_shifting(refined)
    refined || return ConsistentShiftingSun2019(; sound_speed_factor=0.1)

    # Setting I
    return ConsistentShiftingSun2019(; sound_speed_factor=0.1, haftu_density=1.0,
                                     haftu_tensile_term=false,
                                     momentum_equation_term=nothing)
end

# Serial update of the NHS, since the parallel update makes refined runs differ from run
# to run
function neighborhood_search()
    min_corner = [0.0, 0.0]
    max_corner = [1.0, 1.0]
    return GridNeighborhoodSearch{2}(; update_strategy=SerialUpdate(),
                                     periodic_box=PeriodicBox(; min_corner, max_corner),
                                     cell_list=FullGridCellList(; min_corner, max_corner,
                                                                max_points_per_cell=400))
end

"""
    reset_to_exact_solution(tgv)

Callback that sets velocity and pressure of all active particles to the exact solution
at t = 0 (the end of the relaxation) at their current positions. Changing `u` in a
`DiscreteCallback` marks it as modified, so the next step evaluates the derivative again.
"""
function reset_to_exact_solution(tgv)
    done = Ref(false)

    condition(u, t, integrator) = !done[] && abs(t) < 1e-12

    function affect!(integrator)
        semi = integrator.p.semi
        system = semi.systems[1]
        v = TrixiParticles.wrap_v(integrator.u.x[1], system, semi)
        u = TrixiParticles.wrap_u(integrator.u.x[2], system, semi)
        # EDAC stores the pressure in the last row of `v`
        pressure_row = size(v, 1)

        for particle in TrixiParticles.each_active_particle(system)
            x = TrixiParticles.current_coords(u, system, particle)
            v_exact = exact_velocity(tgv, x, 0.0)
            v[1, particle] = v_exact[1]
            v[2, particle] = v_exact[2]
            v[pressure_row, particle] = exact_pressure(tgv, x, 0.0)
        end

        done[] = true

        return integrator
    end

    initialize(cb, u, t, integrator) = TrixiParticles.SciMLBase.add_tstop!(integrator, 0.0)

    return TrixiParticles.SciMLBase.DiscreteCallback(condition, affect!; initialize,
                                                     save_positions=(false, false))
end

function run_tgv(run_name; particle_spacing, min_spacing, refined)
    output_directory = results_directory(@__DIR__, run_name)
    quantities = merge(tgv_quantities(tgv),
                       grid_snapshot_quantity(tgv, output_directory, snapshot_times;
                                              resolution=snapshot_resolution))

    info_callback = InfoCallback(interval=is_full_profile() ? 1000 : 100)

    overrides = (; tspan=(-t_relax, t_end), particle_spacing, dt_max=dt_max(min_spacing),
                 smoothing_length_factor,
                 viscosity=ViscosityMorris(; nu, epsilon=1e-6),
                 shifting_technique=particle_shifting(refined),
                 nhs=neighborhood_search(),
                 refinement=refined ? refinement(min_spacing, particle_spacing) : nothing,
                 refinement_callback=refined ? ParticleRefinementCallback(interval=10) :
                                     nothing,
                 # The whole box at `min_spacing`, twice, is always enough
                 n_buffer_particles=refined ? ceil(Int, 2 / min_spacing^2) : nothing,
                 # The example has no slot for an extra callback before the
                 # `PostprocessCallback`, so that the sample at t = 0 is after the reset
                 info_callback=TrixiParticles.SciMLBase.CallbackSet(reset_to_exact_solution(tgv),
                                                                    info_callback))

    parameters = Dict("particle_spacing" => particle_spacing, "min_spacing" => min_spacing,
                      "max_spacing" => particle_spacing, "refined" => refined,
                      "resolution_ratio" => particle_spacing / min_spacing,
                      "refinement_spacing_ratio" => refinement_spacing_ratio,
                      "t_relax" => t_relax, "box_min" => collect(tgv.box_min),
                      "box_max" => collect(tgv.box_max),
                      "shifting" => refined ? "I" : "default",
                      "split_velocity_gradient" => refined && split_velocity_gradient)

    run_case(@__DIR__, run_name, example; overrides, quantities, postprocess_dt,
             callback_variable=:pp_callback, parameters)
end

# `nograd_` only for the comparison with `--gradient=off`
refined_prefix = split_velocity_gradient ? "" : "nograd_"

for n in levels
    run_tgv("uniform_n$n"; particle_spacing=1 / n, min_spacing=1 / n, refined=false)
    run_tgv("$(refined_prefix)refined_n$(n)_$(2n)"; particle_spacing=1 / n,
            min_spacing=1 / (2n), refined=true)
end

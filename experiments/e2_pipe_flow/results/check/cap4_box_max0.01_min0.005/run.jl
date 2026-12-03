# E2: plane Poiseuille flow, the error that refinement adds with walls and open boundaries.
#
#   julia --project=run -t 8 experiments/e2_pipe_flow/run.jl            # debug profile
#   julia --project=run -t 8 experiments/e2_pipe_flow/run.jl --full     # thesis results
#   ... --full --only=uniform                                           # a part of the sweep
#   ... --full --only=box_                                              # the box series
#
# The example `poiseuille_flow_2d_refinement.jl` (parabolic inflow and initial condition,
# mean velocity 1, Re = U_mean H / ν = 100, `SummationDensity`, Lastiwka open boundaries).
# Runs:
# - uniform series (`uniform_dx<Δx>`): `particle_spacing` = Δx without refinement, walls and
#   open boundaries at Δx. The levels of the refined series and twice the coarsest level, so
#   that every refined run has a uniform run at its fine and at its coarse spacing.
# - series refined at the walls (`refined_max<2Δx>_min<Δx>`, study A, resolution ratio 2,
#   and study B, ratios 2 and 4 at `max_spacing` = 0.02): walls and open boundaries at
#   `min_spacing`. The fluid next to them and in the end boxes x < 0.15 and x > 0.85 is
#   refined, so only the core of the channel is coarse. The runs start with the whole fluid
#   at `min_spacing`, and the startup merges the particles in the core: when they start at
#   `max_spacing`, the particles at the walls are split into seven particles with 4/7 of
#   their mass, which are too heavy to merge again (see `LIMITATIONS.md` on
#   `refinement/debug-poiseuille`).
# - box series (`box_max<2Δx>_min<Δx>`, resolution ratio 2): walls, open boundaries and the
#   fluid at `max_spacing`, and only the fluid in the box |x - L/2| < 0.2, |y - H/2| < 0.08 is
#   refined to `min_spacing` (the setup of the time box E2 and of S1, `coarsebc=true` of
#   `dev/debug_poiseuille/variants.jl`). The transition is inside the channel, away from
#   walls and open boundaries, so this is the clean measurement of the transition.
#
# Settings (all runs): `ViscosityMorris` with `epsilon=1e-6` (`ViscosityAdami` dissipates too
# much between particles of different masses, and `epsilon=0.01` too little at every
# resolution), `HexagonalSplitting` (the default), `SerialUpdate` (with `ParallelUpdate`, the
# order of the particles in a cell depends on the threads, which changes splits and merges).
# Refined runs only:
# - setting I of S1 (`dev/debug_shift/README.md` on `refinement/debug-shift`): the
#   refinement shift with Eq. 15 of Haftu et al. (`pst_equilibrium=false`), converged, and
#   the PST of the time integration with the neighbor weights of Eq. 15, Sun's tensile term
#   and no momentum equation term. The uniform runs keep the default PST of the example.
# - `split_velocity_gradient=true`: the new particles of a split get the velocity at their
#   position from the velocity gradient instead of copying the velocity of the particle that
#   is split. `--gradient=off` turns it off (prefix `nograd_`, for comparisons only).
#
# Every run also writes `x_profile.csv` (the error per x bin over the steady-state window),
# since the error builds up along the channel (hand-off of the interface study, 2026-12-01).
#
# Profiles: `debug` (short), `full` (thesis), `check` (box 0.01 / 0.005 and its uniform bound
# at 0.01, with the settings of `full`, to compare the setup with S1's box runs).

include(joinpath(@__DIR__, "..", "common", "harness.jl"))
include(joinpath(@__DIR__, "poiseuille.jl"))

example = joinpath(examples_dir(), "fluid", "poiseuille_flow_2d_refinement.jl")

const profile = experiment_profile()

if profile in ("full", "check")
    # Fine spacings of the refined runs, coarse to fine
    levels = profile == "full" ? [0.02, 0.01, 0.005, 0.0025] : Float64[]
    box_levels = profile == "full" ? [0.01, 0.005, 0.0025] : [0.005]
    study_b_max_spacing = profile == "full" ? 0.02 : nothing
    study_b_ratios = [2, 4]
    tspan = (0.0, 3.0)
    # The pressure is noisy, so average over many samples
    postprocess_dt = 0.01
    snapshot_times = [2.0, 2.25, 2.5, 2.75, 3.0]
    n_profile_points = 80
else
    levels = [0.04, 0.02]
    box_levels = [0.02]
    study_b_max_spacing = 0.04
    study_b_ratios = [2]
    tspan = (0.0, 0.2)
    postprocess_dt = 0.02
    snapshot_times = [0.1, 0.2]
    n_profile_points = 40
end

const split_velocity_gradient = !("--gradient=off" in ARGS)

# The refinement shift: the package defaults θ = 0.5 and 100 iterations, as in E1 (θ = 1 with
# 20 iterations was 8.5% worse in the box at 0.01, `dev/debug_poiseuille/jobs_s1_e2_theta.txt`
# on `refinement/debug-shift`). `conserve_momentum` stays off: it assumes a constant total
# momentum, which is wrong with inflow and outflow.
const shift_theta = 0.5
const shift_iterations = 100
refinement_shift() = ShiftingHaftu(; theta=shift_theta, max_iterations=shift_iterations,
                                   pst_equilibrium=false)

const reynolds_number = 100.0
const fluid_density = 1000.0
const U_mean = 1.0
const channel_height = 0.4
const channel_length = 1.0
const kinematic_viscosity = U_mean * channel_height / reynolds_number

flow = PoiseuilleFlow(; H=channel_height, L=channel_length, U_mean, kinematic_viscosity,
                      density=fluid_density, region=(0.2, 0.8))

# x positions of the profiles
stations = [0.25, 0.5, 0.75]

# The refined box of the box series
const box_half_size = (0.2, 0.08)

# The PST of the time integration: setting I for refined runs, the default for uniform runs
function particle_shifting(refined)
    refined || return ParticleShiftingTechnique()

    return ParticleShiftingTechnique(; haftu_density=fluid_density,
                                     haftu_tensile_term=false,
                                     momentum_equation_term=nothing)
end

function initial_tank(spacing)
    domain_size = (channel_length, channel_height)

    return RectangularTank(spacing, domain_size, domain_size, fluid_density; n_layers=4,
                           velocity=pos -> exact_velocity(flow, pos),
                           pressure=pos -> exact_pressure(flow, pos),
                           faces=(false, false, true, true), coordinates_eltype=Float64)
end

# The overrides of the example for the box series: everything at `max_spacing` except the
# fluid in the box, which is refined to `min_spacing`
function box_overrides(min_spacing, max_spacing)
    box = (system, particle, v, u, semi) -> begin
        x = TrixiParticles.current_coords(u, system, particle)
        in_box = abs(x[1] - channel_length / 2) < box_half_size[1] &&
                 abs(x[2] - channel_height / 2) < box_half_size[2]
        return in_box ? min_spacing : max_spacing
    end

    refinement = ParticleRefinement(; spacing_ratio=1.2, min_spacing, max_spacing,
                                    smoothing_length_factor=1.5,
                                    reference_density=fluid_density,
                                    refinement_criteria=(SpatialRefinementCriterion(),
                                                         SolutionRefinementCriterion(box)),
                                    splitting_pattern=HexagonalSplitting(),
                                    shifting_technique=refinement_shift(),
                                    split_velocity_gradient)

    # `min_spacing` of the example is the spacing of the walls and open boundaries
    return (; pipe=initial_tank(max_spacing), min_spacing=max_spacing, refinement,
            open_boundary_layers=6,
            n_buffer_particles=2 * ceil(Int, channel_length * channel_height /
                                             min_spacing^2),
            max_points_per_cell=400)
end

# `case`: :uniform, :walls or :box
function run_poiseuille(run_name; min_spacing, resolution_ratio, case)
    refined = case != :uniform
    refined && !split_velocity_gradient && (run_name = "nograd_" * run_name)

    output_directory = results_directory(@__DIR__, run_name)
    quantities = merge(poiseuille_quantities(flow),
                       profile_snapshot_quantity(flow, output_directory, snapshot_times;
                                                 stations, n_points=n_profile_points,
                                                 n_points_centerline=2 * n_profile_points),
                       x_profile_quantity(flow, output_directory;
                                          t_start=first(snapshot_times)))

    max_spacing = resolution_ratio * min_spacing

    overrides = (; tspan, channel_height, channel_length, reynolds_number, fluid_density,
                 mean_velocity=U_mean, particle_spacing=max_spacing, resolution_ratio,
                 viscosity=ViscosityMorris(nu=kinematic_viscosity, epsilon=1e-6),
                 particle_shifting_technique=particle_shifting(refined),
                 update_strategy=SerialUpdate(),
                 info_callback=InfoCallback(interval=is_full_profile() ? 1000 : 50))

    if case == :uniform
        overrides = merge(overrides, (; refinement=nothing, refinement_callback=nothing))
    elseif case == :walls
        # The fluid starts at `min_spacing`, the walls as in the example
        overrides = merge(overrides,
                          (; pipe=initial_tank(min_spacing),
                           refinement_shifting=refinement_shift(), split_velocity_gradient))
    else
        overrides = merge(overrides, box_overrides(min_spacing, max_spacing))
    end

    parameters = Dict("min_spacing" => min_spacing, "max_spacing" => max_spacing,
                      "refined" => refined, "resolution_ratio" => resolution_ratio,
                      "case" => string(case), "boundary" => "lastiwka",
                      "settings" => "final", "splitting" => refined ? "hexagonal" : "none",
                      "shifting" => refined ? "I" : "default",
                      "shift_theta" => shift_theta, "shift_iterations" => shift_iterations,
                      "split_velocity_gradient" => refined && split_velocity_gradient,
                      "initial_spacing" => case == :walls ? min_spacing : max_spacing,
                      "reynolds_number" => reynolds_number,
                      "U_max" => flow.U_max, "dpdx_exact" => -flow.G,
                      "region" => collect(flow.region), "stations" => stations)
    case == :box && (parameters["box_half_size"] = collect(box_half_size))

    run_case(@__DIR__, run_name, example; overrides, quantities, postprocess_dt,
             parameters)
end

# Uniform series: the coarse and fine spacings of all refined runs
uniform_levels = sort(unique(vcat([2 * dx for dx in levels], levels,
                                  [2 * dx for dx in box_levels], box_levels)); rev=true)
for dx in uniform_levels
    run_poiseuille("uniform_dx$(dx)"; min_spacing=dx, resolution_ratio=1, case=:uniform)
end

# Series refined at the walls, study A and study B. Some pairs appear in both studies, so
# collect the unique pairs (min_spacing, resolution_ratio).
pairs_a = [(dx, 2) for dx in levels]
pairs_b = isnothing(study_b_max_spacing) ? Tuple{Float64, Int}[] :
          [(study_b_max_spacing / ratio, ratio) for ratio in study_b_ratios]

for (min_spacing, resolution_ratio) in unique(vcat(pairs_a, pairs_b))
    run_poiseuille("refined_max$(resolution_ratio * min_spacing)_min$(min_spacing)";
                   min_spacing, resolution_ratio, case=:walls)
end

# Box series
for dx in box_levels
    run_poiseuille("box_max$(2 * dx)_min$(dx)"; min_spacing=dx, resolution_ratio=2,
                   case=:box)
end

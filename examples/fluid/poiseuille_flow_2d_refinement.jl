# ==========================================================================================
# 2D Plane Poiseuille Flow with Particle Refinement
#
# Channel flow between no-slip walls with a parabolic inflow velocity and a prescribed
# outflow pressure. The particles at the walls, the inflow and the outflow are refined,
# the core of the channel is coarse.
#
# The inflow velocity and the initial condition are the exact steady solution, so there is
# no entrance length, and the exact solution holds in the whole channel:
#   u(y) = 4 u_max y (H - y) / H^2,  v = 0,  p(x) = 8 μ u_max (L - x) / H^2
# ==========================================================================================

using TrixiParticles
using OrdinaryDiffEqLowStorageRK

# ==========================================================================================
# ==== Resolution
channel_height = 0.4
channel_length = 1.0

# Spacing of the coarse particles, and ratio to the spacing of the fine particles
particle_spacing = channel_height / 20
resolution_ratio = 2

max_spacing = particle_spacing
min_spacing = particle_spacing / resolution_ratio

# Make sure that the kernel support of fluid particles at a boundary is always fully sampled
boundary_layers = 4

# Make sure that the kernel support of fluid particles at an open boundary is always
# fully sampled. The zones must be at least two compact supports of the coarse particles wide.
open_boundary_layers = 6 * resolution_ratio

# ==========================================================================================
# ==== Experiment Setup
tspan = (0.0, 3.0)

domain_size = (channel_length, channel_height)
open_boundary_size = (min_spacing * open_boundary_layers, channel_height)

flow_direction = [1.0, 0.0]

fluid_density = 1000.0
reynolds_number = 100
mean_velocity = 1.0
max_velocity = 1.5 * mean_velocity

kinematic_viscosity = mean_velocity * channel_height / reynolds_number
sound_speed = 10 * max_velocity

# Exact solution. `let` makes sure that the functions are type-stable.
exact_velocity = let u_max = max_velocity, H = channel_height
    pos -> SVector(4 * u_max * pos[2] * (H - pos[2]) / H^2, 0.0)
end

exact_pressure = let H = channel_height, L = channel_length,
                     pressure_gradient = 8 * fluid_density * kinematic_viscosity *
                                         max_velocity / channel_height^2

    pos -> pressure_gradient * (L - pos[1])
end

# The walls and the open boundaries have the minimum spacing of the refinement.
# They hold the fluid next to them at this spacing.
pipe = RectangularTank(particle_spacing, domain_size, domain_size, fluid_density;
                       n_layers=boundary_layers, velocity=exact_velocity,
                       pressure=exact_pressure, faces=(false, false, true, true),
                       coordinates_eltype=Float64, spacing_ratio=resolution_ratio)

inlet = RectangularTank(min_spacing, open_boundary_size, open_boundary_size, fluid_density;
                        n_layers=boundary_layers, velocity=exact_velocity,
                        pressure=exact_pressure,
                        min_coordinates=(-open_boundary_layers * min_spacing, 0.0),
                        faces=(false, false, true, true), coordinates_eltype=Float64)

outlet = RectangularTank(min_spacing, open_boundary_size, open_boundary_size, fluid_density;
                         n_layers=boundary_layers, velocity=exact_velocity,
                         pressure=exact_pressure, min_coordinates=(channel_length, 0.0),
                         faces=(false, false, true, true), coordinates_eltype=Float64)

# Twice the number of particles when the whole channel is at `min_spacing`
n_buffer_particles = 2 * ceil(Int, channel_length * channel_height / min_spacing^2)

# ==========================================================================================
# ==== Fluid
smoothing_length_ratio = 1.5
smoothing_length = smoothing_length_ratio * particle_spacing
smoothing_kernel = WendlandC2Kernel{2}()

# With `ContinuityDensity`, EDAC has no mechanism that corrects density errors,
# so the density of single particles can drift without bound
fluid_density_calculator = SummationDensity()

viscosity = ViscosityAdami(nu=kinematic_viscosity)

# ==========================================================================================
# ==== Refinement
# Refine `min_spacing` next to the walls and open boundaries (the spatial criterion), and
# in boxes at both ends of the channel, so that all particles that enter and leave the
# channel are fine
end_box_length = 0.15

end_box_logic = let x_min = end_box_length, x_max = channel_length - end_box_length,
                    fine = min_spacing, coarse = max_spacing

    (system, particle, v, u, semi) -> begin
        x = TrixiParticles.current_coords(u, system, particle)[1]
        return x_min < x < x_max ? coarse : fine
    end
end

refinement_criteria = (SpatialRefinementCriterion(),
                       SolutionRefinementCriterion(end_box_logic))

# Largest ratio of the target spacings of neighboring particles.
# With 1.2, it takes `log(2) / log(1.2) ≈ 4` neighborhoods to grade from
# `min_spacing` to `max_spacing = 2 * min_spacing`.
grading_ratio = 1.2

splitting_pattern = HexagonalSplitting()
refinement_shifting = ShiftingHaftu()
# With `true`, the new particles of a split get the velocity at their position from the
# velocity gradient instead of copying the velocity of the particle that is split
split_velocity_gradient = false

refinement = ParticleRefinement(; spacing_ratio=grading_ratio,
                                min_spacing, max_spacing,
                                smoothing_length_factor=smoothing_length_ratio,
                                reference_density=fluid_density,
                                splitting_pattern, refinement_shifting=refinement_shifting,
                                refinement_criteria, split_velocity_gradient)

# Shifting of the time integration (a separate variable, since `trixi_include` would replace
# every keyword `shifting_technique`, also the one of the refinement)
particle_shifting_technique = ParticleShiftingTechnique()

fluid_system = EntropicallyDampedSPHSystem(pipe.fluid; smoothing_kernel,
                                           smoothing_length, sound_speed, viscosity,
                                           density_calculator=fluid_density_calculator,
                                           shifting_technique=particle_shifting_technique,
                                           buffer_size=n_buffer_particles,
                                           particle_refinement=refinement)

# ==========================================================================================
# ==== Open Boundary
open_boundary_model = BoundaryModelCharacteristicsLastiwka()

inflow_velocity = let exact_velocity = exact_velocity
    (pos, t) -> exact_velocity(pos)
end

# Prescribe the density in the open boundaries. Extrapolating it from the fluid
# is unstable when particles of different masses enter the boundary zones.
#
# `average_inflow_velocity=true` (the default) replaces the parabolic inflow velocity
# of the Lastiwka model by its mean value
inflow = BoundaryZone(; boundary_face=([0.0, 0.0], [0.0, channel_height]),
                      face_normal=flow_direction, open_boundary_layers,
                      density=fluid_density, particle_spacing=min_spacing,
                      reference_density=fluid_density, reference_pressure=nothing,
                      reference_velocity=inflow_velocity,
                      initial_condition=inlet.fluid, boundary_type=InFlow(),
                      average_inflow_velocity=false)

outflow = BoundaryZone(;
                       boundary_face=([channel_length, 0.0],
                                      [channel_length, channel_height]),
                       face_normal=(-flow_direction), open_boundary_layers,
                       density=fluid_density, particle_spacing=min_spacing,
                       reference_density=fluid_density, reference_pressure=0.0,
                       reference_velocity=nothing,
                       initial_condition=outlet.fluid, boundary_type=OutFlow())

open_boundary = OpenBoundarySystem(inflow, outflow; fluid_system,
                                   boundary_model=open_boundary_model,
                                   buffer_size=n_buffer_particles)

# ==========================================================================================
# ==== Boundary
wall = union(pipe.boundary, inlet.boundary, outlet.boundary)
min_smoothing_length = smoothing_length_ratio * min_spacing

boundary_model = BoundaryModelDummyParticles(wall.density, wall.mass,
                                             AdamiPressureExtrapolation(), smoothing_kernel,
                                             min_smoothing_length; viscosity)

boundary_system = WallBoundarySystem(wall, boundary_model)

# ==========================================================================================
# ==== Simulation
padding = 4 * smoothing_length
min_corner = minimum(wall.coordinates .- padding, dims=2)
max_corner = maximum(wall.coordinates .+ padding, dims=2)

# The cells have the size of the compact support of the coarse particles, so they can hold
# many more fine wall and open boundary particles than the default capacity of 100.
# The factor 7 is the number of particles that replace a split particle.
compact_support = TrixiParticles.compact_support(smoothing_kernel, smoothing_length)
max_points_per_cell = max(100, 7 * ceil(Int, compact_support / min_spacing)^2)

nhs = GridNeighborhoodSearch{2}(; cell_list=FullGridCellList(; min_corner, max_corner,
                                                             max_points_per_cell),
                                update_strategy=ParallelUpdate())

semi = Semidiscretization(fluid_system, open_boundary, boundary_system,
                          neighborhood_search=nhs,
                          parallelization_backend=PolyesterBackend())

ode = semidiscretize(semi, tspan)

info_callback = InfoCallback(interval=100)
saving_callback = SolutionSavingCallback(dt=0.02, prefix="")

extra_callback = nothing

refinement_callback = ParticleRefinementCallback(interval=10)

callbacks = CallbackSet(info_callback, saving_callback, UpdateCallback(), extra_callback,
                        refinement_callback)

sol = solve(ode, RDPK3SpFSAL35(),
            abstol=1e-5, # Default abstol is 1e-6 (may need to be tuned to prevent boundary penetration)
            reltol=1e-3, # Default reltol is 1e-3 (may need to be tuned to prevent boundary penetration)
            dtmax=1e-2, # Limit stepsize to prevent crashing
            save_everystep=false, callback=callbacks);

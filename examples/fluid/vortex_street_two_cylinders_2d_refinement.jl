# ==========================================================================================
# 2D Flow Past Two Cylinders Side by Side with Particle Refinement
#
# Two stationary cylinders of diameter D side by side across the flow, with the
# center-to-center spacing S = `gap_ratio` * D, at Re = 100 (Haftu et al. 2023, section 5.1,
# after Kang 2003 and Bao et al. 2013, who use S = 1.2D, 1.5D and 4D). The wake depends on
# the spacing: a single bluff-body wake at S = 1.2D, an irregular flip-flopping gap flow at
# S = 1.5D and two anti-phase synchronized vortex streets at S = 4D.
#
# Setup as in `vortex_street_2d_refinement.jl`: the walls and the open boundaries have the
# coarse resolution, only the cylinders have the fine resolution. The fluid is refined near
# the cylinders (spatial criterion) and in the wakes, where the vorticity is large
# (vorticity criterion).
# ==========================================================================================

using TrixiParticles
using OrdinaryDiffEqLowStorageRK

# ==========================================================================================
# ==== Resolution
cylinder_diameter = 0.1

# Coarse resolution of the free stream
particle_spacing_factor = 0.2
particle_spacing = particle_spacing_factor * cylinder_diameter

spacing_ratio = 2
min_spacing = particle_spacing / spacing_ratio
# This needs to equal the particle spacing, else we need
# to set the search radius in the nhs based on this max spacing!
max_spacing = particle_spacing

# Make sure that the kernel support of fluid particles at a boundary is always fully sampled
boundary_layers = 4

# Make sure that the kernel support of fluid particles at an open boundary is always
# fully sampled
open_boundary_layers = 8

# ==========================================================================================
# ==== Experiment Setup
tspan = (0.0, 4.0)

# Center-to-center spacing of the cylinders in multiples of the diameter
gap_ratio = 1.5

# A small domain for a fast runtime. Haftu et al. use 75 D x 60 D with the cylinders
# 25 D behind the inflow.
domain_size = (20 * cylinder_diameter, 15 * cylinder_diameter)
cylinder_x = 5 * cylinder_diameter

flow_direction = SVector(1.0, 0.0)
reynolds_number = 100
const prescribed_velocity = 1.0
fluid_density = 1000.0
# The flow through the gap between the cylinders is faster than the free stream
v_max = 1.5
sound_speed = 10 * v_max

pipe = RectangularTank(particle_spacing, domain_size, domain_size, fluid_density;
                       n_layers=boundary_layers,
                       velocity=prescribed_velocity * flow_direction,
                       faces=(false, false, true, true),
                       coordinates_eltype=Float64)

open_boundary_size = (particle_spacing * open_boundary_layers, domain_size[2])

min_coords_inlet = (-open_boundary_layers * particle_spacing, 0.0)
inlet = RectangularTank(particle_spacing, open_boundary_size, open_boundary_size,
                        fluid_density; n_layers=boundary_layers,
                        velocity=prescribed_velocity * flow_direction,
                        min_coordinates=min_coords_inlet,
                        faces=(false, false, true, true),
                        coordinates_eltype=Float64)

min_coords_outlet = (pipe.fluid_size[1], 0.0)
outlet = RectangularTank(particle_spacing, open_boundary_size, open_boundary_size,
                         fluid_density; n_layers=boundary_layers,
                         velocity=prescribed_velocity * flow_direction,
                         min_coordinates=min_coords_outlet,
                         faces=(false, false, true, true),
                         coordinates_eltype=Float64)

# The cylinders are symmetric to the center line of the channel
cylinder_spacing = gap_ratio * cylinder_diameter
center_upper = (cylinder_x, domain_size[2] / 2 + cylinder_spacing / 2)
center_lower = (cylinder_x, domain_size[2] / 2 - cylinder_spacing / 2)

cylinder_upper = SphereShape(min_spacing, cylinder_diameter / 2, center_upper,
                             fluid_density; sphere_type=RoundSphere())
cylinder_lower = SphereShape(min_spacing, cylinder_diameter / 2, center_lower,
                             fluid_density; sphere_type=RoundSphere())

fluid = setdiff(pipe.fluid, cylinder_upper, cylinder_lower)

NDIMS = ndims(fluid)

n_buffer_particles = 10 * inlet.n_particles_per_dimension[2]^(NDIMS - 1)

# ==========================================================================================
# ==== Fluid
smoothing_length_ratio = 1.5
smoothing_length = smoothing_length_ratio * particle_spacing
min_smoothing_length = smoothing_length_ratio * min_spacing
smoothing_kernel = WendlandC2Kernel{NDIMS}()

# The summation density is bound to the particle positions, so that the density of
# particles in the recirculation zones can't drift (see `vortex_street_2d_refinement.jl`)
fluid_density_calculator = SummationDensity()

kinematic_viscosity = prescribed_velocity * cylinder_diameter / reynolds_number
viscosity = ViscosityAdami(nu=kinematic_viscosity)

# ==========================================================================================
# ==== Refinement
spatial_criterion = SpatialRefinementCriterion()

# Refine the wakes, where the vorticity exceeds 20 % of the largest vorticity
# (see `vortex_street_2d_refinement.jl`)
vorticity_criterion = VorticityRefinementCriterion(; relative_threshold=0.2,
                                                   flow_direction)

refinement_criteria = (spatial_criterion, vorticity_criterion)

# Two wakes
n_buffer_refinement_particles = 10000
n_buffer_particles += n_buffer_refinement_particles

refinement_shifting = TrixiParticles.ShiftingHaftu()

refinement = ParticleRefinement(; spacing_ratio=1.2,
                                min_spacing, max_spacing,
                                smoothing_length_factor=smoothing_length_ratio,
                                reference_density=fluid_density,
                                refinement_criteria,
                                refinement_shifting=refinement_shifting)

fluid_shifting_technique = ParticleShiftingTechnique()

fluid_system = EntropicallyDampedSPHSystem(fluid; smoothing_kernel,
                                           smoothing_length, sound_speed, viscosity,
                                           density_calculator=fluid_density_calculator,
                                           shifting_technique=fluid_shifting_technique,
                                           buffer_size=n_buffer_particles,
                                           particle_refinement=refinement)

# ==========================================================================================
# ==== Open Boundary
open_boundary_model = BoundaryModelCharacteristicsLastiwka()

# Prescribe the density in the open boundaries. Extrapolating it from the fluid
# is unstable when particles of different masses enter the boundary zones.
face_in = ([0.0, 0.0], [0.0, domain_size[2]])
inflow = BoundaryZone(; boundary_face=face_in, face_normal=flow_direction,
                      open_boundary_layers, density=fluid_density,
                      particle_spacing=particle_spacing,
                      reference_density=fluid_density,
                      reference_velocity=prescribed_velocity * flow_direction,
                      initial_condition=inlet.fluid, boundary_type=InFlow())

face_out = ([min_coords_outlet[1], 0.0], [min_coords_outlet[1], domain_size[2]])
outflow = BoundaryZone(; boundary_face=face_out, face_normal=(-flow_direction),
                       open_boundary_layers, density=fluid_density,
                       particle_spacing=particle_spacing,
                       reference_density=fluid_density,
                       reference_pressure=0.0,
                       initial_condition=outlet.fluid, boundary_type=OutFlow())

open_boundary = OpenBoundarySystem(inflow, outflow; fluid_system,
                                   boundary_model=open_boundary_model,
                                   buffer_size=n_buffer_particles)

# ==========================================================================================
# ==== Boundary
state_equation = nothing

# Free-slip boundary condition for the walls
wall = union(pipe.boundary, inlet.boundary, outlet.boundary)
boundary_model_wall = BoundaryModelDummyParticles(wall.density, wall.mass,
                                                  AdamiPressureExtrapolation(),
                                                  smoothing_kernel, smoothing_length;
                                                  state_equation)
boundary_system_wall = WallBoundarySystem(wall, boundary_model_wall)

# No-slip boundary condition for the cylinders, one system each, so that the force on each
# cylinder can be computed. The cylinders have the minimum spacing, so they use the
# smoothing length of this spacing.
function cylinder_system(cylinder)
    boundary_model = BoundaryModelDummyParticles(cylinder.density, cylinder.mass,
                                                 AdamiPressureExtrapolation(),
                                                 smoothing_kernel, min_smoothing_length;
                                                 state_equation, viscosity)
    return WallBoundarySystem(cylinder, boundary_model)
end

boundary_system_upper = cylinder_system(cylinder_upper)
boundary_system_lower = cylinder_system(cylinder_lower)

# ==========================================================================================
# ==== Simulation
padding = 4 * smoothing_length
min_corner = minimum(wall.coordinates .- padding, dims=2)
max_corner = maximum(wall.coordinates .+ padding, dims=2)

nhs = GridNeighborhoodSearch{NDIMS}(; cell_list=FullGridCellList(; min_corner, max_corner),
                                    update_strategy=ParallelUpdate())

semi = Semidiscretization(fluid_system, open_boundary, boundary_system_wall,
                          boundary_system_upper, boundary_system_lower;
                          neighborhood_search=nhs,
                          parallelization_backend=PolyesterBackend())

ode = semidiscretize(semi, tspan)

info_callback = InfoCallback(interval=100)
saving_callback = SolutionSavingCallback(dt=0.02, prefix="")

extra_callback = nothing

# Builds the graded spacing field before the first time step,
# then refines every 10 time steps
refinement_callback = ParticleRefinementCallback(interval=10)

callbacks = CallbackSet(info_callback, saving_callback, UpdateCallback(), extra_callback,
                        refinement_callback)

sol = solve(ode, RDPK3SpFSAL35(),
            abstol=1e-5, # May need tuning to prevent boundary penetration
            reltol=1e-3, # May need tuning to prevent boundary penetration
            dtmax=1e-2, # Limit stepsize to prevent crashing
            save_everystep=false, callback=callbacks);

# ==========================================================================================
# 2D Flow Past Two Cylinders Side by Side with Particle Refinement (TreeNHS + GPU)
#
# Reproduces the setup of Haftu et al. (2023), Section 5.1 / Figure 6 (after Kang 2003 and
# Bao et al. 2013): two stationary cylinders of diameter D = 1 m side by side at Re = 100
# with center-to-center spacing S = `gap_ratio` * D:
#   - (a) S = 1.2D: single bluff-body wake
#   - (b) S = 1.5D: irregular flip-flopping gap flow
#   - (c) S = 4.0D: two anti-phase synchronized vortex streets (default)
#
# Uses the thesis numerical setup (EDAC, SummationDensity, ViscosityMorris with ε = 1e-6,
# Setting I shifting, HexagonalSplitting, spatial refinement criterion) with
# `TreeNeighborhoodSearch` (`TreeCellList`, no `GridNeighborhoodSearch`),
# and is GPU-compatible (`CUDABackend()`).
#
# Run on GPU:
#   julia --project=run -t 8 -e 'using TrixiParticles, CUDA;
#       trixi_include("validation/vortex_street_two_cylinders_2d_refinement/validation_vortex_street_two_cylinders_2d_refinement.jl",
#                     gap_ratio=4.0,
#                     parallelization_backend=CUDABackend())'
# ==========================================================================================

using TrixiParticles
using TrixiParticles: SVector
using OrdinaryDiffEqLowStorageRK
using CSV
using DataFrames

const TP = TrixiParticles

# ==========================================================================================
# ==== Overridable Parameters (Haftu et al. Fig. 6, case (c) default)
# ==========================================================================================
gap_ratio = 4.0                     # 1.2 (case a), 1.5 (case b), 4.0 (case c, default)
cylinder_diameter = 1.0             # D = 1 m
reynolds_number = 100.0
prescribed_velocity = 1.0
fluid_density = 1000.0
v_max = 1.5                         # Gap flow is faster than free stream
sound_speed = 10 * v_max

domain_size = (75 * cylinder_diameter, 60 * cylinder_diameter)
cylinder_x = 25 * cylinder_diameter

min_spacing = 0.01 * cylinder_diameter   # D / Δx_min = 100
max_spacing = 0.5 * cylinder_diameter    # D / Δx_max = 2

spacing_ratio = 1.12
use_vorticity_criterion = false     # Spatial-only refinement, matching Fig. 6
split_velocity_gradient = false

boundary_layers = 10
open_boundary_layers = 10
cylinder_layers = 10                # Hollow cylinder rings when thinner than D/2

tspan = (0.0, 250.0)

# Set to `CUDABackend()` for GPU execution
parallelization_backend = PolyesterBackend()
update_strategy = ParallelUpdate()

# TreeNHS configuration (no GridNeighborhoodSearch)
tree_max_level = nothing            # Defaults to ceil(Int, log2(max_spacing / min_spacing))
tree_max_points_per_cell = 12_000
n_buffer_refinement_particles = 100_000

saving_dt = 10.0
postprocess_dt = 0.05
snapshot_times = [250.0]
output_directory = "out_two_cylinders_S$(gap_ratio)"

# To restart, pass the VTU files of one output time, in the order of the systems:
# `fluid_1`, `open_boundary_1`, `boundary_1` (walls), `boundary_2` (upper cylinder)
# and `boundary_3` (lower cylinder). Use a new `output_directory`.
restart_with = nothing

# The output files of a restarted simulation are numbered from 0 again
if !isnothing(restart_with) &&
   any(file -> abspath(dirname(file)) == abspath(output_directory), restart_with)
    throw(ArgumentError("restarting into the directory of the restart files would " *
                        "overwrite them, use a different `output_directory`"))
end

# ==========================================================================================
# ==== Geometry & Initial Conditions
# ==========================================================================================
flow_direction = SVector(1.0, 0.0)
kinematic_viscosity = prescribed_velocity * cylinder_diameter / reynolds_number

smoothing_length_ratio = 1.5
smoothing_length = smoothing_length_ratio * max_spacing
min_smoothing_length = smoothing_length_ratio * min_spacing

pipe = RectangularTank(max_spacing, domain_size, domain_size, fluid_density;
                       n_layers=boundary_layers,
                       velocity=prescribed_velocity * flow_direction,
                       faces=(false, false, true, true),
                       coordinates_eltype=Float64)

open_boundary_size = (max_spacing * open_boundary_layers, domain_size[2])

min_coords_inlet = (-open_boundary_layers * max_spacing, 0.0)
inlet = RectangularTank(max_spacing, open_boundary_size, open_boundary_size,
                        fluid_density; n_layers=boundary_layers,
                        velocity=prescribed_velocity * flow_direction,
                        min_coordinates=min_coords_inlet,
                        faces=(false, false, true, true),
                        coordinates_eltype=Float64)

min_coords_outlet = (pipe.fluid_size[1], 0.0)
outlet = RectangularTank(max_spacing, open_boundary_size, open_boundary_size,
                         fluid_density; n_layers=boundary_layers,
                         velocity=prescribed_velocity * flow_direction,
                         min_coordinates=min_coords_outlet,
                         faces=(false, false, true, true),
                         coordinates_eltype=Float64)

# Two stationary cylinders symmetric around y = H / 2
cylinder_spacing = gap_ratio * cylinder_diameter
center_upper = (cylinder_x, domain_size[2] / 2 + cylinder_spacing / 2)
center_lower = (cylinder_x, domain_size[2] / 2 - cylinder_spacing / 2)
centers = (center_upper, center_lower)

function create_cylinder(center, min_spacing, diameter, density, layers)
    radius = diameter / 2
    if layers * min_spacing < radius - sqrt(eps())
        return SphereShape(min_spacing, radius, center, density;
                           sphere_type=RoundSphere(), n_layers=layers,
                           layer_outwards=false)
    end
    return SphereShape(min_spacing, radius, center, density; sphere_type=RoundSphere())
end

cylinder_upper = create_cylinder(center_upper, min_spacing, cylinder_diameter,
                                 fluid_density, cylinder_layers)
cylinder_lower = create_cylinder(center_lower, min_spacing, cylinder_diameter,
                                 fluid_density, cylinder_layers)

# Concentric fluid rings around each cylinder (clamped to half the gap so rings don't overlap)
function rings_fluid(box_fluid, spacing, radius, centers, density; ring_thickness,
                     velocity)
    distance = minimum(TP.norm(SVector(c1) - SVector(c2))
                       for c1 in centers, c2 in centers if c1 != c2)
    half_gap = (distance - 2 * radius) / 2
    n_layers = min(round(Int, ring_thickness / spacing),
                   floor(Int, half_gap / spacing + sqrt(eps())))

    if n_layers < 1
        disks = [SphereShape(spacing, radius, center, density;
                             sphere_type=RoundSphere()) for center in centers]
        return setdiff(box_fluid, disks...)
    end

    rings = [SphereShape(spacing, radius, center, density;
                         sphere_type=RoundSphere(), n_layers, layer_outwards=true,
                         velocity)
             for center in centers]
    disks = [SphereShape(spacing, radius + n_layers * spacing, center,
                         density; sphere_type=RoundSphere()) for center in centers]

    return union(rings..., setdiff(box_fluid, disks...))
end

fluid = rings_fluid(pipe.fluid, max_spacing, cylinder_diameter / 2, centers,
                    fluid_density; ring_thickness=cylinder_diameter / 2,
                    velocity=prescribed_velocity * flow_direction)

NDIMS = ndims(fluid)
n_buffer_particles = 10 * inlet.n_particles_per_dimension[2]^(NDIMS - 1) +
                     n_buffer_refinement_particles

# ==========================================================================================
# ==== Fluid, Refinement, Open Boundaries & Walls
# ==========================================================================================
smoothing_kernel = WendlandC2Kernel{NDIMS}()
fluid_density_calculator = SummationDensity()
viscosity = ViscosityMorris(nu=kinematic_viscosity, epsilon=1e-6)

spatial_criterion = SpatialRefinementCriterion()
vorticity_criterion = VorticityRefinementCriterion(; relative_threshold=0.2,
                                                   flow_direction)
refinement_criteria = use_vorticity_criterion ?
                      (spatial_criterion, vorticity_criterion) : (spatial_criterion,)

refinement_shifting = ShiftingHaftu(; theta=1.0, max_iterations=20, pst_equilibrium=false)
refinement = ParticleRefinement(; spacing_ratio,
                                min_spacing, max_spacing,
                                smoothing_length_factor=smoothing_length_ratio,
                                reference_density=fluid_density,
                                refinement_criteria,
                                splitting_pattern=HexagonalSplitting(),
                                shifting_technique=refinement_shifting,
                                split_velocity_gradient)

# Setting I shifting
fluid_shifting_technique = ParticleShiftingTechnique(; momentum_equation_term=nothing,
                                                     haftu_density=fluid_density,
                                                     haftu_tensile_term=false)

fluid_system = EntropicallyDampedSPHSystem(fluid; smoothing_kernel,
                                           smoothing_length, sound_speed, viscosity,
                                           density_calculator=fluid_density_calculator,
                                           shifting_technique=fluid_shifting_technique,
                                           buffer_size=n_buffer_particles,
                                           particle_refinement=refinement)

open_boundary_model = BoundaryModelCharacteristicsLastiwka()

face_in = ([0.0, 0.0], [0.0, domain_size[2]])
inflow = BoundaryZone(; boundary_face=face_in, face_normal=flow_direction,
                      open_boundary_layers, density=fluid_density,
                      particle_spacing=max_spacing,
                      reference_density=fluid_density,
                      reference_velocity=prescribed_velocity * flow_direction,
                      initial_condition=inlet.fluid, boundary_type=InFlow())

face_out = ([min_coords_outlet[1], 0.0], [min_coords_outlet[1], domain_size[2]])
outflow = BoundaryZone(; boundary_face=face_out, face_normal=(-flow_direction),
                       open_boundary_layers, density=fluid_density,
                       particle_spacing=max_spacing,
                       reference_density=fluid_density,
                       reference_pressure=0.0,
                       initial_condition=outlet.fluid, boundary_type=OutFlow())

open_boundary = OpenBoundarySystem(inflow, outflow; fluid_system,
                                   boundary_model=open_boundary_model,
                                   buffer_size=n_buffer_particles)

# Free-slip top/bottom walls
state_equation = nothing
wall = union(pipe.boundary, inlet.boundary, outlet.boundary)
boundary_model_wall = BoundaryModelDummyParticles(wall.density, wall.mass,
                                                  AdamiPressureExtrapolation(),
                                                  smoothing_kernel, smoothing_length;
                                                  state_equation)
boundary_system_wall = WallBoundarySystem(wall, boundary_model_wall)

# No-slip cylinders (one system each for individual Cd/Cl)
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
# ==== Tree Neighborhood Search & Semidiscretization
# ==========================================================================================
padding = 4 * smoothing_length
min_corner = Tuple(minimum(wall.coordinates .- padding, dims=2))
max_corner = Tuple(maximum(wall.coordinates .+ padding, dims=2))

cell_list = TP.PointNeighbors.TreeCellList(; min_corner, max_corner,
                                           max_level=tree_max_level,
                                           max_points_per_cell=tree_max_points_per_cell)
nhs = TP.TreeNeighborhoodSearch{NDIMS}(; cell_list, update_strategy)

semi = Semidiscretization(fluid_system, open_boundary, boundary_system_wall,
                          boundary_system_upper, boundary_system_lower;
                          neighborhood_search=nhs,
                          parallelization_backend)

ode = semidiscretize(semi, tspan; restart_with)

# ==========================================================================================
# ==== Postprocessing (CPU via PostprocessCallback)
# ==========================================================================================
function wall_force(fluid_system::EntropicallyDampedSPHSystem, wall_system,
                    v_ode, u_ode, semi)
    v_fluid = TP.wrap_v(v_ode, fluid_system, semi)
    u_fluid = TP.wrap_u(u_ode, fluid_system, semi)
    v_wall = TP.wrap_v(v_ode, wall_system, semi)
    u_wall = TP.wrap_u(u_ode, wall_system, semi)

    ELTYPE = eltype(fluid_system)
    (; sound_speed) = fluid_system

    dv_total = zeros(ELTYPE, NDIMS, TP.nparticles(fluid_system))
    dv_viscous = zeros(ELTYPE, NDIMS, TP.nparticles(fluid_system))

    system_coords = TP.current_coordinates(u_fluid, fluid_system)
    neighbor_coords = TP.current_coordinates(u_wall, wall_system)
    h = TP.initial_smoothing_length(fluid_system)

    TP.foreach_symmetric_point_neighbor(fluid_system, wall_system,
                                        system_coords, neighbor_coords, semi;
                                        points=TP.each_integrated_particle(fluid_system)) do particle,
                                                                                             neighbor,
                                                                                             pos_diff,
                                                                                             distance
        TP.skip_zero_distance(fluid_system) && distance < TP.almostzero(h) && return

        grad_kernel = TP.symmetric_kernel_grad(fluid_system, wall_system,
                                               pos_diff, distance, particle, neighbor)

        rho_a = TP.current_density(v_fluid, fluid_system, particle)
        rho_b = TP.current_density(v_wall, wall_system, neighbor)
        v_a = TP.current_velocity(v_fluid, fluid_system, particle)
        v_b = TP.current_velocity(v_wall, wall_system, neighbor)
        p_a = TP.current_pressure(v_fluid, fluid_system, particle)
        p_b = TP.current_pressure(v_wall, wall_system, neighbor)
        m_a = TP.hydrodynamic_mass(fluid_system, particle)
        m_b = TP.hydrodynamic_mass(wall_system, neighbor)

        beta_a = TP.get_beta(fluid_system, particle)
        beta_b = TP.get_beta(wall_system, neighbor)
        dv_pressure = TP.pressure_acceleration_variable_h(fluid_system, wall_system,
                                                          particle, neighbor, m_a, m_b,
                                                          p_a / beta_a, p_b / beta_b,
                                                          rho_a, rho_b, pos_diff, distance,
                                                          grad_kernel,
                                                          fluid_system.correction)
        dv_visc = TP.add_dv_viscosity(zero(v_a), fluid_system, wall_system,
                                      v_fluid, v_wall, particle, neighbor,
                                      pos_diff, distance, sound_speed,
                                      m_a, m_b, rho_a, rho_b, v_a, v_b, grad_kernel)

        for i in 1:NDIMS
            dv_total[i, particle] += dv_pressure[i] + dv_visc[i]
            dv_viscous[i, particle] += dv_visc[i]
        end
    end

    total = zero(SVector{NDIMS, ELTYPE})
    viscous = zero(SVector{NDIMS, ELTYPE})
    for particle in TP.each_integrated_particle(fluid_system)
        m_a = TP.hydrodynamic_mass(fluid_system, particle)
        total -= m_a * SVector{NDIMS}(view(dv_total, :, particle))
        viscous -= m_a * SVector{NDIMS}(view(dv_viscous, :, particle))
    end

    return (; total, pressure=total - viscous, viscous)
end

function make_cylinder_force_quantities(fluid_index, wall_index)
    force_scaling = 2 / (fluid_density * prescribed_velocity^2 * cylinder_diameter)
    last_force = Ref{Any}((NaN, nothing))

    function force(v_ode, u_ode, semi, t)
        if last_force[][1] != t
            f = wall_force(semi.systems[fluid_index], semi.systems[wall_index],
                           v_ode, u_ode, semi)
            last_force[] = (t, f)
        end
        return last_force[][2]
    end

    function coefficient(part, component)
        return function (system, dv_ode, du_ode, v_ode, u_ode, semi, t)
            TP.system_indices(system, semi) == fluid_index || return nothing
            return force_scaling *
                   getproperty(force(v_ode, u_ode, semi, t), part)[component]
        end
    end

    return (; cd=coefficient(:total, 1), cl=coefficient(:total, 2),
            cd_pressure=coefficient(:pressure, 1), cl_pressure=coefficient(:pressure, 2),
            cd_viscous=coefficient(:viscous, 1), cl_viscous=coefficient(:viscous, 2))
end

upper_forces = make_cylinder_force_quantities(1, 4)
lower_forces = make_cylinder_force_quantities(1, 5)

n_particles(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing
function n_particles(system::TP.AbstractFluidSystem,
                     dv_ode, du_ode, v_ode, u_ode, semi, t)
    return length(TP.each_active_particle(system))
end

total_mass(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing
function total_mass(system::TP.AbstractFluidSystem,
                    dv_ode, du_ode, v_ode, u_ode, semi, t)
    return sum(particle -> TP.hydrodynamic_mass(system, particle),
               TP.each_active_particle(system))
end

# Fastest fluid particle, to check the assumption `v_max` behind `sound_speed`
max_velocity(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing
function max_velocity(system::TP.AbstractFluidSystem,
                      dv_ode, du_ode, v_ode, u_ode, semi, t)
    v = TP.wrap_v(v_ode, system, semi)
    return maximum(particle -> TP.norm(TP.current_velocity(v, system, particle)),
                   TP.each_active_particle(system))
end

average_density(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing
function average_density(system::TP.AbstractFluidSystem,
                         dv_ode, du_ode, v_ode, u_ode, semi, t)
    return TP.avg_density(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
end

wall_time = let start_time = Ref{UInt64}(0)
    w(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing
    function w(system::TP.AbstractFluidSystem,
               dv_ode, du_ode, v_ode, u_ode, semi, t)
        start_time[] == 0 && (start_time[] = time_ns())
        return (time_ns() - start_time[]) / 1e9
    end
    w
end

# Vorticity ω_a = Σ_b V_b ∇W_ab × (v_b - v_a) over all active fluid particles
function particle_vorticity(system, v_ode, u_ode, semi)
    v = TP.wrap_v(v_ode, system, semi)
    u = TP.wrap_u(u_ode, system, semi)
    coords = TP.current_coordinates(u, system)
    vorticity = zeros(TP.nparticles(system))

    TP.foreach_symmetric_point_neighbor(system, system, coords, coords, semi;
                                        points=TP.each_active_particle(system)) do particle,
                                                                                   neighbor,
                                                                                   pos_diff,
                                                                                   distance
        distance < sqrt(eps()) && return

        grad_kernel = TP.symmetric_kernel_grad(system, system, pos_diff, distance,
                                               particle, neighbor)
        volume_b = TP.hydrodynamic_mass(system, neighbor) /
                   TP.current_density(v, system, neighbor)
        v_diff = TP.current_velocity(v, system, neighbor) -
                 TP.current_velocity(v, system, particle)
        vorticity[particle] += volume_b *
                               (grad_kernel[1] * v_diff[2] - grad_kernel[2] * v_diff[1])
    end

    return vorticity
end

snapshot = let target_times = unique(vcat(Float64.(snapshot_times), [Float64(tspan[2])])),
    written = Set{Float64}()

    function snapshot(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        system isa TP.AbstractFluidSystem || return nothing
        idx = findfirst(ts -> isapprox(t, ts; atol=1e-8), target_times)
        isnothing(idx) && return nothing
        ts = target_times[idx]
        ts in written && return nothing
        push!(written, ts)

        v = TP.wrap_v(v_ode, system, semi)
        u = TP.wrap_u(u_ode, system, semi)
        particles = collect(TP.each_active_particle(system))
        vorticity = particle_vorticity(system, v_ode, u_ode, semi)

        coords = [TP.current_coords(u, system, particle) for particle in particles]
        velocity = [TP.current_velocity(v, system, particle) for particle in particles]
        particle_table = DataFrame(; x=getindex.(coords, 1), y=getindex.(coords, 2),
                                   vx=getindex.(velocity, 1), vy=getindex.(velocity, 2),
                                   p=[TP.current_pressure(v, system, particle)
                                      for particle in particles],
                                   mass=[TP.hydrodynamic_mass(system, particle)
                                         for particle in particles],
                                   h=[TP.smoothing_length(system, particle)
                                      for particle in particles],
                                   vorticity=vorticity[particles])

        mkpath(output_directory)
        suffix = "t$(round(t, digits=4)).csv"
        CSV.write(joinpath(output_directory, "particles_$suffix"), particle_table)

        return nothing
    end
end

# ==========================================================================================
# ==== Callbacks & Solve
# ==========================================================================================
info_callback = InfoCallback(interval=1000)
saving_callback = SolutionSavingCallback(; dt=saving_dt, prefix="", output_directory)
refinement_callback = ParticleRefinementCallback(interval=10)

pp_callback = PostprocessCallback(; dt=postprocess_dt, output_directory,
                                  filename="metrics", write_json=false,
                                  upper_cd=upper_forces.cd,
                                  upper_cl=upper_forces.cl,
                                  upper_cd_pressure=upper_forces.cd_pressure,
                                  upper_cl_pressure=upper_forces.cl_pressure,
                                  upper_cd_viscous=upper_forces.cd_viscous,
                                  upper_cl_viscous=upper_forces.cl_viscous,
                                  lower_cd=lower_forces.cd,
                                  lower_cl=lower_forces.cl,
                                  lower_cd_pressure=lower_forces.cd_pressure,
                                  lower_cl_pressure=lower_forces.cl_pressure,
                                  lower_cd_viscous=lower_forces.cd_viscous,
                                  lower_cl_viscous=lower_forces.cl_viscous,
                                  n_particles, total_mass, average_density, max_velocity,
                                  wall_time,
                                  snapshot)

# Save after the refinement, so that the first files contain the graded particles after the
# startup. A restart skips the startup, so it must not start from the initial condition.
callbacks = CallbackSet(info_callback, UpdateCallback(), refinement_callback,
                        saving_callback, pp_callback)

sol = solve(ode, RDPK3SpFSAL35(),
            abstol=1e-5,
            reltol=1e-3,
            dtmax=1e-1,
            save_everystep=false,
            callback=callbacks,
            maxiters=10^8);

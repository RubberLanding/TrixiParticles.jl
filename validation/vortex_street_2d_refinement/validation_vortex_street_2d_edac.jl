# Copy of the validation script of the upstream vortex street validation PR
# (trixi-framework/TrixiParticles.jl#1223, `validation/vortex_street_2d/
# validation_vortex_street_2d.jl` at `efaulhaber/TrixiParticles.jl@f8f6adf`), with the
# fluid model of the E3 experiments of the refinement thesis. Needs TrixiParticles at
# that commit.
#
# Differences to the PR's script:
# - EDAC (`EntropicallyDampedSPHSystem`) with `SummationDensity()` instead of WCSPH with
#   `ContinuityDensity()` and density diffusion,
# - `ViscosityMorris` instead of `ViscosityAdami`, for the fluid and the cylinder,
# - `BoundaryModelCharacteristicsLastiwka()` instead of `BoundaryModelMirroringTafuni`,
#   with true inflow and outflow zones (Lastiwka needs them) and the density prescribed
#   in both zones, as in E3,
# - no state equation for the wall and cylinder boundary models (EDAC has none),
# - Cd and Cl from the momentum exchange between the fluid and the cylinder
#   (`wall_force` below) instead of a `ThrustCalculator` on a clamped TLSPH cylinder.
#   The cylinder stays the example's `WallBoundarySystem`.
# Everything else, including the case (Re = 200, 25D x 20D, cylinder at 5D), the shifting
# technique, the time integration and the recorded quantities, is the PR's.
#
# Why not the `ThrustCalculator`: it computes the force from the fluid's
# `add_momentum_equation`, which for EDAC with a shifting technique subtracts the average
# pressure of the fluid particle's neighbors from both pressures
# (`average_pressure_reduction`, on by default with shifting). That pair force is not
# antisymmetric, and its wall share is not the force on the wall: the pressure drag comes
# out at about -0.1 instead of about 1. `wall_force` uses the plain pressures. For WCSPH,
# where the reduction doesn't exist, both agree to 1e-15.

using TrixiParticles
using TrixiParticles: SVector
using OrdinaryDiffEqLowStorageRK

tspan = (0.0, 20.0)

# In Tafuni et al. (2018), the resolution factor is `0.01` (d/dx = 100, 5M particles).
# `resolution_factor = 0.02` results in 1.3M particles. The default `0.05` results in
# 200k particles and much noisier results compared to Tafuni et al. (2018).
resolution_factor = 0.05

reynolds_number = 200
cylinder_diameter = 0.1

# Use the original domain size from Tafuni et al. (2018) instead of the smaller domain
# of the example.
domain_size = (25 * cylinder_diameter, 20 * cylinder_diameter)
open_boundary_model = BoundaryModelCharacteristicsLastiwka()

# The vortex shedding is chaotic, so the results depend on the order of the floating point
# operations. Use `SerialUpdate()` to obtain consistent results with multiple threads.
update_strategy = ParallelUpdate()

# Set this to a GPU backend like `CUDABackend()` to run the simulation on a GPU.
parallelization_backend = PolyesterBackend()

# As in the PR, we prescribe the pressure at the outlet in addition to the inflow
# velocity.
outlet_reference_pressure = 0.0

# Overrides that are shared by both `trixi_include` calls of the example below.
# Without a state equation, the boundary models of the wall and the cylinder are those
# for EDAC.
example_overrides = (; reynolds_number, open_boundary_model, outlet_reference_pressure,
                     update_strategy, particle_spacing_factor=resolution_factor,
                     domain_size, tspan, saving_callback=nothing, sol=nothing,
                     state_equation=nothing)

# Import variables into scope without running the simulation.
# The WCSPH fluid and its open boundary are not created, they are replaced below.
trixi_include(@__MODULE__, joinpath(examples_dir(), "fluid", "vortex_street_2d.jl");
              example_overrides..., fluid_system=nothing, open_boundary=nothing,
              ode=nothing, semi=nothing)

# ==========================================================================================
# ==== EDAC fluid with Lastiwka open boundaries
# `epsilon` as in E3; the default `0.01` regularizes `1 / r^2` more strongly.
viscosity = ViscosityMorris(nu=kinematic_viscosity, epsilon=1e-6)

fluid_system = EntropicallyDampedSPHSystem(fluid; smoothing_kernel, smoothing_length,
                                           sound_speed, viscosity,
                                           density_calculator=SummationDensity(),
                                           shifting_technique,
                                           buffer_size=n_buffer_particles)

# The Lastiwka model needs true inflow and outflow zones. The density is prescribed in
# both zones, as in E3.
inflow = BoundaryZone(; boundary_face=face_in, face_normal=flow_direction,
                      open_boundary_layers, density=fluid_density, particle_spacing,
                      reference_density=fluid_density,
                      reference_velocity=prescribed_velocity * flow_direction,
                      initial_condition=inlet.fluid, boundary_type=InFlow())

outflow = BoundaryZone(; boundary_face=face_out, face_normal=(-flow_direction),
                       open_boundary_layers, density=fluid_density, particle_spacing,
                       reference_density=fluid_density,
                       reference_pressure=outlet_reference_pressure,
                       initial_condition=outlet.fluid, boundary_type=OutFlow())

open_boundary = OpenBoundarySystem(inflow, outflow; fluid_system,
                                   boundary_model=open_boundary_model,
                                   buffer_size=n_buffer_particles)

# Set up the simulation with the EDAC fluid without running it. Overriding `viscosity`
# also gives the cylinder's boundary model the Morris viscosity (no-slip).
trixi_include(@__MODULE__, joinpath(examples_dir(), "fluid", "vortex_street_2d.jl");
              example_overrides..., parallelization_backend, viscosity, fluid_system,
              open_boundary)

# ==========================================================================================
# ==== Postprocessing
# The force of the fluid on the cylinder by momentum exchange: the pressure and viscous
# accelerations of the fluid particles due to the cylinder particles, as in `interact!`
# of the EDAC system, but with the plain pressures (see the header). By Newton's third
# law, the cylinder experiences the opposite force.
function wall_force(fluid_system::EntropicallyDampedSPHSystem, wall_system,
                    v_ode, u_ode, semi)
    TP = TrixiParticles
    v_fluid = TP.wrap_v(v_ode, fluid_system, semi)
    u_fluid = TP.wrap_u(u_ode, fluid_system, semi)
    v_wall = TP.wrap_v(v_ode, wall_system, semi)
    u_wall = TP.wrap_u(u_ode, wall_system, semi)

    NDIMS = ndims(fluid_system)
    ELTYPE = eltype(fluid_system)
    (; sound_speed, correction) = fluid_system

    dv = zeros(ELTYPE, NDIMS, TP.nparticles(fluid_system))

    system_coords = TP.current_coordinates(u_fluid, fluid_system)
    neighbor_coords = TP.current_coordinates(u_wall, wall_system)
    h = TP.initial_smoothing_length(fluid_system)

    TP.foreach_point_neighbor(fluid_system, wall_system, system_coords, neighbor_coords,
                              semi;
                              points=TP.each_integrated_particle(fluid_system)) do particle,
                                                                                   neighbor,
                                                                                   pos_diff,
                                                                                   distance
        # Same as in `interact!` of the EDAC system
        TP.skip_zero_distance(fluid_system) && distance < TP.almostzero(h) && return

        grad_kernel = TP.smoothing_kernel_grad(fluid_system, pos_diff, distance, particle)

        rho_a = TP.current_density(v_fluid, fluid_system, particle)
        rho_b = TP.current_density(v_wall, wall_system, neighbor)
        v_a = TP.current_velocity(v_fluid, fluid_system, particle)
        v_b = TP.current_velocity(v_wall, wall_system, neighbor)
        p_a = TP.current_pressure(v_fluid, fluid_system, particle)
        p_b = TP.neighbor_pressure(v_wall, wall_system, neighbor, p_a)
        m_a = TP.hydrodynamic_mass(fluid_system, particle)
        m_b = TP.hydrodynamic_mass(wall_system, neighbor)

        # Without `average_pressure(fluid_system, particle)` subtracted from `p_a`, `p_b`
        dv_particle = TP.pressure_acceleration(fluid_system, wall_system, particle,
                                               neighbor, m_a, m_b, p_a, p_b, rho_a, rho_b,
                                               pos_diff, distance, grad_kernel, correction)
        dv_particle = TP.add_dv_viscosity(dv_particle, fluid_system, wall_system,
                                          v_fluid, v_wall, particle, neighbor,
                                          pos_diff, distance, sound_speed,
                                          m_a, m_b, rho_a, rho_b, v_a, v_b, grad_kernel)

        for i in 1:NDIMS
            dv[i, particle] += dv_particle[i]
        end
    end

    force = zero(SVector{NDIMS, ELTYPE})
    for particle in TP.each_integrated_particle(fluid_system)
        m_a = TP.hydrodynamic_mass(fluid_system, particle)
        force -= m_a * SVector{NDIMS}(view(dv, :, particle))
    end

    return force
end

# The force coefficients are computed from the total hydrodynamic force on the cylinder,
# including pressure and viscous forces. They are recorded with the fluid system.
# The fluid is the first and the cylinder the last system in the semidiscretization.
# Drag and lift share one force computation per time.
let fluid_index = 1, cylinder_index = length(semi.systems),
    force_scaling = 2 / (fluid_density * prescribed_velocity^2 * cylinder_diameter),
    last_force = Ref{Any}((NaN, nothing))

    function cylinder_force(v_ode, u_ode, semi, t)
        if last_force[][1] != t
            force = wall_force(semi.systems[fluid_index], semi.systems[cylinder_index],
                               v_ode, u_ode, semi)
            last_force[] = (t, force)
        end

        return last_force[][2]
    end

    global function drag_coefficient(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        TrixiParticles.system_indices(system, semi) == fluid_index || return nothing

        return force_scaling * cylinder_force(v_ode, u_ode, semi, t)[1]
    end

    global function lift_coefficient(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
        TrixiParticles.system_indices(system, semi) == fluid_index || return nothing

        return force_scaling * cylinder_force(v_ode, u_ode, semi, t)[2]
    end
end

# The force coefficients are very noisy at low resolutions. A velocity sensor in the wake
# of the cylinder yields a much cleaner signal of the vortex shedding, so we additionally
# record the transverse velocity `v_y` at a single point on the wake centerline.
# On the centerline, `v_y` oscillates with the shedding frequency itself
# (whereas `v_x` oscillates with twice the shedding frequency).
velocity_sensor_point = [cylinder_center[1] + 2 * cylinder_diameter; cylinder_center[2];;]

# Only record the wake velocity for the fluid system.
wake_velocity_y(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing

let velocity_sensor_point = velocity_sensor_point
    global function wake_velocity_y(system::TrixiParticles.AbstractFluidSystem,
                                    dv_ode, du_ode, v_ode, u_ode, semi, t)
        values = interpolate_points(velocity_sensor_point, semi, system, v_ode, u_ode;
                                    cut_off_bnd=false)

        return values.velocity[2, 1]
    end
end

# Monitor the conservation of the fluid volume in the domain.
# Since all fluid particles have the same mass `m`, the particle count `N` is proportional
# to the total mass in the domain. The total volume of the fluid particles can be computed
# in postprocessing as `N * m / average_density`. This is exact up to the (negligible)
# difference between the harmonic and the arithmetic mean of the density.
function n_fluid_particles(system::TrixiParticles.AbstractFluidSystem,
                           dv_ode, du_ode, v_ode, u_ode, semi, t)
    return length(TrixiParticles.each_active_particle(system))
end

# Only record this quantity for the fluid system.
n_fluid_particles(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing

function average_density(system::TrixiParticles.AbstractFluidSystem,
                         dv_ode, du_ode, v_ode, u_ode, semi, t)
    return TrixiParticles.avg_density(system, dv_ode, du_ode, v_ode, u_ode, semi, t)
end

# Only record this quantity for the fluid system.
average_density(system, dv_ode, du_ode, v_ode, u_ode, semi, t) = nothing

# Tag the output file with the resolution, e.g. `validation_result_vortex_street_edac_20.json`
# for a particle spacing of `d/20`.
particles_per_diameter = round(Int, 1 / resolution_factor)
output_filename = "validation_result_vortex_street_edac_$(particles_per_diameter)"

pp_callback = PostprocessCallback(; dt=0.02,
                                  lift_coefficient, drag_coefficient, wake_velocity_y,
                                  n_fluid_particles, average_density,
                                  filename=output_filename,
                                  write_csv=false, write_file_interval=10)

# ==========================================================================================
# ==== Run the simulation
callbacks = CallbackSet(callbacks, pp_callback)

sol = solve(ode, RDPK3SpFSAL35(),
            abstol=1e-6, # May need tuning to prevent boundary penetration
            reltol=1e-4, # May need tuning to prevent boundary penetration
            save_everystep=false, callback=callbacks, maxiters=10^7);

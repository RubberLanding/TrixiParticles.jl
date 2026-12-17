@testset verbose=true "Deactivate Out of Bounds Particles" begin
    struct MockSystemOutOfBounds <: TrixiParticles.AbstractSystem{2}
        buffer::TrixiParticles.SystemBuffer
    end

    TrixiParticles.nparticles(system::MockSystemOutOfBounds) = length(system.buffer.active_particle)
    Base.eltype(system::MockSystemOutOfBounds) = Float64
    TrixiParticles.wrap_u(u_ode, ::MockSystemOutOfBounds, ::DummySemidiscretization) = u_ode
    TrixiParticles.wrap_v(v_ode, ::MockSystemOutOfBounds, ::DummySemidiscretization) = v_ode

    @testset "Particles Inside Bounds" begin
        # Setup: 5 particles, all inside bounds
        buffer = TrixiParticles.SystemBuffer(5, 0)
        system = MockSystemOutOfBounds(buffer)

        u = [-0.5 0.0 0.5 -0.8 0.8
             -0.5 -0.5 0.0 0.5 0.5]

        cell_list = TrixiParticles.FullGridCellList(; min_corner=(-1.0, -1.0),
                                                    max_corner=(1.0, 1.0),
                                                    search_radius=0.1)
        dummy_nhs = (; cell_size=0.1, n_cells=0, periodic_box=nothing, cell_list)
        semi = DummySemidiscretization()

        # All particles should remain active
        initial_count = count(buffer.active_particle)
        TrixiParticles.deactivate_out_of_bounds_particles!(system, buffer, dummy_nhs,
                                                           cell_list, u, u, semi)
        @test count(buffer.active_particle) == initial_count
    end

    @testset "Particles Outside Bounds" begin
        # Setup: 5 particles, some outside bounds
        buffer = TrixiParticles.SystemBuffer(5, 0)
        system = MockSystemOutOfBounds(buffer)

        # Particles 3 and 5 are outside the bounds
        u = [-0.5 0.0 2.0 -0.8 -2.0
             -0.5 -0.5 0.0 0.5 0.5]

        cell_list = TrixiParticles.FullGridCellList(; min_corner=(-1.0, -1.0),
                                                    max_corner=(1.0, 1.0),
                                                    search_radius=0.1)
        dummy_nhs = (; cell_size=0.1, n_cells=0, periodic_box=nothing, cell_list)
        semi = DummySemidiscretization()

        TrixiParticles.deactivate_out_of_bounds_particles!(system, buffer, dummy_nhs,
                                                           cell_list, u, u, semi)

        # Particles 3 and 5 should be deactivated
        @test buffer.active_particle[3] == false
        @test buffer.active_particle[5] == false
        # Others should still be active
        @test buffer.active_particle[1] == true
        @test buffer.active_particle[2] == true
        @test buffer.active_particle[4] == true

        @test TrixiParticles.each_active_particle(system, buffer) == [1, 2, 4]
    end

    @testset "Edge Cases" begin
        # Test the 1001//1000 padding logic
        buffer = TrixiParticles.SystemBuffer(3, 0)
        system = MockSystemOutOfBounds(buffer)

        # Particles directly at the boundaries (should remain active)
        u = [-1.0 1.0 0.0
             -1.0 1.0 0.0]

        cell_list = TrixiParticles.FullGridCellList(; min_corner=(-1.0, -1.0),
                                                    max_corner=(1.0, 1.0),
                                                    search_radius=0.1)
        dummy_nhs = (; cell_size=0.1, n_cells=0, periodic_box=nothing, cell_list)
        semi = DummySemidiscretization()

        TrixiParticles.deactivate_out_of_bounds_particles!(system, buffer, dummy_nhs,
                                                           cell_list, u, u, semi)

        # All should still be active
        @test all(buffer.active_particle)
    end
end

@testset verbose=true "Shared NHS of a Fluid is Updated Once" begin
    smoothing_kernel = WendlandC2Kernel{2}()
    smoothing_length = 0.12
    tank = RectangularTank(0.1, (0.5, 0.5), (1.0, 1.0), 1000.0; n_layers=3)
    state_equation = StateEquationCole(; sound_speed=10.0, reference_density=1000.0,
                                       exponent=7)
    fluid_system = WeaklyCompressibleSPHSystem(tank.fluid;
                                               density_calculator=SummationDensity(),
                                               state_equation, smoothing_kernel,
                                               smoothing_length)
    boundary_model = BoundaryModelDummyParticles(tank.boundary.density, tank.boundary.mass,
                                                 AdamiPressureExtrapolation(),
                                                 smoothing_kernel, smoothing_length;
                                                 state_equation)
    boundary_system = WallBoundarySystem(tank.boundary, boundary_model)

    cell_list = FullGridCellList(; min_corner=(-0.5, -0.5), max_corner=(1.5, 1.5))
    nhs = GridNeighborhoodSearch{2}(; cell_list, update_strategy=SerialUpdate())

    @testset "$(nameof(handler))" for handler in (SharedNHSHandler, PairsNHSHandler)
        semi_ = Semidiscretization(fluid_system, boundary_system; neighborhood_search=nhs,
                                   neighborhood_search_handler=handler,
                                   parallelization_backend=SerialBackend())
        ode = semidiscretize(semi_, (0.0, 0.1))
        (; semi) = ode.p
        _, u_ode = ode.u0.x
        fluid, boundary = semi.systems

        get_nhs(system,
                neighbor) = TrixiParticles.get_neighborhood_search(system,
                                                                   neighbor, semi)
        function is_updated(system, neighbor)
            nhs_ = get_nhs(system, neighbor)
            return TrixiParticles.is_updated_by_fluid(nhs_, system, neighbor, semi)
        end
        shared = get_nhs(boundary, fluid) === get_nhs(fluid, fluid)
        @test shared == (handler === SharedNHSHandler)

        # Only the other pairs with the NHS of the fluid skip the update
        @test is_updated(boundary, fluid) == shared
        @test !is_updated(fluid, fluid)
        @test !is_updated(fluid, boundary)
        @test !is_updated(boundary, boundary)

        # After moving the fluid, the boundary finds the fluid at its new position
        u_fluid = TrixiParticles.wrap_u(u_ode, fluid, semi)
        u_fluid[1, :] .+= 0.35
        TrixiParticles.update_nhs!(semi, u_ode)

        u_boundary = TrixiParticles.wrap_u(u_ode, boundary, semi)
        x_boundary = TrixiParticles.current_coordinates(u_boundary, boundary)
        x_fluid = TrixiParticles.current_coordinates(u_fluid, fluid)
        nhs_boundary_fluid = get_nhs(boundary, fluid)
        radius = PointNeighbors.search_radius(nhs_boundary_fluid)

        found = Set{Tuple{Int, Int}}()
        add_pair!(a, b, _, _) = push!(found, (a, b))
        PointNeighbors.foreach_point_neighbor(add_pair!, x_boundary, x_fluid,
                                              nhs_boundary_fluid;
                                              parallelization_backend=SerialBackend())
        expected = Set((a, b)
                       for a in axes(x_boundary, 2), b in axes(x_fluid, 2)
                       if sqrt(sum(abs2, x_boundary[:, a] - x_fluid[:, b])) <= radius)
        @test found == expected
    end
end

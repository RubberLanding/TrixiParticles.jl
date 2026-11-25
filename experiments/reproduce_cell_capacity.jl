# Reproduces `list is full` (cell capacity exceeded) in refined runs of E1 and E3.
#
#   julia --project=<env> -t 8 experiments/reproduce_cell_capacity.jl                # all cases
#   julia --project=<env> -t 8 experiments/reproduce_cell_capacity.jl e3_ratio4      # one case
#   ... e1_ratio8 capacity=5000      # with `max_points_per_cell=5000` in the template
#
# PointNeighbors has to check the cell capacity (registered 0.6.8 or newer, or the branch
# `local/tree-parallel-overflow-fix`, 3bef14f). Versions up to 0.6.7 and `ef/tree-parallel`
# (7aeb2f0) overflow silently: these cases then run, but with wrong neighbors. The script
# checks this first.
#
# Each case runs in its own process, up to `n_steps` time steps, and prints
# - whether it finished or where it failed (setup, refinement startup or time stepping),
# - for every neighborhood search of the semidiscretization: the capacity, the number of
#   particles in the fullest cell that PointNeighbors stored, and if the fullest cell is
#   at its capacity, `FULL`, i.e. this is the search that overflowed,
# - for the setup: the true number of particles in the fullest cell, counted from the
#   initial coordinates, independent of the capacity.
# Exit code of a single case: 0 = finished, 1 = `list is full`, 2 = another error.

using TrixiParticles
using OrdinaryDiffEqLowStorageRK

const TP = TrixiParticles
const PN = TP.PointNeighbors

const n_steps = 21

const CASES = ["e3_ratio2", "e3_ratio4", "e3_ratio8", "e1_ratio2", "e1_ratio4", "e1_ratio8"]

# PointNeighbors stores one more particle than the capacity if it does not check it
function check_point_neighbors()
    cells = PN.DynamicVectorOfVectors{Int32}(max_outer_length=2, max_inner_length=1)
    PN.resize!(cells, 2)
    # The call is inlined with `@inbounds` as in `push_cell!`
    push_twice!(cells) = (@inbounds PN.pushat!(cells, 1, 1); @inbounds PN.pushat!(cells, 1, 2))
    try
        push_twice!(cells)
    catch
        return
    end
    error("this PointNeighbors does not check the cell capacity, see the top of the script")
end

# The setups of `e1_tgv/run.jl` and `e3_vortex_street/run.jl` (D/Δx_min = 40)
function setup_case!(mod, case, capacity)
    example_name, overrides = if startswith(case, "e3_ratio")
        ratio = parse(Int, case[9:end])
        D = 0.1
        min_spacing = D / 40
        "vortex_street_2d_refinement.jl",
        (; tspan=(0.0, 1.0), particle_spacing=ratio * min_spacing, min_spacing,
         domain_size=(30D, 20D), cylinder_center=(10D, 10D), reynolds_number=100.0,
         n_buffer_refinement_particles=ceil(Int, 0.5 * 30D * 20D / min_spacing^2))
    elseif startswith(case, "e1_ratio")
        ratio = parse(Int, case[9:end])
        max_spacing = 0.05
        min_spacing = max_spacing / ratio
        h = min_spacing
        box = (system, particle, v, u, semi) -> begin
            x = TP.current_coords(u, system, particle)
            return all(xi -> 0.35 < xi < 0.65, x) ? min_spacing : max_spacing
        end
        refinement = ParticleRefinement(; spacing_ratio=1.2, smoothing_length_factor=1.0,
                                        min_spacing, max_spacing, reference_density=1.0,
                                        refinement_criteria=(SolutionRefinementCriterion(box),))
        "taylor_green_vortex_2d_refinement.jl",
        (; tspan=(0.0, 1.0), particle_spacing=max_spacing, refinement,
         n_buffer_particles=ceil(Int, 2 / min_spacing^2),
         dt_max=min(h / 44, h^2 / 0.08))
    else
        error("unknown case `$case`, choose from $(join(CASES, ", "))")
    end

    example = joinpath(examples_dir(), "fluid", example_name)
    # Everything up to `solve`, so that a failure in the setup can be told apart
    overrides = merge(overrides, (; saving_callback=nothing, info_callback=nothing,
                                  sol=nothing))
    if capacity > 0
        # Both examples create the template like this, with other corners
        overrides = merge(overrides, (; max_points_per_cell=capacity))
    end
    trixi_include_with_capacity(mod, example, capacity, overrides)

    return mod
end

# The examples do not have a keyword for the capacity. To pass one, include them twice: first
# only to get the `min_corner` and `max_corner` of the template.
function trixi_include_with_capacity(mod, example, capacity, overrides)
    overrides = Base.structdiff(overrides, NamedTuple{(:max_points_per_cell,)})
    if capacity == 0
        trixi_include(mod, example; overrides...)
        return
    end

    corners = Module()
    trixi_include(corners, example; overrides..., semi=nothing, ode=nothing)
    get_(name) = Base.invokelatest(getglobal, corners, name)
    min_corner, max_corner = get_(:min_corner), get_(:max_corner)
    periodic_box = Base.invokelatest(isdefined, corners, :periodic_box) ?
                   get_(:periodic_box) : nothing
    nhs = GridNeighborhoodSearch{2}(; periodic_box, update_strategy=ParallelUpdate(),
                                    cell_list=FullGridCellList(; min_corner, max_corner,
                                                               max_points_per_cell=capacity))
    trixi_include(mod, example; overrides..., nhs)
end

defined(mod, name) = Base.invokelatest(isdefined, mod, name)
value(mod, name) = Base.invokelatest(getglobal, mod, name)

# `list is full` can be wrapped in a `TaskFailedException` or `CompositeException`
is_full_error(e) = occursin("list is full", sprint(showerror, e))

function print_backtrace(bt)
    for frame in stacktrace(bt)
        file = string(frame.file)
        (occursin("TrixiParticles", file) || occursin("/src/", file)) || continue
        any(dir -> occursin(dir, file), ("refinement", "general", "callbacks", "cell_lists",
                                         "vector_of_vectors", "nhs_grid")) || continue
        println("    ", frame.func, " at ", join(splitpath(file)[max(1, end - 2):end], "/"),
                ":", frame.line)
    end
end

# The number of particles per cell, counted from the coordinates
function true_fullest(nhs, coords, particles)
    counts = Dict{Any, Int}()
    for p in particles
        x = TP.SVector{2}(coords[1, p], coords[2, p])
        all(isfinite, x) || continue
        cell = PN.cell_coords(x, nhs)
        counts[cell] = get(counts, cell, 0) + 1
    end

    return maximum(values(counts); init=0)
end

function print_searches(semi; count_initial)
    # The pairs with the same neighbor can share one search (`SharedNHSHandler`)
    printed = Set{UInt}()
    for (i, system) in enumerate(semi.systems), (j, neighbor) in enumerate(semi.systems)
        nhs = TP.get_neighborhood_search(system, neighbor, semi)
        (nhs isa PN.GridNeighborhoodSearch && PN.search_radius(nhs) > 0) || continue
        cells = nhs.cell_list.cells
        objectid(cells.lengths) in printed && continue
        push!(printed, objectid(cells.lengths))
        capacity = PN.max_points_per_cell(cells)
        # The lengths are only valid for the cells in use
        stored = maximum(view(cells.lengths, 1:length(cells)); init=0)
        line = "  $(i)→$(j) stores $(nameof(typeof(neighbor))): capacity $capacity, " *
               "fullest stored $stored"
        if count_initial
            coords = TP.initial_coordinates(neighbor)
            line *= ", fullest in the initial state " *
                    "$(true_fullest(nhs, coords, TP.each_active_particle(neighbor)))"
        end
        stored >= capacity && (line *= "   <-- FULL")
        println(line)
    end
end

function run_single(case, capacity)
    check_point_neighbors()
    println("== $case, capacity of the template: ", capacity == 0 ? "default (100)" : capacity)
    println("  TrixiParticles ", pkgdir(TrixiParticles), "\n  PointNeighbors ", pkgdir(PN))

    stage = "setup"
    mod = Module()
    semi = nothing
    try
        setup_case!(mod, case, capacity)
        semi = value(mod, :ode).p.semi
        stage = "refinement startup"
        # `init` runs the refinement startup of the callback
        alg = startswith(case, "e3") ? RDPK3SpFSAL35() : RDPK3SpFSAL49()
        integrator = init(value(mod, :ode), alg; abstol=1e-6, reltol=1e-3, dtmax=1e-4,
                          save_everystep=false, callback=value(mod, :callbacks))
        stage = "time stepping"
        for _ in 1:n_steps
            step!(integrator)
        end
    catch e
        full = is_full_error(e)
        if full
            println("  FAILED (list is full) during: $stage, called from")
        else
            println("  FAILED (other error) during: $stage: ",
                    first(sprint(showerror, e), 300))
        end
        print_backtrace(catch_backtrace())
        if isnothing(semi) && defined(mod, :semi)
            semi = value(mod, :semi)
        end
        if !isnothing(semi)
            println("  Searches (system→neighbor; FULL = overflowed):")
            print_searches(semi; count_initial=stage == "setup")
        end
        exit(full ? 1 : 2)
    end
    println("  OK: setup, startup and $n_steps steps")
    print_searches(semi; count_initial=false)
    exit(0)
end

function main(args)
    capacity = 0
    cases = String[]
    for arg in args
        startswith(arg, "capacity=") ? (capacity = parse(Int, arg[10:end])) : push!(cases, arg)
    end
    if length(cases) == 1
        run_single(only(cases), capacity)
    end

    # One process per case, since the threads may not recover from an error
    isempty(cases) && (cases = CASES)
    results = Pair{String, Int}[]
    for case in cases
        cmd = `$(Base.julia_cmd()) -t $(Threads.nthreads()) --project=$(Base.active_project()) $(abspath(@__FILE__)) $case capacity=$capacity`
        process = run(ignorestatus(cmd))
        push!(results, case => process.exitcode)
    end
    println("\nSummary:")
    for (case, code) in results
        println("  ", rpad(case, 12), get(Dict(0 => "ok", 1 => "LIST IS FULL", 2 => "other error"),
                                          code, "exit code $code"))
    end
end

main(ARGS)

struct ParticleRefinement{ELTYPE, RC, SP, SC}
    spacing_ratio           :: ELTYPE # Ratio between spacings of different refinement bands
    min_spacing             :: ELTYPE # The smallest particle spacing in the simulation
    max_spacing             :: ELTYPE # The largest particle spacing in the simulation
    smoothing_length_factor :: ELTYPE # Ratio between smoothing length and particle spacing
    reference_density       :: ELTYPE # Used to compute the particle spacing from the mass
    criteria                :: RC     # Tuple of refinement criteria
    splitting_pattern       :: SP
    max_mass_factor         :: ELTYPE # Particles above `max_mass_factor * m_ref` are split
    min_mass_factor         :: ELTYPE # Merge limit after splitting, see `merge_particles!`
    shifting_technique      :: SC     # Shifting after splitting and merging, see `shift_particles!`
    n_startup_rounds        :: Int    # Number of refinement rounds in `refinement_startup!`
    split_velocity_gradient :: Bool   # New particles get `v + (∇v) δ` instead of `v`
end

"""
    ParticleRefinement(; spacing_ratio, min_spacing, max_spacing, reference_density,
                       smoothing_length_factor=1.2,
                       refinement_criteria=SpatialRefinementCriterion(),
                       splitting_pattern=HexagonalSplitting(),
                       max_mass_factor=1.05, min_mass_factor=0.5,
                       shifting_technique=ShiftingHaftu(), n_startup_rounds,
                       split_velocity_gradient=false)

Adaptive particle refinement for fluid systems following
[Haftu et al. (2022)](@cite Haftu2022), to be passed as `particle_refinement` to an
[`EntropicallyDampedSPHSystem`](@ref) or a [`WeaklyCompressibleSPHSystem`](@ref).

Every particle has a target spacing between `min_spacing` and `max_spacing`.
The refinement criteria set the target spacing in some regions, and the target spacing of
all other particles is graded from there (Alg. 1 and 4 in Haftu et al.).
Particles that are too heavy for their target spacing are split, and light particles are
merged (Alg. 2 and 3). The particles are then shifted to a regular distribution, and
their smoothing lengths are computed from the masses of their neighbors (Eq. 35).
The mass of a particle with spacing `Δs` is `reference_density * Δs^ndims`.

Refinement is applied by the [`ParticleRefinementCallback`](@ref), which also builds the
graded particle distribution before the time integration starts.
The fluid system needs a `buffer_size`, since splitting activates buffer particles.

With a [`FullGridCellList`](@ref) or a `TreeCellList`, the cells of the
neighborhood searches that store the particles of a fluid with refinement hold many more
particles than without refinement, since the cell size is determined by the coarsest
particles. Therefore, the `max_points_per_cell` of these cell lists is increased
automatically to seven times the number of particles in a cell with a uniform distribution
at `min_spacing`.
A larger `max_points_per_cell` passed to the cell list is kept.

# Keywords
- `spacing_ratio`:           Largest ratio between the target spacings of neighboring
                             particles. The target spacing of a particle in a uniform
                             region grows by this factor per refinement call, up to
                             `max_spacing`.
- `min_spacing`:             Smallest target spacing.
- `max_spacing`:             Largest target spacing.
- `reference_density`:       Density that relates the mass of a particle to its spacing.
- `smoothing_length_factor`: Ratio between smoothing length and particle spacing.
- `refinement_criteria`:     A refinement criterion or a tuple of refinement criteria that
                             set the target spacing, see [`SpatialRefinementCriterion`](@ref)
                             and [`SolutionRefinementCriterion`](@ref).
- `splitting_pattern`:       Pattern for splitting a particle, see
                             [`HexagonalSplitting`](@ref) and [`TriangularSplitting`](@ref).
- `max_mass_factor`:         Particles heavier than `max_mass_factor` times the mass of
                             their target spacing are split.
- `min_mass_factor`:         After splitting, particles lighter than `min_mass_factor`
                             times the mass of their target spacing are merged.
- `shifting_technique`:      Shifting of the particles after splitting and merging, see
                             [`ShiftingHaftu`](@ref). With `nothing`, the particles are
                             not shifted, but their smoothing lengths are still updated.
- `n_startup_rounds`:        Number of refinement rounds before the time integration
                             starts. The default is three times the number of spacing
                             levels between `min_spacing` and `max_spacing`, and at least 3.
                             In the first rounds (at most a third of them), the smallest
                             target spacing is reduced in stages from `max_spacing` to
                             avoid creating many more particles than needed.
- `split_velocity_gradient`: With `false`, the new particles of a split copy the velocity
                             of the particle that is split, as in Haftu et al.
                             With `true`, a new particle at the offset `δ` from the
                             particle gets the velocity `v + (∇v) δ` with a first-order
                             consistent SPH gradient of the velocity of the fluid and
                             open boundary neighbors, which is exact for a linear
                             velocity field. With a symmetric splitting pattern like
                             [`HexagonalSplitting`](@ref), this conserves momentum.

!!! warning "Experimental Implementation"
    This is an experimental feature and may change in any future releases.
    It is only implemented in 2D. Corrections and `restart_with!` are not supported with
    particle refinement. A simulation with particle refinement can be restarted from its
    VTK files with `restart_with` in [`semidiscretize`](@ref).
"""
function ParticleRefinement(; spacing_ratio, min_spacing, max_spacing, reference_density,
                            smoothing_length_factor=1.2,
                            refinement_criteria=SpatialRefinementCriterion(),
                            splitting_pattern=HexagonalSplitting(),
                            max_mass_factor=1.05, min_mass_factor=0.5,
                            shifting_technique=ShiftingHaftu(),
                            n_startup_rounds=default_n_startup_rounds(spacing_ratio,
                                                                      min_spacing,
                                                                      max_spacing),
                            split_velocity_gradient=false)
    if !(refinement_criteria isa Tuple)
        refinement_criteria = (refinement_criteria,)
    end

    # The default factors are `Float64`, so promote them with the passed values.
    # The fluid system converts all values to its element type
    # (see `convert_refinement_eltype`).
    (spacing_ratio, min_spacing, max_spacing, smoothing_length_factor, reference_density,
     max_mass_factor,
     min_mass_factor) = promote(spacing_ratio, min_spacing, max_spacing,
                                smoothing_length_factor, reference_density,
                                max_mass_factor, min_mass_factor)

    return ParticleRefinement(spacing_ratio, min_spacing, max_spacing,
                              smoothing_length_factor, reference_density,
                              refinement_criteria, splitting_pattern, max_mass_factor,
                              min_mass_factor, shifting_technique, n_startup_rounds,
                              split_velocity_gradient)
end

# Convert all values of the refinement to the element type of the fluid system.
# Otherwise, the `Float64` defaults would turn `Float32` computations into
# `Float64` computations, which are slow or not supported on GPUs.
convert_refinement_eltype(::Nothing, ELTYPE) = nothing

function convert_refinement_eltype(refinement::ParticleRefinement, ELTYPE)
    (; spacing_ratio, min_spacing, max_spacing, smoothing_length_factor,
     reference_density, criteria, splitting_pattern, max_mass_factor, min_mass_factor,
     shifting_technique, n_startup_rounds, split_velocity_gradient) = refinement

    return ParticleRefinement(convert(ELTYPE, spacing_ratio), convert(ELTYPE, min_spacing),
                              convert(ELTYPE, max_spacing),
                              convert(ELTYPE, smoothing_length_factor),
                              convert(ELTYPE, reference_density), criteria,
                              convert_splitting_eltype(splitting_pattern, ELTYPE),
                              convert(ELTYPE, max_mass_factor),
                              convert(ELTYPE, min_mass_factor),
                              shifting_technique, n_startup_rounds,
                              split_velocity_gradient)
end

# The spacing changes by at most `spacing_ratio` per call of Alg. 1, so it takes
# `log(max_spacing / min_spacing) / log(spacing_ratio)` calls to build the full band.
# As in the reference code, use three times this number.
function default_n_startup_rounds(spacing_ratio, min_spacing, max_spacing)
    n_levels = ceil(Int, log(max_spacing / min_spacing) / log(spacing_ratio))

    return 3 * max(n_levels, 1)
end

# The largest smoothing length a particle can have with this refinement.
# Eq. 35 computes the smoothing length from the average mass of the neighbors.
# Particles above `max_mass_factor` times the reference mass are split, and the target
# spacing of the reference mass is at most `max_spacing`.
@inline function max_smoothing_length(system)
    (; max_spacing, max_mass_factor) = get_refinement(system)
    factor = root_ndims(max_mass_factor, Val(ndims(system)))

    return spacing_to_smoothing_length(system, factor * max_spacing)
end

# The smoothing length that determines the search radius of the neighborhood searches
@inline function search_smoothing_length(system)
    return search_smoothing_length(system, get_refinement(system))
end

@inline search_smoothing_length(system, ::Nothing) = initial_smoothing_length(system)

@inline function search_smoothing_length(system, refinement)
    # The initial particles can be coarser than `max_spacing`.
    # They are split in `refinement_startup!`.
    return max(initial_smoothing_length(system), max_smoothing_length(system))
end

# The cells of a neighborhood search that stores the particles of a fluid with refinement
# hold many more particles than the cells of a fluid without refinement. The cell size
# is the compact support of the largest smoothing length (see `search_smoothing_length`),
# but the cells can be filled with particles of the minimum spacing.
# Right after splitting, the new particles are even denser than a uniform distribution at
# the minimum spacing, until they are merged and shifted. Before splitting, a cell holds
# at most about as many particles as a uniform distribution at the minimum spacing. If one
# refinement call splits all of them, each into the 7 particles of a 2D hexagonal split,
# the cell holds up to 7 times as many. Such bursts happen: in a vortex street, one call
# split 22 of the 27 particles of a cell into 155 particles, more than a factor of 4 allows.
const REFINEMENT_POINTS_PER_CELL_FACTOR = 7

# Increase the cell capacity of `neighborhood_search` if it stores the particles
# of `neighbor` and `neighbor` is a fluid with refinement.
# Otherwise, return `neighborhood_search` unchanged.
# Note that the capacity is only increased and never decreased, so a larger capacity
# that is passed by the user is kept. `resize_systems!` keeps the capacity as well.
function ensure_refinement_cell_capacity(neighborhood_search, neighbor)
    return neighborhood_search
end

function ensure_refinement_cell_capacity(neighborhood_search::GridNeighborhoodSearch,
                                         neighbor)
    return ensure_refinement_cell_capacity(neighborhood_search,
                                           neighborhood_search.cell_list, neighbor)
end

ensure_refinement_cell_capacity(nhs, cell_list, neighbor) = nhs

# Only the `DynamicVectorOfVectors` backend has a fixed capacity per cell
function ensure_refinement_cell_capacity(nhs,
                                         cell_list::FullGridCellList{<:PointNeighbors.DynamicVectorOfVectors},
                                         neighbor)
    n_required = refinement_points_per_cell(neighbor, nhs.cell_size)
    n_required <= PointNeighbors.max_points_per_cell(cell_list.cells) && return nhs

    # Create a template with the required capacity and copy it
    # with the same search radius and number of points
    template_cell_list = FullGridCellList(; cell_list.min_corner, cell_list.max_corner,
                                          backend=typeof(cell_list.cells),
                                          max_points_per_cell=n_required)
    template = GridNeighborhoodSearch{ndims(nhs)}(; cell_list=template_cell_list,
                                                  nhs.periodic_box, nhs.update_strategy)

    return copy_neighborhood_search(template, PointNeighbors.search_radius(nhs),
                                    nparticles(neighbor))
end

# The leaves of a `TreeCellList` are only split where the search radii of all particles
# around them allow it, so many leaves stay at the size of the root cells
# (the search radius) and hold as many particles as the cells of a `FullGridCellList`.
function ensure_refinement_cell_capacity(nhs::TreeNeighborhoodSearch, neighbor)
    (; cell_list) = nhs
    r_nhs = PointNeighbors.search_radius(nhs)
    iszero(r_nhs) && return nhs

    if neighbor isa AbstractFluidSystem && !isnothing(get_refinement(neighbor))
        refinement = get_refinement(neighbor)
        r_min = compact_support(system_smoothing_kernel(neighbor),
                                spacing_to_smoothing_length(neighbor,
                                                            refinement.min_spacing))
    elseif nhs isa VariableRadiusTreeNHS && neighbor isa WallBoundarySystem
        r_min = compact_support(system_smoothing_kernel(neighbor),
                                initial_smoothing_length(neighbor))
    else
        return nhs
    end

    auto_max_level = (r_min > 0 && r_nhs > r_min) ?
                     max(0, floor(Int, log2(r_nhs / r_min))) : 0
    target_level = cell_list.max_level <= 0 ? auto_max_level :
                   min(cell_list.max_level, auto_max_level)

    finest_cell_size = cell_list.actual_root_cell_size ./ (2^target_level)
    current_max_points = PointNeighbors.max_points_per_cell(cell_list.cells)
    n_required = (neighbor isa AbstractFluidSystem &&
                  cell_list.cells isa PointNeighbors.DynamicVectorOfVectors) ?
                 max(current_max_points,
                     refinement_points_per_cell(neighbor, finest_cell_size)) :
                 current_max_points

    if target_level == cell_list.max_level && n_required <= current_max_points
        return nhs
    end

    # Create a template with the required level and capacity and copy it
    # with the same search radius and number of points
    template_cell_list = PointNeighbors.TreeCellList(; cell_list.min_corner,
                                                     cell_list.max_corner,
                                                     max_level=target_level,
                                                     cell_list.capacity,
                                                     backend=typeof(cell_list.cells),
                                                     max_points_per_cell=n_required)
    template = TreeNeighborhoodSearch{ndims(nhs)}(; cell_list=template_cell_list,
                                                  pruning=PointNeighbors.uses_pruning(nhs),
                                                  nhs.neighbor_criterion,
                                                  nhs.periodic_box, nhs.update_strategy)

    return copy_neighborhood_search(template, r_nhs, nparticles(neighbor))
end

@inline refinement_points_per_cell(system, cell_size) = 0

@inline function refinement_points_per_cell(system::AbstractFluidSystem, cell_size)
    return refinement_points_per_cell(system, get_refinement(system), cell_size)
end

@inline refinement_points_per_cell(system, ::Nothing, cell_size) = 0

function refinement_points_per_cell(system, refinement, cell_size)
    # A search radius of zero is used for neighborhood searches that are never used
    any(iszero, cell_size) && return 0

    # The number of particles in a cell with a uniform distribution at the minimum spacing
    n_uniform = prod(cell_size ./ refinement.min_spacing)

    return ceil(Int, REFINEMENT_POINTS_PER_CELL_FACTOR * n_uniform)
end

# Warn if a neighborhood search of a fluid with refinement has a smaller search radius
# than the compact support of the largest smoothing length a particle can have.
# Such a search silently misses neighbors of the coarsest particles.
# The search radius is only chosen when the neighborhood searches are created, since
# `update_nhs!` and `resize_systems!` keep it. So it is enough to check it here.
#
# Note that this does not cover all particles. Some particles can still exceed
# `max_smoothing_length` at runtime, and nothing checks this yet:
# - Particles whose split is skipped near a boundary (see `split_particles!`) keep their
#   mass. This only exceeds the maximum if the initial particles are coarser than
#   `max_mass_factor^(1 / ndims) * max_spacing`. The search radius covers this case,
#   since it also uses the initial particle spacing (see `search_smoothing_length`).
# - Particles that enter from an open boundary get the spacing of the open boundary.
# - The smoothing length of a merged particle (Eq. 34) is only replaced by Eq. 35
#   in `shift_particles!`.
function check_refinement_search_radii(semi)
    foreach_system(semi) do system
        isnothing(get_refinement(system)) && return

        # The initial smoothing lengths are passed by the user and are not limited
        # by the refinement, so they are checked as well.
        h_max = max(max_smoothing_length(system), maximum(smoothing_length(system)))
        required_radius = compact_support(system_smoothing_kernel(system), h_max)

        foreach_system(semi) do neighbor
            # Interactions in both directions need the support of the fluid particles
            for (system_, neighbor_) in ((system, neighbor), (neighbor, system))
                nhs = get_neighborhood_search(system_, neighbor_, semi)
                search_radius = PointNeighbors.search_radius(nhs)

                # A search radius of zero is used for neighborhood searches that are never used
                if 0 < search_radius < required_radius
                    @warn "the neighborhood search of the system " *
                          "`$(nameof(typeof(system_)))` with the neighbor system " *
                          "`$(nameof(typeof(neighbor_)))` has the search radius " *
                          "$search_radius, which is smaller than the compact support " *
                          "$required_radius of the largest smoothing length possible with " *
                          "particle refinement. Neighbors of coarse particles will be missed."
                end
            end
        end
    end

    return semi
end

"""
    refinement!(semi, v_ode, u_ode)

Apply one round of particle refinement to all fluid systems with particle refinement.

!!! warning
    This can change the length of `v_ode` and `u_ode` (see `resize_systems!`).
"""
function refinement!(semi, v_ode, u_ode; startup_round=nothing, n_startup_rounds=0)
    # Update all NHS with the current coordinates. The NHS can be outdated when particles
    # were moved, activated or deactivated after the last right-hand side evaluation,
    # e.g., by the open boundaries in the `UpdateCallback`.
    update_nhs!(semi, u_ode)

    foreach_system(semi) do system
        isnothing(get_refinement(system)) && return

        # Set the target spacing near boundaries and in criterion regions (Alg. 4)
        apply_refinement_criteria!(system, v_ode, u_ode, semi)

        # Refine in stages during the startup (see `startup_spacing_limit`)
        limit_startup_spacing!(system, startup_round, n_startup_rounds)

        # Update the target spacing of all other particles (Alg. 1)
        update_target_spacing!(system, v_ode, u_ode, semi)
    end

    # Merge before splitting, every particle below `m_max` is a candidate (Alg. 3).
    # Merging and splitting update all neighborhood searches.
    merge_particles!(semi, v_ode, u_ode, before_splitting=true)

    # Split the particles (Alg. 2)
    split_particles!(semi, v_ode, u_ode)

    # Merge after splitting, only particles below `m_min` are candidates (Alg. 3)
    merge_particles!(semi, v_ode, u_ode)

    # Shift the particles and correct the particle properties.
    # This also updates the smoothing lengths (Eq. 35) and all neighborhood searches.
    shift_particles!(semi, v_ode, u_ode)

    return semi
end

# Build the graded spacing field and the matching particle distribution
# before the time integration starts.
function refinement_startup!(semi, v_ode, u_ode)
    n_rounds = 0
    foreach_system(semi) do system
        refinement = get_refinement(system)
        isnothing(refinement) && return
        n_rounds = max(n_rounds, refinement.n_startup_rounds)
    end

    for startup_round in 1:n_rounds
        refinement!(semi, v_ode, u_ode; startup_round, n_startup_rounds=n_rounds)
    end

    return semi
end

# In the startup, the particles near a fine boundary are still coarse, so their compact
# support is large, and the spatial criterion fixes all particles in a wide band around the
# boundary to the boundary spacing. Splitting this whole band to the finest spacing creates
# many times more particles than the final distribution, which are merged again later,
# and it fills the large neighborhood search cells of the coarse particles with fine ones.
# Therefore, the target spacing is limited from below, and this limit is reduced by this
# factor per round. The band becomes narrower as the particles in it become finer.
const STARTUP_SPACING_FACTOR = 1.5

# The smallest target spacing in this startup round, or zero without a limit.
# The limit must be gone after about a third of the rounds, so that the remaining rounds can
# build the graded distribution. With few rounds, it is therefore reduced faster.
function startup_spacing_limit(refinement, startup_round, n_startup_rounds)
    (; min_spacing, max_spacing) = refinement

    n_stages = max(div(n_startup_rounds, 3), 1)
    factor = max(convert(typeof(min_spacing), STARTUP_SPACING_FACTOR),
                 (max_spacing / min_spacing)^(1 // n_stages))
    limit = max_spacing / factor^startup_round

    # Boundaries can be finer than `min_spacing`, so don't limit to `min_spacing`.
    # Avoid an extra stage just above `min_spacing` due to rounding errors.
    return limit > 1.001f0 * min_spacing ? limit : zero(limit)
end

# Refinement during the time integration is not limited
@inline limit_startup_spacing!(system, ::Nothing, n_startup_rounds) = system

function limit_startup_spacing!(system, startup_round, n_startup_rounds)
    (; target_spacing) = system.cache

    limit = startup_spacing_limit(get_refinement(system), startup_round, n_startup_rounds)
    iszero(limit) && return system

    # This is a broadcast, so it also works with GPU arrays
    target_spacing .= max.(target_spacing, limit)

    return system
end

# Block size of the load balancing of the threaded neighbor loops of a system with
# refinement (see `update_thread_order!`). Without refinement, the loops are not balanced.
thread_block_refinement(::Nothing) = 0
thread_block_refinement(refinement) = 64

create_cache_refinement(initial_condition, ::Nothing) = (;)

function create_cache_refinement(initial_condition, refinement)
    (; reference_density) = refinement
    n_particles = nparticles(initial_condition)
    NDIMS = ndims(initial_condition)
    ELTYPE = eltype(initial_condition)

    # The target spacing persists between refinement calls (see `update_target_spacing!`).
    # Initialize it with the spacing that corresponds to the initial mass.
    target_spacing = root_ndims.(initial_condition.mass ./ reference_density, Val(NDIMS))
    target_spacing_tmp = similar(target_spacing)

    # Use `zeros(Bool, n)` instead of `falses(n)`, since writing to a `BitVector`
    # is not thread-safe.
    # Particles whose target spacing was set by a criterion in this refinement call
    is_fixed = zeros(Bool, n_particles)

    # Particles that are split in this refinement call
    split_candidate = zeros(Bool, n_particles)

    # The merge partner of each particle in the current merge round, 0 without a partner
    merge_partner = zeros(Int, n_particles)

    # Shifting after splitting and merging (see `shift_particles!`).
    # Vectors are stored as flat vectors with `NDIMS` entries per particle.
    # The shift of the current iteration
    shift = zeros(ELTYPE, NDIMS * n_particles)
    # The sum of the shifts of all iterations
    total_shift = zeros(ELTYPE, NDIMS * n_particles)
    # The shift of the current iteration divided by the smoothing length
    relative_shift = zeros(ELTYPE, n_particles)

    # The corrections of the particle properties after shifting (Eq. 37)
    velocity_correction = zeros(ELTYPE, NDIMS * n_particles)
    pressure_correction = zeros(ELTYPE, n_particles)
    density_correction = zeros(ELTYPE, n_particles)

    # Vorticity criterion (see `VorticityRefinementCriterion`)
    vorticity = zeros(ELTYPE, n_vorticity_components(NDIMS) * n_particles)
    smoothed_vorticity = zeros(ELTYPE, n_particles)

    # Whether the initial condition still has to be graded by `refinement_startup!`.
    # `semidiscretize` sets this to `false` when restarting from a graded distribution
    # (see `restore_previous_state!`).
    needs_startup = Ref(true)

    return (; target_spacing, target_spacing_tmp, is_fixed, split_candidate, merge_partner,
            shift, total_shift, relative_shift, velocity_correction, pressure_correction,
            density_correction, vorticity, smoothed_vorticity, needs_startup)
end

# Whether any system of `semi` needs the startup rounds of `refinement_startup!`
function any_needs_refinement_startup(semi)
    needs_startup = false
    foreach_system(semi) do system
        needs_startup |= needs_refinement_startup(system)
    end

    return needs_startup
end

@inline needs_refinement_startup(system) = false

@inline function needs_refinement_startup(system::AbstractFluidSystem)
    isnothing(get_refinement(system)) && return false

    return system.cache.needs_startup[]
end

@inline set_needs_refinement_startup!(system, needs_startup) = system

@inline function set_needs_refinement_startup!(system::AbstractFluidSystem, needs_startup)
    isnothing(get_refinement(system)) && return system

    system.cache.needs_startup[] = needs_startup

    return system
end

resize_cache_refinement!(cache, ::Nothing, NDIMS, n, spacing) = cache

# The new particles get the target spacing `spacing`
function resize_cache_refinement!(cache, refinement, NDIMS, n, spacing)
    (; target_spacing, target_spacing_tmp, is_fixed, split_candidate, merge_partner,
     shift, total_shift, relative_shift, velocity_correction, pressure_correction,
     density_correction, vorticity, smoothed_vorticity) = cache
    ELTYPE = eltype(target_spacing)

    resize_and_fill!(target_spacing, n, spacing)
    resize_and_fill!(target_spacing_tmp, n, spacing)
    resize_and_fill!(is_fixed, n, false)
    resize_and_fill!(split_candidate, n, false)
    resize_and_fill!(merge_partner, n, 0)

    resize_and_fill!(shift, NDIMS * n, zero(ELTYPE))
    resize_and_fill!(total_shift, NDIMS * n, zero(ELTYPE))
    resize_and_fill!(relative_shift, n, zero(ELTYPE))
    resize_and_fill!(velocity_correction, NDIMS * n, zero(ELTYPE))
    resize_and_fill!(pressure_correction, n, zero(ELTYPE))
    resize_and_fill!(density_correction, n, zero(ELTYPE))

    resize_and_fill!(vorticity, n_vorticity_components(NDIMS) * n, zero(ELTYPE))
    resize_and_fill!(smoothed_vorticity, n, zero(ELTYPE))

    return cache
end

# The mass that corresponds to the target spacing of `particle`
@propagate_inbounds function reference_mass(system, particle)
    (; reference_density) = get_refinement(system)

    spacing = system.cache.target_spacing[particle]

    return reference_density * power_ndims(spacing, Val(ndims(system)))
end

# `x^(1 / NDIMS)` and `x^NDIMS`, e.g., to convert between particle spacing and volume.
# With `Float32` arguments, `^` computes in `Float64` on the CPU, which some GPUs
# don't support, and `x^NDIMS` is only a multiplication for a literal exponent.
@inline root_ndims(x, ::Val{1}) = x
@inline root_ndims(x, ::Val{2}) = sqrt(x)
@inline root_ndims(x, ::Val{3}) = cbrt(x)

@inline power_ndims(x, ::Val{NDIMS}) where {NDIMS} = Base.literal_pow(^, x, Val(NDIMS))

# A particle that is activated in a fluid system, e.g. by an inflow, gets the target spacing
# that corresponds to its mass. Otherwise, it would keep the values of the buffer slot.
@inline initialize_refined_particle!(system, particle) = system

@propagate_inbounds function initialize_refined_particle!(system::AbstractFluidSystem,
                                                          particle)
    return initialize_refined_particle!(system, get_refinement(system), particle)
end

@inline initialize_refined_particle!(system, ::Nothing, particle) = system

@propagate_inbounds function initialize_refined_particle!(system, refinement, particle)
    (; target_spacing, is_fixed) = system.cache

    # The spacing that corresponds to the mass of the particle
    target_spacing[particle] = particle_spacing(system, refinement, particle)
    is_fixed[particle] = false

    return system
end

include("refinement_criteria.jl")
include("spacing.jl")
include("split_pattern.jl")
include("splitting.jl")
include("merging.jl")
include("shifting.jl")
include("resize.jl")

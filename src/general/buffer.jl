struct SystemBuffer{AP, APC, EP, TO, TB}
    active_particle       :: AP # Vector{Bool}
    active_particle_count :: APC
    eachparticle          :: EP # Vector{Int}
    buffer_size           :: Int # initial number of buffer particles, not updated by resizing
    # The active particles in the order of the threaded neighbor loops, or `nothing`
    # (see `thread_balanced_points`)
    thread_order          :: TO
    thread_block          :: TB # Ref{Int}, 0 means the order of `eachparticle`
end

# `thread_block > 0` deals the active particles to the threads in blocks of this size
# in the threaded neighbor loops (see `thread_balanced_points`)
function SystemBuffer(active_size, buffer_size::Integer; thread_block=0)
    # Using a `BitVector` is not an option as writing to it is not thread-safe.
    active_particle = vcat(fill(true, active_size), fill(false, buffer_size))
    eachparticle = collect(eachindex(active_particle))
    thread_order = thread_block > 0 ? copy(eachparticle) : nothing

    buffer = SystemBuffer(active_particle, Ref(active_size), eachparticle,
                          Int(buffer_size), thread_order, Ref(Int(thread_block)))

    return update_thread_order!(buffer)
end

allocate_buffer(initial_condition, ::Nothing) = initial_condition

function allocate_buffer(initial_condition, buffer::SystemBuffer)
    (; buffer_size) = buffer

    # Initialize particles far away from simulation domain
    coordinates = fill(eltype(initial_condition)(1e16), ndims(initial_condition),
                       buffer_size)

    if all(rho -> isapprox(rho, first(initial_condition.density), atol=eps(), rtol=eps()),
           initial_condition.density)
        density = first(initial_condition.density)
    else
        throw(ArgumentError("`initial_condition.density` needs to be constant when using `SystemBuffer`"))
    end

    particle_spacing = initial_condition.particle_spacing

    buffer_ic = InitialCondition(; coordinates, density, particle_spacing)

    return union(initial_condition, buffer_ic)
end

# By default, there is no buffer.
# Dispatch by system type to handle systems that provide a buffer.
@inline buffer(system) = nothing

@inline update_system_buffer!(buffer::Nothing) = buffer

# TODO `resize` allocates. Find a non-allocating version
@inline function update_system_buffer!(buffer::SystemBuffer)
    (; active_particle) = buffer

    # TODO: Parallelize (see https://github.com/trixi-framework/TrixiParticles.jl/issues/810)
    # Update the number of active particles and the active particle indices
    buffer.active_particle_count[] = count(active_particle)
    buffer.eachparticle[1:buffer.active_particle_count[]] .= findall(active_particle)

    return update_thread_order!(buffer)
end

# Add inactive particles to the end of the buffer until it has `n` particles
function resize_buffer!(buffer::SystemBuffer, n)
    (; active_particle, eachparticle, thread_order) = buffer

    resize_and_fill!(active_particle, n, false)

    n_old = length(eachparticle)
    resize!(eachparticle, n)
    eachparticle[(n_old + 1):n] .= (n_old + 1):n

    isnothing(thread_order) || resize!(thread_order, n)

    return update_thread_order!(buffer)
end

# ==== Load balancing of the threaded neighbor loops
# `@threaded` gives each thread an equal contiguous share of the points. With refinement,
# the split particles are put into the inactive slots at the end of the buffer, so the
# last threads get most of the fine particles, which have the most neighbor candidates.
# Dealing blocks of `thread_block` active particles to the threads in turn spreads them.
# Each iteration of these loops only writes to its own particle, so the order doesn't
# change the results.
update_thread_order!(buffer::SystemBuffer) = update_thread_order!(buffer,
                                                                  buffer.thread_order)

update_thread_order!(buffer, ::Nothing) = buffer

# There are no threads to balance on GPUs, so keep the order of `eachparticle`
function update_thread_order!(buffer, thread_order::AbstractGPUArray)
    thread_order .= buffer.eachparticle

    return buffer
end

function update_thread_order!(buffer, thread_order)
    (; eachparticle) = buffer
    block = buffer.thread_block[]
    block > 0 || return buffer

    n = buffer.active_particle_count[]
    n_threads = Threads.nthreads()
    n_blocks = cld(n, block)

    # Thread `k` (in the contiguous shares of `@threaded`) gets the blocks
    # `k`, `k + n_threads`, `k + 2 n_threads`, ...
    i = 0
    for k in 1:n_threads, b in k:n_threads:n_blocks
        for j in ((b - 1) * block + 1):min(b * block, n)
            i += 1
            @inbounds thread_order[i] = eachparticle[j]
        end
    end

    return buffer
end

# Change the block size of the load balancing at runtime (0 switches it off).
# Only possible for a buffer that was created with `thread_block > 0`.
function set_thread_block!(buffer::SystemBuffer, block)
    isnothing(buffer.thread_order) &&
        throw(ArgumentError("this buffer was created without load balancing"))

    buffer.thread_block[] = block

    return update_thread_order!(buffer)
end

# The points of a threaded neighbor loop of `system`: the balanced order of the buffer
# when the loop is over all active particles, otherwise `points`
@inline function thread_balanced_points(system, points, parallelization_backend)
    return thread_balanced_points(buffer(system), points, parallelization_backend)
end

@inline thread_balanced_points(::Nothing, points, parallelization_backend) = points

@inline function thread_balanced_points(buffer::SystemBuffer, points,
                                        parallelization_backend)
    return thread_balanced_points(buffer, buffer.thread_order, points,
                                  parallelization_backend)
end

@inline function thread_balanced_points(buffer, ::Nothing, points, parallelization_backend)
    return points
end

@inline function thread_balanced_points(buffer, thread_order, points,
                                        parallelization_backend)
    return points
end

# `each_active_particle(system, buffer)` is this view of `eachparticle`
@inline function thread_balanced_points(buffer, thread_order::AbstractVector,
                                        points::SubArray, parallelization_backend)
    n = buffer.active_particle_count[]
    if buffer.thread_block[] > 0 && !(parallelization_backend isa SerialBackend) &&
       parent(points) === buffer.eachparticle && parentindices(points) == (1:n,)
        return view(thread_order, 1:n)
    end

    return points
end

@inline each_integrated_particle(system, buffer) = each_active_particle(system, buffer)

@inline function active_coordinates(u, system, buffer)
    return view(u, :, each_active_particle(system, buffer))
end

@inline function each_active_particle(system, buffer)
    return view(buffer.eachparticle, 1:buffer.active_particle_count[])
end

@inline function deactivate_particle!(system, particle, v, u)
    (; active_particle) = system.buffer

    # Set particle far away from simulation domain
    for dim in 1:ndims(system)
        # Inf or NaN causes instability outcome.
        u[dim, particle] = eltype(system)(1e16)
    end

    # To ensure that the velocity of an inactive particle does not dominate the time step
    # in adaptive time integrators, set this velocity to zero.
    # Additionally, this enables map-reduce operations for `v_max` computation
    # without having to distinguish inactive particles.
    for dim in 1:ndims(system)
        v[dim, particle] = 0
    end

    # `deactivate_particle!` and `active_particle[particle] = true`
    # are never called on the same buffer inside a kernel,
    # so we don't have any race conditions on this `active_particle` vector.
    active_particle[particle] = false

    return system
end

function sort_system!(system, v, u, perm, buffer::SystemBuffer)
    (; active_particle) = buffer

    # Note that the following contain also inactive particles
    system_coords = current_coordinates(u, system)
    system_velocity = current_velocity(v, system)
    system_density = current_density(v, system)
    system_pressure = current_pressure(v, system)

    # First permutation: sort by desired `perm`
    active_particle_sorted = active_particle[perm]

    # Second permutation: move inactive particles to the end (true first, false last)
    perm2 = sortperm(transfer2cpu(active_particle_sorted), rev=true)

    # Combined permutation
    combined_perm = perm[perm2]

    # Apply to all data
    active_particle .= active_particle_sorted[perm2]
    system_coords .= indexable(system_coords)[:, combined_perm]
    system_velocity .= indexable(system_velocity)[:, combined_perm]
    system_pressure .= indexable(system_pressure)[combined_perm]
    system_density .= indexable(system_density)[combined_perm]
    sort_mass_and_smoothing_length!(system, combined_perm)
    sort_target_spacing!(system, combined_perm)
    sort_cache_shifting!(system.cache, shifting_technique(system), ndims(system),
                         combined_perm)

    # Update buffer
    buffer.active_particle_count[] = count(active_particle)
    buffer.eachparticle[1:buffer.active_particle_count[]] .= 1:buffer.active_particle_count[]

    return update_thread_order!(buffer)
end

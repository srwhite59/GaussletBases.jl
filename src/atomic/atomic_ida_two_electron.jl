"""
    AtomicIDATwoElectronState

One state of two electrons with opposite spins: which orbital each of them is in. See [`two_electron_states`](@ref).
"""
struct AtomicIDATwoElectronState
    index::Int
    up_orbital::AtomicOrbital
    down_orbital::AtomicOrbital

    function AtomicIDATwoElectronState(index::Int, up_orbital::AtomicOrbital, down_orbital::AtomicOrbital)
        index >= 1 || throw(ArgumentError("AtomicIDATwoElectronState requires index >= 1"))
        return new(index, up_orbital, down_orbital)
    end
end

function Base.show(io::IO, state::AtomicIDATwoElectronState)
    print(
        io,
        "AtomicIDATwoElectronState(index=",
        state.index,
        ", up=",
        state.up_orbital,
        ", down=",
        state.down_orbital,
        ")",
    )
end

"""
    AtomicIDATwoElectronProblem

What [`atomic_ida_two_electron_problem`](@ref) returns: the matrices for two electrons with opposite spins, stored in full.
"""
struct AtomicIDATwoElectronProblem{A <: AbstractDiagonalApproximation}
    operators::AtomicIDAOperators{A}
    orbital_data::Vector{AtomicOrbital}
    orbital_overlap::Matrix{Float64}
    state_data::Vector{AtomicIDATwoElectronState}
    overlap::Matrix{Float64}
    one_body::Matrix{Float64}
    two_body::Matrix{Float64}
    hamiltonian::Matrix{Float64}
end

function Base.show(io::IO, problem::AtomicIDATwoElectronProblem)
    print(
        io,
        "AtomicIDATwoElectronProblem(norbitals=",
        length(problem.orbital_data),
        ", nstates=",
        length(problem.state_data),
        ", Lmax=",
        gaunt_Lmax(problem.operators.gaunt_table),
        ")",
    )
end

orbitals(problem::AtomicIDATwoElectronProblem) = problem.orbital_data
two_electron_states(problem::AtomicIDATwoElectronProblem) = problem.state_data

function apply_overlap(problem::AtomicIDATwoElectronProblem, coefficients::AbstractVector{<:Real})
    length(coefficients) == size(problem.overlap, 1) ||
        throw(DimensionMismatch("coefficient vector length must match the two-electron overlap dimension"))
    return problem.overlap * Vector{Float64}(coefficients)
end

function apply_hamiltonian(problem::AtomicIDATwoElectronProblem, coefficients::AbstractVector{<:Real})
    length(coefficients) == size(problem.hamiltonian, 1) ||
        throw(DimensionMismatch("coefficient vector length must match the two-electron Hamiltonian dimension"))
    return problem.hamiltonian * Vector{Float64}(coefficients)
end

function ground_state_energy(problem::AtomicIDATwoElectronProblem)
    eig = eigen(Hermitian(problem.hamiltonian))
    return minimum(real(eig.values))
end

function lanczos_ground_state(
    problem::AtomicIDATwoElectronProblem;
    krylovdim::Int = 400,
    maxiter::Int = 400,
    tol::Real = 1.0e-10,
    v0::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    n = size(problem.hamiltonian, 1)
    apply_hamiltonian!(output, coefficients) =
        mul!(output, problem.hamiltonian, coefficients)
    return _lanczos_ground_state_apply(
        apply_hamiltonian!,
        n;
        krylovdim,
        maxiter,
        tol,
        v0,
    )
end

function _atomic_ida_two_electron_states(orbital_data::AbstractVector{AtomicOrbital})
    states = AtomicIDATwoElectronState[]
    index = 1
    for up_orbital in orbital_data
        for down_orbital in orbital_data
            push!(states, AtomicIDATwoElectronState(index, up_orbital, down_orbital))
            index += 1
        end
    end
    return states
end

function _orbital_channel_indices(ops::AtomicIDAOperators, orbital_data::AbstractVector{AtomicOrbital})
    channels = ops.one_body.channels
    return [_channel_index(channels, orbital.channel) for orbital in orbital_data]
end

function _ida_density_interaction_matrix(ops::AtomicIDAOperators, orbital_data::AbstractVector{AtomicOrbital})
    norb = length(orbital_data)
    channel_indices = _orbital_channel_indices(ops, orbital_data)
    vmax = gaunt_Lmax(ops.gaunt_table)
    matrix = zeros(Float64, norb, norb)

    for left in 1:norb
        left_orbital = orbital_data[left]
        alpha = channel_indices[left]
        p = left_orbital.radial_index

        for right in 1:norb
            right_orbital = orbital_data[right]
            beta = channel_indices[right]
            q = right_orbital.radial_index

            total = 0.0
            for L in 0:vmax
                total += radial_multipole(ops, L)[p, q] *
                         _angular_kernel_sector_value(ops.angular_sectors, L, alpha, beta, alpha, beta)
            end
            matrix[left, right] = total
        end
    end

    return 0.5 .* (matrix .+ transpose(matrix))
end

function _atomic_ida_density_interaction_orbitals(
    ops::AtomicIDAOperators,
    ordering::Symbol,
)
    if ordering == :channel_major
        return orbitals(ops)
    elseif ordering == :shell_major
        return orbitals(ops)[_atomic_shell_major_permutation(ops)]
    elseif ordering in (:sliced_native, :l0_desc_mzigzag)
        orbital_perm, _ = _atomic_sliced_permutation(ops)
        return orbitals(ops)[orbital_perm]
    elseif ordering in (:hamv6, :mzigzag_then_l)
        orbital_perm, _ = _atomic_hamv6_permutation(ops)
        return orbitals(ops)[orbital_perm]
    else
        throw(ArgumentError(
            "unsupported atomic IDA interaction ordering $(repr(ordering)); use :channel_major, :shell_major, :sliced_native, or :hamv6",
        ))
    end
end

function _atomic_ida_density_interaction_orbitals(
    ops::AtomicIDAOperators,
    ordering::AbstractVector{<:Integer},
)
    return orbitals(ops)[collect(Int, ordering)]
end

"""
    atomic_ida_density_interaction_matrix(operators::AtomicIDAOperators; ordering=:channel_major)

The repulsion as one matrix with a row and a column for each orbital. It is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions.

**With p, d, … functions this matrix is not the complete repulsion.** It holds only the terms in which each electron keeps its harmonic
``Y_{lm}``. So it lacks part of the exchange and all angular correlation. With s functions alone it is complete. `direct_matrix`,
`exchange_matrix` and `atomic_ida_two_electron_problem` always use the complete repulsion.

`ordering` is `:channel_major` (harmonic by harmonic, as in all other functions), `:shell_major` (radial function by radial function),
`:sliced_native` or `:hamv6` (as in the files), or a permutation of your own.
"""
function atomic_ida_density_interaction_matrix(
    ops::AtomicIDAOperators;
    ordering::Union{Symbol,AbstractVector{<:Integer}} = :channel_major,
)
    orbital_data = _atomic_ida_density_interaction_orbitals(ops, ordering)
    return _ida_density_interaction_matrix(ops, orbital_data)
end

# The integral diagonal approximation keeps the radial functions a and b of both electrons, but not their angular functions:
#     <a alpha, b beta|V|a alphap, b betap> = sum_L R^L_ab K^L(alpha, beta; alphap, betap),
# with K^L from the Gaunt coefficients. The terms with alphap != alpha hold the angular correlation of the two electrons.
function _ida_two_body_matrix(ops::AtomicIDAOperators, orbital_data::AbstractVector{AtomicOrbital})
    norb = length(orbital_data)
    channels = _orbital_channel_indices(ops, orbital_data)
    radial = [orbital.radial_index for orbital in orbital_data]
    same_radial = [findall(==(index), radial) for index in radial]
    matrix = zeros(Float64, norb^2, norb^2)

    for a in 1:norb, b in 1:norb, ap in same_radial[a], bp in same_radial[b]
        matrix[(a - 1) * norb + b, (ap - 1) * norb + bp] = sum(
            radial_multipole(ops, L)[radial[a], radial[b]] *
            _angular_kernel_sector_value(ops.angular_sectors, L, channels[a], channels[b], channels[ap], channels[bp])
            for L in 0:gaunt_Lmax(ops.gaunt_table))
    end

    return 0.5 .* (matrix .+ transpose(matrix))
end

"""
    atomic_ida_two_electron_problem(operators::AtomicIDAOperators; orbital_indices=nothing, memory_limit_gib=16)

The Hamiltonian of two electrons with opposite spins in an atom, in all products of two orbitals. [`ground_state_energy`](@ref) gives its
lowest energy.

The matrix `problem.hamiltonian` is stored in full, with n² rows for n orbitals. So are its parts `problem.one_body` and
`problem.two_body`, and the overlaps `problem.overlap`. Together they take 80 MB for 40 orbitals and 3.2 GB for 100. If Julia would then
hold more memory in all than `memory_limit_gib`, as estimated from the size of these matrices, the call stops before it takes it. `orbital_indices` picks some of the orbitals. In the products the orbital of the first electron varies slowest. The repulsion is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions.
"""
function atomic_ida_two_electron_problem(ops::AtomicIDAOperators; orbital_indices = nothing, memory_limit_gib::Real = 16.0)
    all_orbitals = orbitals(ops)
    if orbital_indices === nothing
        selected_indices = collect(eachindex(all_orbitals))
    else
        selected_indices = Int[Int(index) for index in orbital_indices]
        isempty(selected_indices) && throw(ArgumentError("atomic_ida_two_electron_problem requires at least one selected orbital"))
        all(index in eachindex(all_orbitals) for index in selected_indices) ||
            throw(BoundsError(all_orbitals, selected_indices))
        length(unique(selected_indices)) == length(selected_indices) ||
            throw(ArgumentError("atomic_ida_two_electron_problem requires selected orbital indices to be unique"))
    end

    orbital_data = all_orbitals[selected_indices]
    norb = length(orbital_data)
    norb >= 1 || throw(ArgumentError("atomic_ida_two_electron_problem requires at least one orbital"))
    needed = 6 * 8.0 * norb^4 / 2^30                # four matrices stay, and two more exist for a moment
    used = Base.gc_live_bytes() / 2^30
    needed + used <= memory_limit_gib || (GC.gc(); used = Base.gc_live_bytes() / 2^30)      # what nothing uses any more counts until Julia collects it
    needed + used <= memory_limit_gib || throw(ArgumentError("two electrons in $norb orbitals need about $(round(needed; sigdigits = 3)) GiB of memory, and " *
        "Julia holds $(round(used; digits = 1)) GiB already. The limit is $memory_limit_gib GiB. Take fewer orbitals with orbital_indices, or a larger " *
        "memory_limit_gib if your computer has enough"))

    overlap_orbital = ops.one_body.overlap[selected_indices, selected_indices]
    one_body_orbital = ops.one_body.hamiltonian[selected_indices, selected_indices]

    identity_orbital = Matrix{Float64}(I, norb, norb)
    overlap = kron(overlap_orbital, overlap_orbital)
    one_body = kron(one_body_orbital, identity_orbital)
    one_body .+= kron(identity_orbital, one_body_orbital)
    two_body = _ida_two_body_matrix(ops, orbital_data)
    hamiltonian = one_body + two_body
    state_data = _atomic_ida_two_electron_states(orbital_data)
    return AtomicIDATwoElectronProblem(ops, orbital_data, overlap_orbital, state_data, overlap, one_body, two_body, hamiltonian)
end

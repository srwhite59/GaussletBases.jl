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

Base.show(io::IO, state::AtomicIDATwoElectronState) = print(io, "AtomicIDATwoElectronState(index=", state.index,
    ", up=", state.up_orbital, ", down=", state.down_orbital, ")")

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

Base.show(io::IO, problem::AtomicIDATwoElectronProblem) = print(io, "AtomicIDATwoElectronProblem(norbitals=", length(problem.orbital_data),
    ", nstates=", length(problem.state_data), ", Lmax=", gaunt_Lmax(problem.operators.gaunt_table), ")")

orbitals(problem::AtomicIDATwoElectronProblem) = problem.orbital_data
two_electron_states(problem::AtomicIDATwoElectronProblem) = problem.state_data

apply_overlap(problem::AtomicIDATwoElectronProblem, coefficients::AbstractVector{<:Real}) =
    problem.overlap * Vector{Float64}(coefficients)
apply_hamiltonian(problem::AtomicIDATwoElectronProblem, coefficients::AbstractVector{<:Real}) =
    problem.hamiltonian * Vector{Float64}(coefficients)
ground_state_energy(problem::AtomicIDATwoElectronProblem) = minimum(eigen(Hermitian(problem.hamiltonian)).values)

function lanczos_ground_state(problem::AtomicIDATwoElectronProblem; options...)
    apply_hamiltonian!(output, coefficients) = mul!(output, problem.hamiltonian, coefficients)
    return _lanczos_ground_state_apply(apply_hamiltonian!, size(problem.hamiltonian, 1); options...)
end

# The integral diagonal approximation keeps the radial functions a and b of both electrons, but not their angular functions:
#     <a alpha, b beta|V|a alphap, b betap> = sum_L R^L_ab K^L(alpha, beta; alphap, betap),
# with K^L from the Gaunt coefficients. The terms with alphap != alpha hold the angular correlation of the two electrons.
_repulsion(ops::AtomicIDAOperators, a::Int, b::Int, alpha::Int, beta::Int, alphap::Int, betap::Int) =
    sum(radial_multipole(ops, L)[a, b] * _angular_kernel_sector_value(ops.angular_sectors, L, alpha, beta, alphap, betap)
        for L in 0:gaunt_Lmax(ops.gaunt_table))

# The radial function of each orbital, and the place of its harmonic.
_orbital_indices(ops::AtomicIDAOperators, orbital_data::AbstractVector{AtomicOrbital}) =
    [orbital.radial_index for orbital in orbital_data], [_channel_index(ops.one_body.channels, orbital.channel) for orbital in orbital_data]

function _ida_density_interaction_matrix(ops::AtomicIDAOperators, orbital_data::AbstractVector{AtomicOrbital})
    radial, channels = _orbital_indices(ops, orbital_data)
    matrix = [_repulsion(ops, radial[a], radial[b], channels[a], channels[b], channels[a], channels[b])
        for a in eachindex(radial), b in eachindex(radial)]
    return 0.5 .* (matrix .+ transpose(matrix))
end

_atomic_ida_density_interaction_orbitals(ops::AtomicIDAOperators, ordering::AbstractVector{<:Integer}) =
    orbitals(ops)[collect(Int, ordering)]
function _atomic_ida_density_interaction_orbitals(ops::AtomicIDAOperators, ordering::Symbol)
    ordering == :channel_major && return orbitals(ops)
    ordering == :shell_major && return orbitals(ops)[_atomic_shell_major_permutation(ops)]
    ordering in (:sliced_native, :l0_desc_mzigzag) && return orbitals(ops)[first(_atomic_sliced_permutation(ops))]
    ordering in (:hamv6, :mzigzag_then_l) && return orbitals(ops)[first(_atomic_hamv6_permutation(ops))]
    throw(ArgumentError("unsupported atomic IDA interaction ordering $(repr(ordering)); " *
        "use :channel_major, :shell_major, :sliced_native, or :hamv6"))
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
atomic_ida_density_interaction_matrix(ops::AtomicIDAOperators; ordering::Union{Symbol,AbstractVector{<:Integer}} = :channel_major) =
    _ida_density_interaction_matrix(ops, _atomic_ida_density_interaction_orbitals(ops, ordering))

function _ida_two_body_matrix(ops::AtomicIDAOperators, orbital_data::AbstractVector{AtomicOrbital})
    norb = length(orbital_data)
    radial, channels = _orbital_indices(ops, orbital_data)
    same_radial = [findall(==(index), radial) for index in radial]
    matrix = zeros(Float64, norb^2, norb^2)
    for a in 1:norb, b in 1:norb, ap in same_radial[a], bp in same_radial[b]
        matrix[(a - 1) * norb + b, (ap - 1) * norb + bp] =
            _repulsion(ops, radial[a], radial[b], channels[a], channels[b], channels[ap], channels[bp])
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
    selected = orbital_indices === nothing ? collect(eachindex(all_orbitals)) : Int[Int(index) for index in orbital_indices]
    isempty(selected) && throw(ArgumentError("atomic_ida_two_electron_problem requires at least one selected orbital"))
    allunique(selected) || throw(ArgumentError("atomic_ida_two_electron_problem requires selected orbital indices to be unique"))
    orbital_data = all_orbitals[selected]
    norb = length(orbital_data)
    needed = 6 * 8.0 * norb^4 / 2^30                # four matrices stay, and two more exist for a moment
    used = Base.gc_live_bytes() / 2^30
    needed + used <= memory_limit_gib || (GC.gc(); used = Base.gc_live_bytes() / 2^30)      # what nothing uses any more counts until Julia collects it
    needed + used <= memory_limit_gib || throw(ArgumentError("two electrons in $norb orbitals need about $(round(needed; sigdigits = 3)) GiB of memory, and " *
        "Julia holds $(round(used; digits = 1)) GiB already. The limit is $memory_limit_gib GiB. Take fewer orbitals with orbital_indices, or a larger " *
        "memory_limit_gib if your computer has enough"))

    overlap_orbital = ops.one_body.overlap[selected, selected]
    one_body_orbital = ops.one_body.hamiltonian[selected, selected]
    identity_orbital = Matrix{Float64}(I, norb, norb)
    overlap = kron(overlap_orbital, overlap_orbital)
    one_body = kron(one_body_orbital, identity_orbital)
    one_body .+= kron(identity_orbital, one_body_orbital)
    two_body = _ida_two_body_matrix(ops, orbital_data)
    hamiltonian = one_body + two_body
    state_data = [AtomicIDATwoElectronState((i - 1) * norb + j, up, down) for (i, up) in enumerate(orbital_data) for (j, down) in enumerate(orbital_data)]
    return AtomicIDATwoElectronProblem(ops, orbital_data, overlap_orbital, state_data, overlap, one_body, two_body, hamiltonian)
end

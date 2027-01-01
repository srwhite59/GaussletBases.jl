"""
    AtomicInjectedAngularOneBodyBenchmark

One electron in an atom, in radial functions times angular gausslets, made by [`build_atomic_injected_angular_one_body_benchmark`](@ref).

- `hamiltonian` is h, and `overlap` the overlap matrix, which is the identity to about 1e-8.
- `shell_ranges[a]` are the functions of radial function a.
- `radial_operators` and `angular_assembly` are the two inputs.
- `exact_hamiltonian` is h between the spherical harmonics up to l = `exact_common_lmax`, which all angular bases describe exactly.
"""
struct AtomicInjectedAngularOneBodyBenchmark{R <: RadialAtomicOperators}
    radial_operators::R
    angular_assembly::AtomicShellLocalInjectedAngularAssembly
    shell_ranges::Vector{UnitRange{Int}}
    overlap::Matrix{Float64}
    hamiltonian::Matrix{Float64}
    inverse_r2::Matrix{Float64}
    exact_common_lmax::Int
    exact_channels::YlmChannelSet
    exact_transform::Matrix{Float64}
    exact_overlap::Matrix{Float64}
    exact_hamiltonian::Matrix{Float64}
end

"""
    AtomicInjectedAngularCartesianMomentBundle

The matrices of x, y, z (`X`, `Y`, `Z`), of their squares (`X2`, `Y2`, `Z2`), of r² (`R2`) and of 1 (`S`) between the functions of an atom,
made by [`build_atomic_injected_angular_cartesian_moments`](@ref).
"""
struct AtomicInjectedAngularCartesianMomentBundle{R <: RadialAtomicOperators}
    radial_operators::R
    angular_assembly::AtomicShellLocalInjectedAngularAssembly
    shell_ranges::Vector{UnitRange{Int}}
    exact_common_lmax::Int
    radial_moment_source::Symbol
    S::Matrix{Float64}
    X::Matrix{Float64}
    Y::Matrix{Float64}
    Z::Matrix{Float64}
    X2::Matrix{Float64}
    Y2::Matrix{Float64}
    Z2::Matrix{Float64}
    R2::Matrix{Float64}
end

"""
    AtomicInjectedAngularHFStyleBenchmark

Hartree–Fock for an atom with closed shells, made by [`build_atomic_injected_angular_hf_style_benchmark`](@ref).

- `one_body` is the [`AtomicInjectedAngularOneBodyBenchmark`](@ref) with h.
- `interaction` is V between all pairs of functions, [already divided by the integrals](@ref "Is V divided by the integrals?").
- `scf_result` has the energy, the orbitals and `converged`, which tells whether the iteration reached `tol`. If it did not, the call prints
  a warning.
- `exact_scf_result` has the energy, the orbital energies and `converged` of the same calculation in the same radial functions times the
  spherical harmonics up to `one_body.exact_common_lmax`, with the complete interaction.

Compare the two results only for closed shells. In a partly filled shell, as in C or O, the calculation in angular gausslets puts two
electrons into each orbital, and the one in spherical harmonics does not. Then the call prints a warning too.
"""
struct AtomicInjectedAngularHFStyleBenchmark{
    B <: AtomicInjectedAngularOneBodyBenchmark,
    I,
}
    one_body::B
    interaction::Matrix{Float64}
    exact_ida_reference::I
    scf_result::NamedTuple
    exact_scf_result::NamedTuple
    interaction_lmax_plan::NamedTuple
end

"""
    AtomicInjectedAngularHFDMRGHFAdapter

An atom in angular gausslets as [HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl) takes it: `hamiltonian` (h), `interaction` (V,
[already divided by the integrals](@ref "Is V divided by the integrals?")), the starting orbitals `psiup0` and `psidn0`, and the numbers of
electrons `nup` and `ndn`. [`build_atomic_injected_angular_hfdmrg_payload`](@ref) makes it.
"""
struct AtomicInjectedAngularHFDMRGHFAdapter{
    O <: AtomicInjectedAngularOneBodyBenchmark,
}
    one_body::O
    hf_style::Union{Nothing,AtomicInjectedAngularHFStyleBenchmark}
    route::Symbol
    solver_mode::Symbol
    hamiltonian::Matrix{Float64}
    interaction::Matrix{Float64}
    psiup0::Matrix{Float64}
    psidn0::Matrix{Float64}
    psiup0_source::Symbol
    psidn0_source::Symbol
    nup::Int
    ndn::Int
    overlap_identity_error::Float64
    interaction_lmax_plan::NamedTuple
end

"""
    AtomicInjectedAngularSmallEDBenchmark

The exact ground state of two electrons in an atom, made by [`build_atomic_injected_angular_small_ed_benchmark`](@ref). `lanczos_result` has
the energy, and `hf_style` the Hartree–Fock calculation before it.
"""
struct AtomicInjectedAngularSmallEDBenchmark{
    H <: AtomicInjectedAngularHFStyleBenchmark,
    P,
}
    hf_style::H
    orbital_count::Int
    state_count::Int
    orbital_overlap::Matrix{Float64}
    orbital_one_body::Matrix{Float64}
    orbital_interaction::Matrix{Float64}
    exact_reference_problem::P
    lanczos_result::NamedTuple
end

Base.show(io::IO, b::AtomicInjectedAngularSmallEDBenchmark) = print(io, "AtomicInjectedAngularSmallEDBenchmark(norbitals=", b.orbital_count,
    ", nstates=", b.state_count, ", exact_common_lmax=", b.hf_style.one_body.exact_common_lmax, ")")
Base.show(io::IO, a::AtomicInjectedAngularHFDMRGHFAdapter) = print(io, "AtomicInjectedAngularHFDMRGHFAdapter(route=", a.route, ", solver_mode=", a.solver_mode,
    ", dim=", size(a.hamiltonian, 1), ", nup=", a.nup, ", ndn=", a.ndn, ", psiup0_source=", a.psiup0_source, ", psidn0_source=", a.psidn0_source,
    ", exact_common_lmax=", a.one_body.exact_common_lmax, ")")
Base.show(io::IO, b::AtomicInjectedAngularHFStyleBenchmark) = print(io, "AtomicInjectedAngularHFStyleBenchmark(nshells=",
    length(b.one_body.angular_assembly.shells), ", total_dim=", size(b.one_body.overlap, 1), ", exact_common_lmax=", b.one_body.exact_common_lmax,
    ", converged=", b.scf_result.converged, ")")
Base.show(io::IO, b::AtomicInjectedAngularOneBodyBenchmark) = print(io, "AtomicInjectedAngularOneBodyBenchmark(nshells=", length(b.angular_assembly.shells),
    ", total_dim=", size(b.overlap, 1), ", exact_common_lmax=", b.exact_common_lmax, ", shell_orders=", b.angular_assembly.shell_orders, ")")
Base.show(io::IO, b::AtomicInjectedAngularCartesianMomentBundle) = print(io, "AtomicInjectedAngularCartesianMomentBundle(nshells=",
    length(b.angular_assembly.shells), ", total_dim=", size(b.S, 1), ", exact_common_lmax=", b.exact_common_lmax,
    ", radial_moment_source=", b.radial_moment_source, ")")

function _validated_hfdmrg_seed(
    seed::AbstractMatrix{<:Real},
    norb::Int,
    nspin::Int,
    name::AbstractString;
    tol::Real = 1.0e-10,
)
    size(seed) == (norb, nspin) ||
        throw(
            DimensionMismatch(
                "$name must have size ($norb, $nspin), got $(size(seed))",
            ),
        )
    matrix = Matrix{Float64}(seed)
    nspin == 0 && return matrix
    orthogonality_error =
        opnorm(transpose(matrix) * matrix - Matrix{Float64}(I, nspin, nspin), Inf)
    orthogonality_error <= tol ||
        throw(
            ArgumentError(
                "$name must have orthonormal columns for HFDMRG; got orthogonality error $orthogonality_error",
            ),
        )
    return matrix
end

function _validate_hfdmrg_spin_count(nspin::Int, norb::Int, name::AbstractString)
    0 <= nspin <= norb ||
        throw(ArgumentError("$name must satisfy 0 <= $name <= $norb"))
    return nspin
end

function _resolve_hfdmrg_module(hfmod)
    hfmod !== nothing && return hfmod
    if isdefined(Main, :HFDMRG)
        return getfield(Main, :HFDMRG)
    end
    error(
        "HFDMRG module not loaded. Add it to LOAD_PATH and run `using HFDMRG` before calling `run_atomic_injected_angular_hfdmrg_hf`.",
    )
end

_default_angular_hfdmrg_spin_count(benchmark::AtomicInjectedAngularHFStyleBenchmark) =
    size(benchmark.scf_result.occupied_coefficients, 2)

_default_angular_hfdmrg_spin_count(benchmark::AtomicInjectedAngularSmallEDBenchmark) =
    _default_angular_hfdmrg_spin_count(benchmark.hf_style)

function _default_angular_hfdmrg_spin_counts_from_nelec(nelec::Int)
    nelec ≥ 0 || throw(ArgumentError("nelec must be nonnegative"))
    return (cld(nelec, 2), fld(nelec, 2))
end

function _default_angular_hfdmrg_blocksize(norb::Int)
    norb >= 1 || throw(ArgumentError("HFDMRG blocksize default requires a nonempty basis"))
    return min(norb, 64)
end

function _angular_hfdmrg_solver_mode(
    nup::Int,
    ndn::Int,
    psiup0::AbstractMatrix{<:Real},
    psidn0::AbstractMatrix{<:Real};
    tol::Real = 1.0e-12,
)
    if nup == ndn &&
       size(psiup0) == size(psidn0) &&
       opnorm(Matrix{Float64}(psiup0) - Matrix{Float64}(psidn0), Inf) <= tol
        return :restricted_closed_shell
    end
    return :unrestricted
end

function _matrix_ranges(offsets::Vector{Int}, dims::Vector{Int})
    return [offsets[i]:(offsets[i] + dims[i] - 1) for i in eachindex(dims)]
end

function _generalized_spectrum(hamiltonian::AbstractMatrix{<:Real}, overlap::AbstractMatrix{<:Real})
    transform = _symmetric_inverse_square_root(overlap)
    return eigvals(Symmetric(transform * hamiltonian * transform))
end

function _shell_major_orbital_permutation(radial_dim::Int, channels::YlmChannelSet)
    nchannels = length(channels)
    perm = Int[]
    for radial_index in 1:radial_dim
        for channel_index in 1:nchannels
            push!(perm, (channel_index - 1) * radial_dim + radial_index)
        end
    end
    return perm
end

# The functions of `assembly` between the harmonics: one row for each radial function and harmonic
function _assembly_exact_channel_transform(assembly::AtomicShellLocalInjectedAngularAssembly, exact_channels::YlmChannelSet)
    nchannels = length(exact_channels)
    transform = zeros(Float64, length(assembly.shells) * nchannels, size(assembly.overlap, 1))
    for (a, range) in enumerate(_matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions))
        shell = assembly.shells[a]
        rows = indexin(exact_channels.channel_data, shell.injected_channels.channel_data)
        any(isnothing, rows) && throw(ArgumentError("the angular basis of radial function $a lacks harmonics up to l = $(exact_channels.lmax)"))
        transform[(a-1)*nchannels+1:a*nchannels, range] = shell.injected_overlap[Int.(rows), :]
    end
    return transform
end

# Σ radial[a, b] · angular[a, b] over the pairs `radial => angular`. Here angular[a, b] is the matrix between the angular functions of the radial
# functions a and b.
function _radial_times_angular(pairs, shell_ranges)
    matrix = zeros(Float64, last(shell_ranges[end]), last(shell_ranges[end]))
    for (radial, angular) in pairs, (a, ia) in enumerate(shell_ranges), (b, ib) in enumerate(shell_ranges)
        matrix[ia, ib] .+= radial[a, b] .* angular[a, b]
    end
    return matrix
end

function _radial_polynomial_matrix(
    basis::RadialBasis,
    grid::RadialQuadratureGrid;
    power::Int,
)
    power >= 0 || throw(ArgumentError("_radial_polynomial_matrix requires power >= 0"))
    points = quadrature_points(grid)
    weights = quadrature_weights(grid)
    values = _basis_values_matrix(basis, points)
    return _radial_polynomial_matrix(points, weights, values; power)
end

function _radial_polynomial_matrix(
    points::Vector{Float64}, weights::Vector{Float64}, values::Matrix{Float64}; power::Int,
)
    weighted = power == 0 ? weights : weights .* points .^ power
    return _symmetrize_matrix(_weighted_basis_gram(values, values, weighted))
end

# The points that `atomic_operators` has kept. They must reproduce its overlaps, and a basis and grid that the user gives must be the same.
function _checked_radial_samples(radial_ops::RadialAtomicOperators, radial_basis, radial_grid, overlap_tol)
    overlap_tol > 0 || throw(ArgumentError("overlap_tol must be positive"))
    isnothing(radial_basis) == isnothing(radial_grid) || throw(ArgumentError(
        "build_atomic_injected_angular_cartesian_moments requires radial_basis and radial_grid together when either is supplied"))
    samples = radial_ops.multipole_samples
    samples === nothing && throw(ArgumentError(
        "cannot verify radial moment source: no retained quadrature samples. Make the operators again with atomic_operators"))
    if radial_basis !== nothing
        points, weights = _validate_radial_operator_grid(radial_basis, radial_grid)
        points == samples.points && weights == samples.weights && _basis_values_matrix(radial_basis, points) == samples.values || throw(ArgumentError(
            "radial moment source mismatch: nodes, weights, or signed samples differ; omit the explicit pair to use the retained source"))
    end
    overlap_error = opnorm(_radial_polynomial_matrix(samples.points, samples.weights, samples.values; power = 0) - radial_ops.overlap, Inf)
    overlap_error <= overlap_tol || throw(ArgumentError(
        "retained radial samples do not reproduce the supplied radial overlap (error = $(overlap_error))"))
    return samples
end

# x, y and z on the unit sphere as sums of factor · Y_LM: the entries (L, Dict(M => factor))
_cartesian_dipole_components(axis::Symbol) = (
    x = [(1, Dict(1 => -sqrt(4 * pi / 3)))],
    y = [(1, Dict(-1 => -sqrt(4 * pi / 3)))],
    z = [(1, Dict(0 => sqrt(4 * pi / 3)))],
)[axis]

# x², y² and z² in the same form
function _cartesian_quadratic_components(axis::Symbol)
    third = (0, Dict(0 => sqrt(4 * pi) / 3))
    return (
        x = [third, (2, Dict(0 => -sqrt(4 * pi / 45), 2 => sqrt(4 * pi / 15)))],
        y = [third, (2, Dict(0 => -sqrt(4 * pi / 45), 2 => -sqrt(4 * pi / 15)))],
        z = [third, (2, Dict(0 => sqrt(16 * pi / 45)))],
    )[axis]
end

function _precompute_cartesian_angular_couplings(
    lmax::Int,
    components::AbstractVector,
)
    lmax >= 0 || throw(ArgumentError("_precompute_cartesian_angular_couplings requires lmax >= 0"))
    Lrequired = maximum(component[1] for component in components)
    table = build_gaunt_table(lmax; Lmax = Lrequired, basis = :real)
    couplings = Dict{Tuple{Int,Int},Matrix{Float64}}()

    for l1 in 0:lmax, l2 in 0:lmax
        coupling = zeros(Float64, 2 * l1 + 1, 2 * l2 + 1)
        for (L, coeffs) in components
            gaunt_legal_triple(l1, l2, L) || continue
            for entry in gaunt_block(table, L, l1, l2)
                coefficient = get(coeffs, entry.M, 0.0)
                coefficient == 0.0 && continue
                coupling[entry.m1+l1+1, entry.m2+l2+1] += coefficient * Float64(entry.val)
            end
        end
        any(x -> !iszero(x), coupling) && (couplings[(l1, l2)] = coupling)
    end

    return couplings
end

function _assemble_shell_local_cartesian_operator_block(
    left_blocks::Dict{Int,Matrix{Float64}},
    right_blocks::Dict{Int,Matrix{Float64}},
    couplings::Dict{Tuple{Int,Int},Matrix{Float64}},
    left_dim::Int,
    right_dim::Int,
)
    block = zeros(Float64, left_dim, right_dim)
    for (l1, left) in pairs(left_blocks)
        for (l2, right) in pairs(right_blocks)
            coupling = get(couplings, (l1, l2), nothing)
            coupling === nothing && continue
            block .+= transpose(left) * coupling * right
        end
    end
    return block
end

function _assemble_atomic_injected_angular_cartesian_matrix(
    radial_matrix::AbstractMatrix{<:Real},
    assembly::AtomicShellLocalInjectedAngularAssembly,
    components::AbstractVector,
)
    moments, profiles, dims = assembly.shell_interaction_moment_blocks, assembly.profiles, assembly.shell_dimensions
    couplings = _precompute_cartesian_angular_couplings(_atomic_injected_angular_interaction_lmax_required(assembly), components)
    blocks = Dict{Tuple{ShellLocalAngularProfileKey,ShellLocalAngularProfileKey},Matrix{Float64}}()
    angular = [get!(blocks, (profiles[a].key, profiles[b].key)) do
        _assemble_shell_local_cartesian_operator_block(moments[a], moments[b], couplings, dims[a], dims[b])
    end for a in eachindex(profiles), b in eachindex(profiles)]
    return _symmetrize_matrix(_radial_times_angular((radial_matrix => angular,), _matrix_ranges(assembly.shell_offsets, dims)))
end

function _shell_angular_weights(moment_blocks::Dict{Int,Matrix{Float64}})
    haskey(moment_blocks, 0) ||
        throw(ArgumentError("shell-local moment blocks must contain the monopole L=0 block"))
    weights = sqrt(4 * pi) .* vec(moment_blocks[0][1, :])
    # The interaction is divided by these integrals. In the point sets of the library each is at least 0.88 of the usual size.
    smallest, usual = argmin(abs.(weights)), sqrt(4 * pi / length(weights))
    text = "function $smallest of the angular basis has the integral $(weights[smallest]) over the sphere, where $usual is usual. " *
        "The interaction is divided by it. Spread the points on the sphere more evenly."
    abs(weights[smallest]) <= 1.0e-12 && throw(ArgumentError(text))
    abs(weights[smallest]) < 0.3usual && @warn text maxlog = 1 _id = Symbol(text)
    return weights
end

function _scaled_shell_moment_block(moment_blocks::Dict{Int,Matrix{Float64}}, L::Int)
    haskey(moment_blocks, L) || return nothing
    weights = _shell_angular_weights(moment_blocks)
    return moment_blocks[L] ./ reshape(weights, 1, :)
end

function _angular_correlation_couplings(radial_ops, shell, moments)
    C = transpose(shell.injected_overlap)
    Q = [C[:,l^2+1:(l+1)^2] * transpose(C[:,l^2+1:(l+1)^2]) / sqrt(2l+1) for l in 0:shell.l_inject]
    n = length(radial_ops.shell_centers_r)
    couplings = [zeros(n, n) for _ in Q]
    for L in 0:maximum(keys(moments))
        mt = _scaled_shell_moment_block(moments, L)
        G = transpose(mt) * mt
        radial = _radial_multipole_on_demand(radial_ops, L)
        size(radial) == (n, n) && all(isfinite, radial) || throw(ArgumentError("radial multipoles must be finite and match the shell count"))
        for l in eachindex(Q)
            couplings[l] .+= (4pi/(2L+1) * sum(G .* Q[l] .* Q[1])) .* radial
        end
    end
    return couplings
end

function _angular_correlation_weights(H, inverse_r2, couplings)
    n = size(H, 1)
    identity = Matrix{Float64}(I, n, n)
    reference = eigen(Symmetric(kron(H, identity) + kron(identity, H) + Diagonal(vec(couplings[1]))), 1:1)
    E = only(reference.values)
    C = reshape(reference.vectors[:,1], n, n)
    weights = Matrix{Float64}[]
    for l in 1:length(couplings)-1
        H_l = H + (l*(l+1)/2) .* inverse_r2
        gap = 2eigmin(Symmetric(H_l)) - E
        reliable = isfinite(gap) && gap > sqrt(eps(Float64)) * max(1.0, abs(E), opnorm(H_l, Inf))
        push!(weights, reliable ? abs2.(couplings[l+1] .* C) ./ gap : fill(Inf, n, n))
    end
    return weights
end

# Ordered pairs form one union: an inner-inner pair is not charged twice.
function _angular_correlation_score(weights, keeps)
    return sum((weights[l][a,b] for l in eachindex(weights), a in eachindex(keeps), b in eachindex(keeps)
                if l > keeps[a] || l > keeps[b]); init=0.0)
end

function _angular_correlation_keeps(weights, required_l, cutoff)
    keeps = fill(length(weights), size(first(weights), 1))
    for a in 1:min(12, length(keeps))
        for l in required_l:length(weights)
            previous = keeps[a]
            keeps[a] = l
            _angular_correlation_score(weights, keeps) <= cutoff && break
            keeps[a] = previous
        end
    end
    return keeps
end

_atomic_injected_angular_interaction_lmax_required(assembly::AtomicShellLocalInjectedAngularAssembly) =
    maximum(maximum(keys(blocks)) for blocks in assembly.shell_interaction_moment_blocks)

# Resolve the multipole cap of the shell-local angular IDA interaction
#
#     V = sum_{L <= cap} 4 pi / (2L + 1) R_L(a, b) mt_L(a)' mt_L(b).
#
# `interaction_lmax`:
# - `:auto` (default): every L carried by the shell interaction moment tables, i.e.
#   `maximum(shell_interaction_lcap)`. Radial multipoles beyond those stored in `radial_ops` are
#   evaluated on demand from its retained quadrature samples.
# - `:stored`: the pre-2026-10 behaviour, `L <= min(stored radial multipoles, moment tables)`.
#   It reproduces the old cap (with `atomic_operators(...; lmax)` that is L <= 2 lmax). Values agree
#   with pre-2026-10 payloads to ~1e-14 relative, not bitwise, because the radial kernel changed.
# - an integer: an explicit cap, clipped to the moment tables.
function _atomic_injected_angular_interaction_lmax_plan(
    radial_ops::RadialAtomicOperators,
    assembly::AtomicShellLocalInjectedAngularAssembly,
    interaction_lmax::Union{Symbol,Integer},
)
    required = _atomic_injected_angular_interaction_lmax_required(assembly)
    stored = _stored_multipole_lmax(radial_ops)
    if interaction_lmax === :auto
        used = required
    elseif interaction_lmax === :stored
        used = min(stored, required)
    elseif interaction_lmax isa Integer
        !(interaction_lmax isa Bool) && interaction_lmax >= 0 ||
            throw(ArgumentError("interaction_lmax must be a nonnegative integer, not Boolean"))
        used = Int(min(interaction_lmax, required))
    else
        throw(
            ArgumentError(
                "interaction_lmax must be :auto, :stored, or a nonnegative integer; got $(repr(interaction_lmax))",
            ),
        )
    end
    used <= stored || _radial_multipoles_extendable(radial_ops) || throw(
        ArgumentError(
            "the angular interaction needs radial multipoles through L = $(used) (the shell interaction " *
            "moment tables reach L = $(required)), but radial_ops stores only L <= $(stored) and carries no " *
            "quadrature samples to extend them. Rebuild the radial operators with " *
            "atomic_operators(...; multipole_lmax = $(required)), or pass interaction_lmax = :stored to " *
            "accept the truncated interaction",
        ),
    )
    return (
        interaction_lmax = used,
        interaction_lmax_required = required,
        multipole_lmax_stored = stored,
        interaction_truncated = used < required,
        interaction_lmax_mode = interaction_lmax isa Integer ? :explicit : interaction_lmax,
    )
end

_external_interaction_lmax_plan(mode::Symbol = :external) = (
    interaction_lmax = missing,
    interaction_lmax_required = missing,
    multipole_lmax_stored = missing,
    interaction_truncated = missing,
    interaction_lmax_mode = mode,
)

function _assemble_atomic_injected_angular_interaction_with_plan(
    radial_ops::RadialAtomicOperators,
    assembly::AtomicShellLocalInjectedAngularAssembly;
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    plan = _atomic_injected_angular_interaction_lmax_plan(radial_ops, assembly, interaction_lmax)
    interaction = _sum_over_multipoles(L -> _radial_multipole_on_demand(radial_ops, L),
        (shell, L) -> _scaled_shell_moment_block(assembly.shell_interaction_moment_blocks[shell], L),
        _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions), plan.interaction_lmax)
    return interaction, plan
end

# V = Σ_L 4π/(2L+1) R_L[a, b] Σ_M m_LM[aα] m_LM[bβ], summed for each pair of shells. `radial(L)` is the matrix R_L, and `moments(shell, L)` the matrix m, or
# nothing if the functions of the shell have no moments with this L.
function _sum_over_multipoles(radial, moments, shell_ranges, lmax)
    interaction = zeros(last(shell_ranges[end]), last(shell_ranges[end]))
    for L in 0:lmax
        prefactor = 4 * pi / (2 * L + 1)
        radial_block = radial(L)
        scaled_blocks = [moments(a, L) for a in eachindex(shell_ranges)]
        for (a, ia) in enumerate(shell_ranges), (b, ib) in enumerate(shell_ranges)
            left, right = scaled_blocks[a], scaled_blocks[b]
            (left === nothing || right === nothing) && continue
            interaction[ia, ib] .+= prefactor .* radial_block[a, b] .* (transpose(left) * right)
        end
    end
    return 0.5 .* (interaction .+ transpose(interaction))
end

"""
    atomic_interaction(radial_operators, angular_assembly; interaction_lmax = :auto)

Interaction between the electrons of an atom in functions `χ_a(r)/r · φ_α(Ω)`, where every radial function has its own angular
basis (`build_atomic_shell_local_angular_assembly`):

    V[aα, bβ] = Σ_L 4π/(2L+1) R_L[a, b] Σ_M m_LM[aα] m_LM[bβ],

with `R_L` from [`multipole`](@ref) and `m_LM` from [`angular_moments`](@ref) with `divide_by_integrals = true`. V is already divided by
the integrals of the functions, so electrons with the occupations n repel each other with ½ nᵀ V n before exchange. All
functions of the first radial function come first, then those of the next.

`interaction_lmax = :auto` takes every L in which the functions have moments. A number stops the sum there, and `:stored` at the
last L that `atomic_operators` has stored. The angular benchmark of an atom (`build_atomic_injected_angular_one_body_benchmark`)
can take the place of the first two arguments.

```julia
stretch = AsinhMapping(c = 0.05, s = 0.2)
basis = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = stretch))
operators = atomic_operators(basis, radial_quadrature(basis); Z = 2.0, lmax = 1)
sphere = shell_local_angular_profile(32)
shells = build_atomic_shell_local_angular_assembly(centers(basis), fill(sphere, length(basis)))
V = atomic_interaction(operators, shells)
```
"""
function atomic_interaction(
    radial_operators::RadialAtomicOperators,
    angular_assembly::AtomicShellLocalInjectedAngularAssembly;
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    _check_shell_radii(radial_operators.shell_centers_r, angular_assembly)
    return first(_assemble_atomic_injected_angular_interaction_with_plan(radial_operators, angular_assembly; interaction_lmax))
end

atomic_interaction(benchmark::AtomicInjectedAngularOneBodyBenchmark; interaction_lmax::Union{Symbol,Integer} = :auto) =
    atomic_interaction(benchmark.radial_operators, benchmark.angular_assembly; interaction_lmax)

const _assemble_atomic_injected_angular_interaction = atomic_interaction   # programs use this older name

function _restricted_density_density_fock(
    one_body::AbstractMatrix{<:Real},
    interaction::AbstractMatrix{<:Real},
    density::AbstractMatrix{<:Real},
)
    rho = _symmetrize_matrix(density)
    return _symmetrize_matrix(one_body + 2.0 .* Diagonal(interaction * diag(rho)) - rho .* interaction)
end

function _restricted_density_density_energy(h::Matrix{Float64}, V::Matrix{Float64}, rho::Matrix{Float64})
    occupations = diag(rho)
    return 2.0 * tr(rho * h) + 2.0 * dot(occupations, V * occupations) - dot(vec(rho), vec(V .* rho))
end

function _closed_shell_density_density_scf(
    one_body::AbstractMatrix{<:Real},
    overlap::AbstractMatrix{<:Real},
    interaction::AbstractMatrix{<:Real};
    nelec::Int = 2,
    maxiter::Int = 50,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
)
    iseven(nelec) || throw(ArgumentError("_closed_shell_density_density_scf requires an even electron count"))
    maxiter >= 1 || throw(ArgumentError("_closed_shell_density_density_scf requires maxiter >= 1"))
    0 <= damping < 1 || throw(ArgumentError("_closed_shell_density_density_scf requires 0 <= damping < 1"))
    tol > 0 || throw(ArgumentError("_closed_shell_density_density_scf requires tol > 0"))

    norb = size(one_body, 1)
    size(one_body) == (norb, norb) || throw(DimensionMismatch("one_body must be square"))
    size(overlap) == (norb, norb) || throw(DimensionMismatch("overlap must have the same size as one_body"))
    size(interaction) == (norb, norb) || throw(DimensionMismatch("interaction must have the same size as one_body"))

    nocc = nelec ÷ 2
    nocc <= norb || throw(ArgumentError("occupied closed-shell orbital count cannot exceed the basis dimension"))

    H, V = _symmetrize_matrix(one_body), _symmetrize_matrix(interaction)
    # The functions should be orthonormal. How far they are from it is only reported.
    overlap_identity_error = opnorm(_symmetrize_matrix(overlap) - I, Inf)
    function lowest_orbitals(fock)
        values, vectors = eigen(Symmetric(fock))
        occupied = vectors[:, 1:nocc]
        return values, vectors, occupied, _symmetrize_matrix(occupied * transpose(occupied))
    end

    density = last(lowest_orbitals(H))
    energies, residuals = Float64[], Float64[]
    energy_change, converged, result = Inf, false, nothing
    for _ in 1:maxiter
        density_new = last(lowest_orbitals(_restricted_density_density_fock(H, V, density)))
        density = _symmetrize_matrix((1 - damping) .* density_new .+ damping .* density)
        fock = _restricted_density_density_fock(H, V, density)
        orbital_energies, coefficients, occupied_coefficients, projector = lowest_orbitals(fock)
        energy = _restricted_density_density_energy(H, V, density)
        residual = opnorm(projector - density, Inf)
        energy_change = isempty(energies) ? Inf : abs(energy - energies[end])
        push!(energies, energy)
        push!(residuals, residual)
        result = (; density, occupations = 2.0 .* diag(density), fock, coefficients, occupied_coefficients, orbital_energies, energy)
        converged = residual <= tol && energy_change <= tol
        converged && break
    end

    electron_count = sum(result.occupations)
    return merge(result, (;
        energies,
        residuals,
        iterations = length(energies),
        converged,
        energy_change,
        electron_count,
        electron_count_error = abs(electron_count - nelec),
        max_occupation = maximum(result.occupations),
        min_occupation = minimum(result.occupations),
        overlap_identity_error,
    ))
end

"""
    build_atomic_injected_angular_one_body_benchmark(radial_operators; shell_orders, kwargs...)

h for one electron in an atom, in radial functions times angular gausslets. `radial_operators` comes from [`atomic_operators`](@ref),
`shell_orders` has a number of points on the sphere for each radial function, and the further keywords are those of
[`build_atomic_shell_local_angular_assembly`](@ref).

The result is an [`AtomicInjectedAngularOneBodyBenchmark`](@ref) with the matrix `hamiltonian`. V comes from [`atomic_interaction`](@ref).
"""
function build_atomic_injected_angular_one_body_benchmark(radial_ops::RadialAtomicOperators; kwargs...)
    assembly = build_atomic_shell_local_angular_assembly(radial_ops.shell_centers_r; kwargs...)
    return build_atomic_injected_angular_one_body_benchmark(radial_ops, assembly)
end

"""
    build_atomic_injected_angular_one_body_benchmark(radial_operators, assembly)

The same with angular bases of your choice, from [`build_atomic_shell_local_angular_assembly`](@ref).
"""
function build_atomic_injected_angular_one_body_benchmark(
    radial_ops::RadialAtomicOperators,
    assembly::AtomicShellLocalInjectedAngularAssembly,
)
    _check_shell_radii(radial_ops.shell_centers_r, assembly)
    shell_ranges = _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions)
    inverse_r2 = centrifugal(radial_ops, 1)
    radial_one_body = radial_ops.kinetic + radial_ops.nuclear
    overlap = _radial_times_angular((radial_ops.overlap => assembly.overlap_blocks,), shell_ranges)
    hamiltonian = _radial_times_angular((radial_one_body => assembly.overlap_blocks, inverse_r2 => assembly.kinetic_blocks), shell_ranges)

    # The same between the harmonics
    exact_common_lmax = minimum(assembly.shell_exact_lmax)
    exact_channels = ylm_channels(exact_common_lmax)
    identity = Matrix{Float64}(I, length(exact_channels), length(exact_channels))
    exact_kinetic = Matrix(Diagonal(_kinetic_eigenvalue.(exact_channels.channel_data)))
    exact_overlap = kron(radial_ops.overlap, identity)
    exact_hamiltonian = kron(radial_one_body, identity) + kron(inverse_r2, exact_kinetic)
    exact_transform = _assembly_exact_channel_transform(assembly, exact_channels)

    return AtomicInjectedAngularOneBodyBenchmark(radial_ops, assembly, shell_ranges, overlap, hamiltonian, inverse_r2,
        exact_common_lmax, exact_channels, exact_transform, exact_overlap, exact_hamiltonian)
end

"""
    build_atomic_injected_angular_cartesian_moments(one_body; radial_basis = nothing, radial_grid = nothing, overlap_tol = 1e-8)

The matrices of x, y, z, x², y², z² and r² between the functions of an atom, for example for its polarizability. `one_body` comes from
[`build_atomic_injected_angular_one_body_benchmark`](@ref), and the result is an [`AtomicInjectedAngularCartesianMomentBundle`](@ref).

The radial integrals use the points that [`atomic_operators`](@ref) has kept, and must give its overlaps to `overlap_tol`. Operators from
an old file may have none, and then the call stops. If you give the radial basis and its grid, the call checks that they are the same.
"""
function build_atomic_injected_angular_cartesian_moments(
    benchmark::AtomicInjectedAngularOneBodyBenchmark;
    radial_basis::Union{Nothing,RadialBasis} = nothing,
    radial_grid::Union{Nothing,RadialQuadratureGrid} = nothing,
    overlap_tol::Real = 1.0e-8,
)
    assembly = benchmark.angular_assembly
    samples = _checked_radial_samples(benchmark.radial_operators, radial_basis, radial_grid, overlap_tol)
    radial_r, radial_r2 = [_radial_polynomial_matrix(samples.points, samples.weights, samples.values; power) for power in 1:2]
    axes = (:x, :y, :z)
    dipoles = [_assemble_atomic_injected_angular_cartesian_matrix(radial_r, assembly, _cartesian_dipole_components(axis)) for axis in axes]
    squares = [_assemble_atomic_injected_angular_cartesian_matrix(radial_r2, assembly, _cartesian_quadratic_components(axis)) for axis in axes]
    R2 = _symmetrize_matrix(_radial_times_angular((radial_r2 => assembly.overlap_blocks,), benchmark.shell_ranges))
    return AtomicInjectedAngularCartesianMomentBundle(benchmark.radial_operators, assembly, benchmark.shell_ranges, benchmark.exact_common_lmax,
        radial_basis === nothing ? :retained_quadrature_samples : :explicit_basis_and_grid, copy(benchmark.overlap), dipoles..., squares..., R2)
end

"""
    build_atomic_injected_angular_cartesian_moments(radial_operators, assembly; kwargs...)

The same from the radial matrices and the angular bases.
"""
function build_atomic_injected_angular_cartesian_moments(
    radial_ops::RadialAtomicOperators,
    assembly::AtomicShellLocalInjectedAngularAssembly;
    kwargs...,
)
    benchmark = build_atomic_injected_angular_one_body_benchmark(radial_ops, assembly)
    return build_atomic_injected_angular_cartesian_moments(benchmark; kwargs...)
end

"""
    build_atomic_injected_angular_cartesian_moments(radial_operators; shell_orders, kwargs...)

The same with the library's point sets. The further keywords are `radial_basis`, `radial_grid` and `overlap_tol` as above, and those of
[`build_atomic_shell_local_angular_assembly`](@ref).
"""
function build_atomic_injected_angular_cartesian_moments(
    radial_ops::RadialAtomicOperators;
    radial_basis::Union{Nothing,RadialBasis} = nothing,
    radial_grid::Union{Nothing,RadialQuadratureGrid} = nothing,
    overlap_tol::Real = 1.0e-8,
    kwargs...,
)
    benchmark = build_atomic_injected_angular_one_body_benchmark(radial_ops; kwargs...)
    return build_atomic_injected_angular_cartesian_moments(benchmark; radial_basis, radial_grid, overlap_tol)
end

"""
    atomic_injected_angular_one_body_diagnostics(one_body)

How exact h is, compared with the same radial functions times spherical harmonics. The result has many fields. The most useful are

- `benchmark_ground_state_energy` and `exact_ground_state_energy`, the lowest energies in the angular gausslets and in the harmonics, and
  `benchmark_ground_state_error`, their difference;
- `projected_exact_low_eigenvalue_error`, the largest difference among the four lowest energies, when h of the angular gausslets is taken
  between the harmonics that they describe exactly;
- `min_overlap_eigenvalue`, which is 1 for orthonormal functions.
"""
function atomic_injected_angular_one_body_diagnostics(
    benchmark::AtomicInjectedAngularOneBodyBenchmark,
)
    projected_exact_overlap =
        benchmark.exact_transform * benchmark.overlap * transpose(benchmark.exact_transform)
    projected_exact_hamiltonian =
        benchmark.exact_transform * benchmark.hamiltonian * transpose(benchmark.exact_transform)
    benchmark_eigenvalues = _generalized_spectrum(benchmark.hamiltonian, benchmark.overlap)
    exact_eigenvalues = _generalized_spectrum(benchmark.exact_hamiltonian, benchmark.exact_overlap)
    projected_exact_eigenvalues =
        _generalized_spectrum(projected_exact_hamiltonian, projected_exact_overlap)
    ncompare = min(4, length(projected_exact_eigenvalues), length(exact_eigenvalues))

    return (
        nshells = length(benchmark.angular_assembly.shells),
        total_dim = size(benchmark.overlap, 1),
        shell_orders = copy(benchmark.angular_assembly.shell_orders),
        shell_dimensions = copy(benchmark.angular_assembly.shell_dimensions),
        exact_common_lmax = benchmark.exact_common_lmax,
        exact_channel_count = length(benchmark.exact_channels),
        overlap_symmetry_error = opnorm(benchmark.overlap - transpose(benchmark.overlap), Inf),
        hamiltonian_symmetry_error = opnorm(benchmark.hamiltonian - transpose(benchmark.hamiltonian), Inf),
        min_overlap_eigenvalue = minimum(eigvals(Symmetric(benchmark.overlap))),
        projected_exact_overlap_error = opnorm(projected_exact_overlap - benchmark.exact_overlap, Inf),
        projected_exact_hamiltonian_error = opnorm(projected_exact_hamiltonian - benchmark.exact_hamiltonian, Inf),
        benchmark_ground_state_energy = benchmark_eigenvalues[1],
        exact_ground_state_energy = exact_eigenvalues[1],
        benchmark_ground_state_error = abs(benchmark_eigenvalues[1] - exact_eigenvalues[1]),
        projected_exact_low_eigenvalue_count = ncompare,
        projected_exact_low_eigenvalues = projected_exact_eigenvalues[1:ncompare],
        exact_low_eigenvalues = exact_eigenvalues[1:ncompare],
        projected_exact_low_eigenvalue_error =
            maximum(abs.(projected_exact_eigenvalues[1:ncompare] .- exact_eigenvalues[1:ncompare])),
    )
end

function _apply_density_density_two_electron_hamiltonian!(
    out::AbstractVector{Float64},
    coefficients::AbstractVector{<:Real},
    one_body_orbital::AbstractMatrix{<:Real},
    interaction::AbstractMatrix{<:Real},
)
    norb = size(one_body_orbital, 1)
    length(coefficients) == norb^2 ||
        throw(DimensionMismatch("coefficient vector length must match the product-space dimension"))
    X = reshape(Vector{Float64}(coefficients), norb, norb)
    H = Matrix{Float64}(one_body_orbital)
    V = transpose(Matrix{Float64}(interaction))
    Y = H * X + X * transpose(H) + V .* X
    out .= vec(Y)
    return out
end

"""
    build_atomic_injected_angular_hf_style_benchmark(radial_operators; nelec = 2, shell_orders, maxiter = 50, damping = 0.25, tol = 1e-8, kwargs...)

Hartree–Fock for an atom with closed shells and `nelec` electrons, in radial functions times angular gausslets, and in the same radial
functions times spherical harmonics. Check `converged` in both `scf_result` and `exact_scf_result` before comparing their energies.
The second calculation includes all harmonics up to `one_body.exact_common_lmax`. Compare only closed shells.
The interaction `interaction` is [already divided by the integrals](@ref "Is V divided by the integrals?").

`nelec` must be even. Each step takes the part `damping` of the old density and the rest of the new one, until the change is below `tol`.
`interaction_lmax` limits L in the repulsion, see [`atomic_interaction`](@ref). The further keywords are those of
[`build_atomic_shell_local_angular_assembly`](@ref). It also says where the numbers of points come from if you give no `shell_orders`.
"""
function build_atomic_injected_angular_hf_style_benchmark(
    radial_ops::RadialAtomicOperators;
    nelec::Int = 2,
    maxiter::Int = 50,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
    interaction_lmax::Union{Symbol,Integer} = :auto,
    kwargs...,
)
    one_body = build_atomic_injected_angular_one_body_benchmark(radial_ops; kwargs...)
    return build_atomic_injected_angular_hf_style_benchmark(radial_ops, one_body; nelec, maxiter, damping, tol, interaction_lmax)
end

function build_atomic_injected_angular_hf_style_benchmark(
    radial_ops::RadialAtomicOperators,
    one_body::AtomicInjectedAngularOneBodyBenchmark;
    nelec::Int = 2,
    maxiter::Int = 50,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    mine = one_body.radial_operators
    same(a, b) = size(a) == size(b) && isapprox(a, b; rtol = 1.0e-12)
    same(mine.overlap, radial_ops.overlap) && same(mine.kinetic, radial_ops.kinetic) && same(mine.nuclear, radial_ops.nuclear) &&
        same(one_body.inverse_r2, centrifugal(radial_ops, 1)) || throw(ArgumentError(
        "the radial operators are not those of the one-body benchmark: another nucleus, other radial functions or another grid"))
    interaction, interaction_lmax_plan = _assemble_atomic_injected_angular_interaction_with_plan(
        radial_ops,
        one_body.angular_assembly;
        interaction_lmax,
    )
    exact_ida_reference = atomic_ida_operators(radial_ops; lmax = one_body.exact_common_lmax)

    scf_result = _closed_shell_density_density_scf(
        one_body.hamiltonian,
        one_body.overlap,
        interaction;
        nelec = nelec,
        maxiter = maxiter,
        damping = damping,
        tol = tol,
    )
    # With occupied p functions the reference needs the exchange between different harmonics, so it takes the complete interaction.
    exact = uhf_scf(exact_ida_reference; nalpha = nelec ÷ 2, nbeta = nelec ÷ 2, maxiter, damping, tol)
    exact_scf_result = (;
        exact.energy,
        exact.energies,
        exact.residuals,
        exact.energy_change,
        exact.iterations,
        exact.converged,
        orbital_energies = exact.orbital_energies_alpha,
        electron_count_error = abs(2 * tr(exact.density_alpha) - nelec),
    )
    # In a partly filled shell the reference puts electrons of different spin into different orbitals, and the angular gausslets do not. In a
    # closed shell every m holds as many electrons as m = 0.
    held = Dict{Tuple{Int,Int},Float64}()
    for (i, orbital) in enumerate(orbitals(exact_ida_reference))
        lm = (orbital.channel.l, orbital.channel.m)
        held[lm] = get(held, lm, 0.0) + exact.density_alpha[i, i]
    end
    maximum(abs(n - held[(l, 0)]) for ((l, m), n) in held) < 1.0e-3 || @warn "The reference in spherical harmonics has a partly " *
        "filled shell. There it is in another state than the angular gausslets, so do not compare the two energies." nelec
    for (result, functions) in ((scf_result, "angular gausslets"), (exact_scf_result, "spherical harmonics"))
        result.converged || @warn "The Hartree–Fock energy in the $functions is not converged. Use more steps (`maxiter`) or " *
            "keep a larger part of the old density in each step (`damping`, below 1)." energy = result.energy last_change =
            result.energy_change residual = last(result.residuals) maxiter damping tol
    end

    return AtomicInjectedAngularHFStyleBenchmark(
        one_body,
        interaction,
        exact_ida_reference,
        scf_result,
        exact_scf_result,
        interaction_lmax_plan,
    )
end

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(radial_operators; nelec, nup, ndn, shell_orders, interaction_lmax = :auto, kwargs...)

h, V and starting orbitals for [HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl), for an atom in radial functions times angular gausslets.
The result is an [`AtomicInjectedAngularHFDMRGHFAdapter`](@ref), and [`run_atomic_injected_angular_hfdmrg_hf`](@ref) runs HFDMRG with it.

- `radial_operators` comes from [`atomic_operators`](@ref), and `shell_orders` has a number of points on the sphere for each radial
  function. The further keywords are those of [`build_atomic_shell_local_angular_assembly`](@ref).
- Without `nup` and `ndn` the call divides `nelec` electrons between the two spins. If you give `nelec` and one of the two, the other spin gets the rest.
  Without `nelec` a spin that you leave out gets one electron.
- V is [already divided by the integrals](@ref "Is V divided by the integrals?") of the functions. It comes from
  [`atomic_interaction`](@ref), which explains `interaction_lmax`.
"""
function build_atomic_injected_angular_hfdmrg_hf_adapter(
    radial_ops::RadialAtomicOperators;
    nelec::Union{Nothing,Int} = nothing,
    maxiter = nothing,
    damping = nothing,
    tol = nothing,
    nup::Union{Nothing,Int} = nothing,
    ndn::Union{Nothing,Int} = nothing,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    interaction_lmax::Union{Symbol,Integer} = :auto,
    kwargs...,
)
    all(isnothing, (maxiter, damping, tol)) ||
        @warn "maxiter, damping and tol have no effect here, because no Hartree-Fock iteration runs in this call"
    given_nup = isnothing(nup) && !isnothing(psiup0) ? size(psiup0, 2) : nup
    given_ndn = isnothing(ndn) && !isnothing(psidn0) ? size(psidn0, 2) : ndn
    default_nup, default_ndn = _default_angular_hfdmrg_spin_counts_from_nelec(something(nelec, 2))
    if !isnothing(nelec)
        isnothing(given_ndn) || (default_nup = nelec - given_ndn)
        isnothing(given_nup) || (default_ndn = nelec - given_nup)
    end
    resolved_nup, resolved_ndn = something(given_nup, default_nup), something(given_ndn, default_ndn)
    isnothing(nelec) || resolved_nup + resolved_ndn == nelec && min(resolved_nup, resolved_ndn) >= 0 ||
        throw(ArgumentError("nelec = $nelec does not fit $resolved_nup + $resolved_ndn electrons of the two spins"))
    one_body = build_atomic_injected_angular_one_body_benchmark(radial_ops; kwargs...)
    return build_atomic_injected_angular_hfdmrg_hf_adapter(one_body; nup = resolved_nup, ndn = resolved_ndn, psiup0, psidn0, interaction_lmax)
end

"""
    build_atomic_injected_angular_hfdmrg_hf_seeds(one_body; nup = 1, ndn = nup)

Orbitals from which HFDMRG can start: the lowest `nup` and `ndn` states of h (`psiup0`, `psidn0`).
"""
function build_atomic_injected_angular_hfdmrg_hf_seeds(
    benchmark::AtomicInjectedAngularOneBodyBenchmark;
    nup::Int = 1,
    ndn::Int = nup,
)
    coefficients = Matrix{Float64}(eigen(Symmetric(Matrix{Float64}(benchmark.hamiltonian))).vectors)
    norb = size(coefficients, 1)
    _validate_hfdmrg_spin_count(nup, norb, "nup")
    _validate_hfdmrg_spin_count(ndn, norb, "ndn")
    psiup0 = nup == 0 ? zeros(Float64, norb, 0) : Matrix{Float64}(coefficients[:, 1:nup])
    psidn0 = ndn == 0 ? zeros(Float64, norb, 0) : Matrix{Float64}(coefficients[:, 1:ndn])
    return (
        psiup0 = psiup0,
        psidn0 = psidn0,
        psiup0_source = :default_one_body_orbitals,
        psidn0_source = :default_one_body_orbitals,
    )
end

build_atomic_injected_angular_hfdmrg_hf_seeds(
    benchmark::AtomicInjectedAngularHFStyleBenchmark;
    nup::Int = size(benchmark.scf_result.occupied_coefficients, 2),
    ndn::Int = nup,
) = build_atomic_injected_angular_hfdmrg_hf_seeds(benchmark.one_body; nup, ndn)

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(one_body; interaction = nothing, nup = 1, ndn = nup, psiup0, psidn0, interaction_lmax = :auto)

The same with h from [`build_atomic_injected_angular_one_body_benchmark`](@ref), so with angular bases of your choice. `interaction` can be
a V of your own. `psiup0` and `psidn0` hold starting orbitals in their columns. Without them the lowest states of h are taken.
"""
function build_atomic_injected_angular_hfdmrg_hf_adapter(
    benchmark::AtomicInjectedAngularOneBodyBenchmark;
    interaction::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    nup::Int = 1,
    ndn::Int = nup,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    hf_style::Union{Nothing,AtomicInjectedAngularHFStyleBenchmark} = nothing,
    interaction_lmax::Union{Nothing,Symbol,Integer} = nothing,
)
    norb = size(benchmark.hamiltonian, 1)
    _validate_hfdmrg_spin_count(nup, norb, "nup")
    _validate_hfdmrg_spin_count(ndn, norb, "ndn")

    resolved_interaction, interaction_lmax_plan =
        if interaction === nothing
            _assemble_atomic_injected_angular_interaction_with_plan(
                benchmark.radial_operators,
                benchmark.angular_assembly;
                interaction_lmax = isnothing(interaction_lmax) ? :auto : interaction_lmax,
            )
        else
            isnothing(interaction_lmax) ||
                throw(ArgumentError("interaction_lmax cannot be enforced on an external interaction"))
            forwarded = hf_style !== nothing && hf_style.one_body === benchmark &&
                        hf_style.interaction === interaction
            (
                Matrix{Float64}(interaction),
                forwarded ? hf_style.interaction_lmax_plan : _external_interaction_lmax_plan(),
            )
        end
    size(resolved_interaction) == (norb, norb) ||
        throw(DimensionMismatch("interaction must have size ($norb, $norb)"))

    default_seeds =
        psiup0 === nothing || psidn0 === nothing ?
        build_atomic_injected_angular_hfdmrg_hf_seeds(benchmark; nup = nup, ndn = ndn) :
        nothing

    overlap = benchmark.overlap
    overlap_identity_error =
        opnorm(overlap - Matrix{Float64}(I, size(overlap, 1), size(overlap, 2)), Inf)
    resolved_psiup0 =
        psiup0 === nothing ?
        default_seeds.psiup0 :
        _validated_hfdmrg_seed(psiup0, norb, nup, "psiup0")
    resolved_psidn0 =
        psidn0 === nothing ?
        default_seeds.psidn0 :
        _validated_hfdmrg_seed(psidn0, norb, ndn, "psidn0")
    psiup0_source = psiup0 === nothing ? default_seeds.psiup0_source : :explicit_seed
    psidn0_source = psidn0 === nothing ? default_seeds.psidn0_source : :explicit_seed
    solver_mode =
        _angular_hfdmrg_solver_mode(
            nup,
            ndn,
            resolved_psiup0,
            resolved_psidn0,
        )

    return AtomicInjectedAngularHFDMRGHFAdapter(
        benchmark,
        hf_style,
        :dense_density_density,
        solver_mode,
        Matrix{Float64}(benchmark.hamiltonian),
        resolved_interaction,
        resolved_psiup0,
        resolved_psidn0,
        psiup0_source,
        psidn0_source,
        nup,
        ndn,
        overlap_identity_error,
        interaction_lmax_plan,
    )
end

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(hartree_fock; nup, ndn = nup, psiup0, psidn0)

The same with h and V from [`build_atomic_injected_angular_hf_style_benchmark`](@ref).
"""
build_atomic_injected_angular_hfdmrg_hf_adapter(
    benchmark::AtomicInjectedAngularHFStyleBenchmark;
    nup::Int = size(benchmark.scf_result.occupied_coefficients, 2),
    ndn::Int = nup,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
) = build_atomic_injected_angular_hfdmrg_hf_adapter(
    benchmark.one_body; interaction = benchmark.interaction, nup, ndn, psiup0, psidn0, hf_style = benchmark)

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(two_electrons; kwargs...)

The same with h and V from [`build_atomic_injected_angular_small_ed_benchmark`](@ref).
"""
build_atomic_injected_angular_hfdmrg_hf_adapter(benchmark::AtomicInjectedAngularSmallEDBenchmark; kwargs...) =
    build_atomic_injected_angular_hfdmrg_hf_adapter(benchmark.hf_style; kwargs...)

"""
    build_atomic_injected_angular_hfdmrg_payload(args...; kwargs...)

Another name of [`build_atomic_injected_angular_hfdmrg_hf_adapter`](@ref). V in the result is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions.
"""
build_atomic_injected_angular_hfdmrg_payload(args...; kwargs...) = build_atomic_injected_angular_hfdmrg_hf_adapter(args...; kwargs...)

"""
    atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(adapter)

A summary of what is handed to HFDMRG: the numbers of functions and electrons, how far the functions and the starting orbitals are from
orthonormal, and up to which l the interaction goes.
"""
function atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(
    adapter::AtomicInjectedAngularHFDMRGHFAdapter,
)
    return (
        route = adapter.route,
        solver_mode = adapter.solver_mode,
        basis_dim = size(adapter.hamiltonian, 1),
        nup = adapter.nup,
        ndn = adapter.ndn,
        psiup0_source = adapter.psiup0_source,
        psidn0_source = adapter.psidn0_source,
        shell_orders = copy(adapter.one_body.angular_assembly.shell_orders),
        exact_common_lmax = adapter.one_body.exact_common_lmax,
        adapter.interaction_lmax_plan...,
        overlap_identity_error = adapter.overlap_identity_error,
        hamiltonian_symmetry_error =
            opnorm(adapter.hamiltonian - transpose(adapter.hamiltonian), Inf),
        interaction_symmetry_error =
            opnorm(adapter.interaction - transpose(adapter.interaction), Inf),
        psiup0_orthogonality_error =
            opnorm(transpose(adapter.psiup0) * adapter.psiup0 - Matrix{Float64}(I, adapter.nup, adapter.nup), Inf),
        psidn0_orthogonality_error =
            opnorm(transpose(adapter.psidn0) * adapter.psidn0 - Matrix{Float64}(I, adapter.ndn, adapter.ndn), Inf),
        has_benchmark_reference = adapter.hf_style !== nothing,
        benchmark_full_energy =
            adapter.hf_style === nothing ? missing : adapter.hf_style.scf_result.energy,
        benchmark_full_converged =
            adapter.hf_style === nothing ? missing : adapter.hf_style.scf_result.converged,
        benchmark_exact_energy =
            adapter.hf_style === nothing ? missing : adapter.hf_style.exact_scf_result.energy,
        benchmark_exact_converged =
            adapter.hf_style === nothing ? missing : adapter.hf_style.exact_scf_result.converged,
    )
end

"""
    run_atomic_injected_angular_hfdmrg_hf(adapter; maxiter = 40, cutoff = 1e-10, blocksize, nblockcenter = 1, scf_cutoff = cutoff / 10, verbose = false)

Hartree–Fock with [HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl) for an atom from
[`build_atomic_injected_angular_hfdmrg_payload`](@ref). The result has `energy` and the orbitals `psiup` and `psidn`. HFDMRG is not part of
this library: install it and say `using HFDMRG` first, or pass the module as `hfmod`. The other keywords go to `HFDMRG.solve_hfdmrg`.
"""
function run_atomic_injected_angular_hfdmrg_hf(
    adapter::AtomicInjectedAngularHFDMRGHFAdapter;
    hfmod = nothing,
    nblockcenter::Int = 1,
    maxiter::Int = 40,
    blocksize::Union{Nothing,Int} = nothing,
    cutoff::Real = 1.0e-10,
    scf_cutoff::Real = cutoff / 10,
    verbose::Bool = false,
)
    hf = _resolve_hfdmrg_module(hfmod)
    resolved_blocksize = something(blocksize, _default_angular_hfdmrg_blocksize(size(adapter.hamiltonian, 1)))
    seeds = adapter.solver_mode == :restricted_closed_shell ? (adapter.psiup0,) : (adapter.psiup0, adapter.psidn0)
    psiup, psidn, energy = hf.solve_hfdmrg(adapter.hamiltonian, adapter.interaction, seeds...;
        nblockcenter, maxiter, blocksize = resolved_blocksize, cutoff, scf_cutoff, verbose)
    return (
        psiup = psiup,
        psidn = psidn,
        energy = energy,
        route = adapter.route,
        solver_mode = adapter.solver_mode,
        nblockcenter = nblockcenter,
        maxiter = maxiter,
        blocksize = resolved_blocksize,
        cutoff = cutoff,
        scf_cutoff = scf_cutoff,
    )
end

run_atomic_injected_angular_hfdmrg_hf(
    benchmark::Union{AtomicInjectedAngularHFStyleBenchmark,AtomicInjectedAngularSmallEDBenchmark};
    nup::Int = _default_angular_hfdmrg_spin_count(benchmark),
    ndn::Int = nup,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    kwargs...,
) = run_atomic_injected_angular_hfdmrg_hf(build_atomic_injected_angular_hfdmrg_hf_adapter(benchmark; nup, ndn, psiup0, psidn0); kwargs...)

"""
    build_atomic_injected_angular_small_ed_benchmark(radial_operators; shell_orders, kwargs...)

The exact ground state of two electrons in an atom, in radial functions times angular gausslets. V is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions. The keywords are those of
[`build_atomic_injected_angular_hf_style_benchmark`](@ref). The energy is in `lanczos_result.value`.

For usual radial bases it does not converge in the 500 steps that it takes, and the call warns. The energy of He is then 0.01 mHa too high for a coarse radial basis
(`c = 0.3, s = 1.0`) and some mHa for finer ones. The short iteration on the page [First steps](@ref) converges in about 15 steps.
"""
function build_atomic_injected_angular_small_ed_benchmark(radial_ops::RadialAtomicOperators; nelec::Int = 2, kwargs...)
    nelec == 2 || throw(ArgumentError("this calculation is for two electrons, but nelec = $nelec"))
    return build_atomic_injected_angular_small_ed_benchmark(
        radial_ops, build_atomic_injected_angular_hf_style_benchmark(radial_ops; nelec, kwargs...))
end

function build_atomic_injected_angular_small_ed_benchmark(
    radial_ops::RadialAtomicOperators,
    hf_style::AtomicInjectedAngularHFStyleBenchmark,
)
    size(hf_style.scf_result.occupied_coefficients, 2) == 1 ||
        throw(ArgumentError("this calculation is for two electrons, but the Hartree-Fock result has $(2 * size(hf_style.scf_result.occupied_coefficients, 2))"))
    one_body = hf_style.one_body
    exact_perm = _shell_major_orbital_permutation(
        size(radial_ops.overlap, 1),
        hf_style.exact_ida_reference.one_body.channels,
    )
    exact_reference_problem = atomic_ida_two_electron_problem(
        hf_style.exact_ida_reference;
        orbital_indices = exact_perm,
    )
    initial_orbital = hf_style.scf_result.occupied_coefficients[:, 1]
    initial_product = vec(initial_orbital * transpose(initial_orbital))
    lanczos = _lanczos_ground_state_apply(
        (out, v) -> _apply_density_density_two_electron_hamiltonian!(
            out,
            v,
            one_body.hamiltonian,
            hf_style.interaction,
        ),
        size(one_body.overlap, 1)^2;
        krylovdim = 500,
        maxiter = 500,
        tol = 1.0e-8,
        v0 = initial_product,
    )
    lanczos.converged || @warn "The energy of the two electrons is not converged." energy = lanczos.value lanczos.residual

    norb = size(one_body.overlap, 1)
    return AtomicInjectedAngularSmallEDBenchmark(
        hf_style,
        norb,
        norb^2,
        Matrix{Float64}(one_body.overlap),
        Matrix{Float64}(one_body.hamiltonian),
        Matrix{Float64}(hf_style.interaction),
        exact_reference_problem,
        lanczos,
    )
end

"""
    atomic_injected_angular_small_ed_diagnostics(result)

A summary of a calculation with two electrons: its energy, that of the same two electrons in spherical harmonics up to l =
`exact_common_lmax`, and whether the iteration converged.
"""
function atomic_injected_angular_small_ed_diagnostics(
    benchmark::AtomicInjectedAngularSmallEDBenchmark,
)
    exact_problem = benchmark.exact_reference_problem
    full_energy = benchmark.lanczos_result.value
    exact_energy = ground_state_energy(exact_problem)
    norb = benchmark.orbital_count
    state_interaction_diagonal = vec(benchmark.orbital_interaction)

    return (
        nshells = length(benchmark.hf_style.one_body.angular_assembly.shells),
        orbital_count = benchmark.orbital_count,
        state_count = benchmark.state_count,
        shell_orders = copy(benchmark.hf_style.one_body.angular_assembly.shell_orders),
        exact_common_lmax = benchmark.hf_style.one_body.exact_common_lmax,
        orbital_overlap_symmetry_error = opnorm(benchmark.orbital_overlap - transpose(benchmark.orbital_overlap), Inf),
        orbital_one_body_symmetry_error = opnorm(benchmark.orbital_one_body - transpose(benchmark.orbital_one_body), Inf),
        orbital_interaction_symmetry_error = opnorm(benchmark.orbital_interaction - transpose(benchmark.orbital_interaction), Inf),
        orbital_overlap_identity_error =
            opnorm(benchmark.orbital_overlap - Matrix{Float64}(I, benchmark.orbital_count, benchmark.orbital_count), Inf),
        min_orbital_overlap_eigenvalue = minimum(eigvals(Symmetric(benchmark.orbital_overlap))),
        state_overlap_identity_error_estimate =
            opnorm(benchmark.orbital_overlap - Matrix{Float64}(I, norb, norb), Inf) * (1 + opnorm(benchmark.orbital_overlap, Inf)),
        min_state_overlap_eigenvalue_estimate = minimum(eigvals(Symmetric(benchmark.orbital_overlap)))^2,
        state_interaction_diagonal_min = minimum(state_interaction_diagonal),
        state_interaction_diagonal_max = maximum(state_interaction_diagonal),
        full_energy = full_energy,
        full_residual = benchmark.lanczos_result.residual,
        full_iterations = benchmark.lanczos_result.iterations,
        full_converged = benchmark.lanczos_result.converged,
        exact_reference_energy = exact_energy,
        energy_difference_to_exact_reference = full_energy - exact_energy,
    )
end

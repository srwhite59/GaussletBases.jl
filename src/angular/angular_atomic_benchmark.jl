"""
    AtomicInjectedAngularOneBodyBenchmark

Experimental atom-side one-electron angular benchmark built from a radial
one-body substrate and an `AtomicShellLocalInjectedAngularAssembly`.

This is the first benchmark-layer import on the angular research track. It
keeps the scope narrow: exact shell-pair Galerkin assembly for the one-electron
central atomic Hamiltonian, plus the exact injected low-`l` comparison surface.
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
    exact_channel_ranges::Vector{UnitRange{Int}}
    exact_transform::Matrix{Float64}
    exact_overlap::Matrix{Float64}
    exact_hamiltonian::Matrix{Float64}
end

"""
    AtomicInjectedAngularCartesianMomentBundle

In-memory Cartesian one-electron moment bundle for the injected angular atomic
line.

This bundle stays on the same mixed radial/angular assembly contract as
`AtomicInjectedAngularOneBodyBenchmark`, but exposes Cartesian dipole and
quadratic one-body matrices directly:

- `S`
- `X`, `Y`, `Z`
- `X2`, `Y2`, `Z2`
- `R2`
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

Experimental closed-shell density-density SCF benchmark on top of the injected
angular assembly layer.

This stays intentionally narrow. It uses the assembled one-electron operators
from `AtomicInjectedAngularOneBodyBenchmark`, a two-index density-density
interaction assembled from shell moment blocks, and a simple orthonormal-basis
closed-shell SCF iteration aligned with the current HFnn / HFDMRG
density-density model. The overlap matrix is kept only as a conditioning
diagnostic. It is an HF-style benchmark path, not a general HF framework.

`interaction` is V between all pairs of functions, [already divided by the integrals](@ref "Is V divided by the integrals?").

`exact_scf_result` is the Hartree-Fock result in the same radial functions times the spherical harmonics up to
`exact_common_lmax`, with the complete interaction. The field `converged` of both results tells whether the iteration
reached `tol`. If one did not, the builder prints a warning.

Compare the two only for closed shells. The harmonics are complex and the angular gausslets real, so with a partly filled
shell, as in C or O, the two can end in different states. Then the builder prints a warning too.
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

AtomicInjectedAngularHFStyleBenchmark(args::Vararg{Any,5}) =
    AtomicInjectedAngularHFStyleBenchmark(args..., _external_interaction_lmax_plan(:unknown))
AtomicInjectedAngularHFStyleBenchmark{B,I}(args::Vararg{Any,5}) where {B,I} =
    AtomicInjectedAngularHFStyleBenchmark{B,I}(args..., _external_interaction_lmax_plan(:unknown))

"""
    AtomicInjectedAngularHFDMRGHFAdapter

Experimental in-memory HFDMRG-facing HF adapter for the current angular
benchmark line.

This adapter is intentionally narrow. It reuses the shell-assembled one-body
and interaction matrices already present in
`AtomicInjectedAngularHFStyleBenchmark` and packages them into the dense
`H, V, psiup0, psidn0` handshake expected by `HFDMRG.solve_hfdmrg(...)`.

It is the current in-memory payload/adapter surface for HFDMRG-facing HF
hand-off, not a general many-body or file-export contract.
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

AtomicInjectedAngularHFDMRGHFAdapter(args::Vararg{Any,13}) =
    AtomicInjectedAngularHFDMRGHFAdapter(args..., _external_interaction_lmax_plan(:unknown))
AtomicInjectedAngularHFDMRGHFAdapter{O}(args::Vararg{Any,13}) where {O} =
    AtomicInjectedAngularHFDMRGHFAdapter{O}(args..., _external_interaction_lmax_plan(:unknown))

"""
    AtomicInjectedAngularSmallEDBenchmark

Experimental tiny `1 up, 1 down` density-density benchmark on top of the
injected angular assembly line.

This is the next narrow ladder step after the first angular HF-style
benchmark. It reuses the same shell-assembled one-body and interaction
ingredients and solves the closed-shell He reference-sized product problem with
a matrix-free Lanczos kernel. It is a benchmark path, not a general ED
framework.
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

function Base.show(io::IO, benchmark::AtomicInjectedAngularSmallEDBenchmark)
    print(
        io,
        "AtomicInjectedAngularSmallEDBenchmark(norbitals=",
        benchmark.orbital_count,
        ", nstates=",
        benchmark.state_count,
        ", exact_common_lmax=",
        benchmark.hf_style.one_body.exact_common_lmax,
        ")",
    )
end

function Base.show(io::IO, adapter::AtomicInjectedAngularHFDMRGHFAdapter)
    print(
        io,
        "AtomicInjectedAngularHFDMRGHFAdapter(route=",
        adapter.route,
        ", solver_mode=",
        adapter.solver_mode,
        ", dim=",
        size(adapter.hamiltonian, 1),
        ", nup=",
        adapter.nup,
        ", ndn=",
        adapter.ndn,
        ", psiup0_source=",
        adapter.psiup0_source,
        ", psidn0_source=",
        adapter.psidn0_source,
        ", exact_common_lmax=",
        adapter.one_body.exact_common_lmax,
        ")",
    )
end

function Base.show(io::IO, benchmark::AtomicInjectedAngularHFStyleBenchmark)
    print(
        io,
        "AtomicInjectedAngularHFStyleBenchmark(nshells=",
        length(benchmark.one_body.angular_assembly.shells),
        ", total_dim=",
        size(benchmark.one_body.overlap, 1),
        ", exact_common_lmax=",
        benchmark.one_body.exact_common_lmax,
        ", converged=",
        benchmark.scf_result.converged,
        ")",
    )
end

function Base.show(io::IO, benchmark::AtomicInjectedAngularOneBodyBenchmark)
    print(
        io,
        "AtomicInjectedAngularOneBodyBenchmark(nshells=",
        length(benchmark.angular_assembly.shells),
        ", total_dim=",
        size(benchmark.overlap, 1),
        ", exact_common_lmax=",
        benchmark.exact_common_lmax,
        ", shell_orders=",
        repr(benchmark.angular_assembly.shell_orders),
        ")",
    )
end

function Base.show(io::IO, bundle::AtomicInjectedAngularCartesianMomentBundle)
    print(
        io,
        "AtomicInjectedAngularCartesianMomentBundle(nshells=",
        length(bundle.angular_assembly.shells),
        ", total_dim=",
        size(bundle.S, 1),
        ", exact_common_lmax=",
        bundle.exact_common_lmax,
        ", radial_moment_source=",
        bundle.radial_moment_source,
        ")",
    )
end

function _orthonormalize_columns(columns::AbstractMatrix{<:Real})
    matrix = Matrix{Float64}(columns)
    ncols = size(matrix, 2)
    q = Matrix(qr(matrix).Q)
    return q[:, 1:ncols]
end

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

function _exact_channel_ranges(nshells::Int, channels::YlmChannelSet)
    nchannels = length(channels)
    return [((i - 1) * nchannels + 1):(i * nchannels) for i in 1:nshells]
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

function _assembly_exact_channel_transform(
    assembly::AtomicShellLocalInjectedAngularAssembly,
    exact_channels::YlmChannelSet,
)
    nshells = length(assembly.shells)
    nchannels = length(exact_channels)
    transform = zeros(Float64, nshells * nchannels, size(assembly.overlap, 1))
    shell_ranges = _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions)

    for shell_index in 1:nshells
        shell = assembly.shells[shell_index]
        shell_range = shell_ranges[shell_index]
        lookup = Dict{YlmChannel,Int}(shell.injected_channels.channel_data[i] => i for i in eachindex(shell.injected_channels.channel_data))
        for channel_index in eachindex(exact_channels.channel_data)
            injected_row = get(lookup, exact_channels[channel_index], 0)
            injected_row == 0 &&
                throw(
                    ArgumentError(
                        "shell $(shell_index) does not contain exact injected channel $(exact_channels[channel_index])",
                    ),
                )
            row = (shell_index - 1) * nchannels + channel_index
            transform[row, shell_range] .= shell.injected_overlap[injected_row, :]
        end
    end

    return transform
end

function _exact_channel_overlap_matrix(
    radial_ops::RadialAtomicOperators,
    exact_channels::YlmChannelSet,
)
    nchannels = length(exact_channels)
    return kron(radial_ops.overlap, Matrix{Float64}(I, nchannels, nchannels))
end

function _exact_channel_hamiltonian_matrix(
    radial_ops::RadialAtomicOperators,
    exact_channels::YlmChannelSet,
    inverse_r2::AbstractMatrix{<:Real},
)
    nchannels = length(exact_channels)
    radial_one_body = radial_ops.kinetic + radial_ops.nuclear
    angular_kinetic =
        Diagonal([_kinetic_eigenvalue(channel) for channel in exact_channels.channel_data])
    return kron(radial_one_body, Matrix{Float64}(I, nchannels, nchannels)) +
           kron(Matrix{Float64}(inverse_r2), Matrix{Float64}(angular_kinetic))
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

function _resolve_atomic_angular_cartesian_radial_source(
    radial_ops::RadialAtomicOperators;
    radial_basis::Union{Nothing,RadialBasis} = nothing,
    radial_grid::Union{Nothing,RadialQuadratureGrid} = nothing,
    overlap_tol::Real = 1.0e-8,
)
    overlap_tol > 0 || throw(ArgumentError("overlap_tol must be positive"))

    if (radial_basis === nothing) != (radial_grid === nothing)
        throw(
            ArgumentError(
                "build_atomic_injected_angular_cartesian_moments requires radial_basis and radial_grid together when either is supplied",
            ),
        )
    end

    samples = radial_ops.multipole_samples
    samples === nothing && throw(ArgumentError(
        "cannot verify radial moment source: no retained quadrature samples",
    ))
    if radial_basis !== nothing
        points, weights = _validate_radial_operator_grid(radial_basis, radial_grid)
        if points != samples.points || weights != samples.weights ||
           _basis_values_matrix(radial_basis, points) != samples.values
            throw(ArgumentError(
                "radial moment source mismatch: nodes, weights, or signed samples differ; omit the explicit pair to use the retained source",
            ))
        end
    end
    gram = _radial_polynomial_matrix(samples.points, samples.weights, samples.values; power = 0)
    overlap_error = opnorm(gram - radial_ops.overlap, Inf)
    overlap_error <= overlap_tol || throw(
        ArgumentError(
            "retained radial samples do not reproduce the supplied radial overlap (error = $(overlap_error))",
        ),
    )

    return samples, radial_basis === nothing ? :retained_quadrature_samples : :explicit_basis_and_grid
end

_cartesian_real_ylm_row(L::Int, M::Int) = M + L + 1

function _cartesian_dipole_components(axis::Symbol)
    axis in (:x, :y, :z) || throw(ArgumentError("dipole axis must be one of :x, :y, or :z"))
    if axis === :x
        return [(1, Dict(1 => -sqrt(4 * pi / 3)))]
    elseif axis === :y
        return [(1, Dict(-1 => -sqrt(4 * pi / 3)))]
    else
        return [(1, Dict(0 => sqrt(4 * pi / 3)))]
    end
end

function _cartesian_quadratic_components(axis::Symbol)
    axis in (:x, :y, :z) || throw(ArgumentError("quadratic axis must be one of :x, :y, or :z"))
    if axis === :x
        return [
            (0, Dict(0 => sqrt(4 * pi) / 3)),
            (2, Dict(0 => -sqrt(4 * pi / 45), 2 => sqrt(4 * pi / 15))),
        ]
    elseif axis === :y
        return [
            (0, Dict(0 => sqrt(4 * pi) / 3)),
            (2, Dict(0 => -sqrt(4 * pi / 45), 2 => -sqrt(4 * pi / 15))),
        ]
    else
        return [
            (0, Dict(0 => sqrt(4 * pi) / 3)),
            (2, Dict(0 => sqrt(16 * pi / 45))),
        ]
    end
end

function _assembly_cartesian_moment_lmax(assembly::AtomicShellLocalInjectedAngularAssembly)
    return maximum(maximum(keys(blocks)) for blocks in assembly.shell_interaction_moment_blocks)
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
                coupling[_cartesian_real_ylm_row(l1, entry.m1), _cartesian_real_ylm_row(l2, entry.m2)] +=
                    coefficient * Float64(entry.val)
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
    nshells = length(assembly.shells)
    shell_ranges = _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions)
    total_dim = size(assembly.overlap, 1)
    matrix = zeros(Float64, total_dim, total_dim)
    lmax = _assembly_cartesian_moment_lmax(assembly)
    couplings = _precompute_cartesian_angular_couplings(lmax, components)

    for a in 1:nshells
        ia = shell_ranges[a]
        left_blocks = assembly.shell_interaction_moment_blocks[a]
        for b in 1:nshells
            ib = shell_ranges[b]
            right_blocks = assembly.shell_interaction_moment_blocks[b]
            angular_block = _assemble_shell_local_cartesian_operator_block(
                left_blocks,
                right_blocks,
                couplings,
                assembly.shell_dimensions[a],
                assembly.shell_dimensions[b],
            )
            matrix[ia, ib] .= radial_matrix[a, b] .* angular_block
        end
    end

    return 0.5 .* (matrix .+ transpose(matrix))
end

function _assemble_atomic_injected_angular_radius_squared(
    radial_r2::AbstractMatrix{<:Real},
    assembly::AtomicShellLocalInjectedAngularAssembly,
)
    nshells = length(assembly.shells)
    shell_ranges = _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions)
    matrix = zeros(Float64, size(assembly.overlap))
    for a in 1:nshells
        ia = shell_ranges[a]
        for b in 1:nshells
            ib = shell_ranges[b]
            matrix[ia, ib] .= radial_r2[a, b] .* assembly.overlap_blocks[a, b]
        end
    end
    return 0.5 .* (matrix .+ transpose(matrix))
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
    nshells = length(assembly.shells)
    shell_ranges = _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions)
    interaction = zeros(Float64, size(assembly.overlap))

    for L in 0:plan.interaction_lmax
        prefactor = 4 * pi / (2 * L + 1)
        radial_block = _radial_multipole_on_demand(radial_ops, L)
        scaled_blocks = [
            _scaled_shell_moment_block(assembly.shell_interaction_moment_blocks[a], L) for a in 1:nshells
        ]
        for a in 1:nshells
            ia = shell_ranges[a]
            left = scaled_blocks[a]
            left === nothing && continue
            for b in 1:nshells
                ib = shell_ranges[b]
                right = scaled_blocks[b]
                right === nothing && continue
                interaction[ia, ib] .+= prefactor .* radial_block[a, b] .* (transpose(left) * right)
            end
        end
    end

    return 0.5 .* (interaction .+ transpose(interaction)), plan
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
basis = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = AsinhMapping(c = 0.05, s = 0.2)))
operators = atomic_operators(basis, radial_quadrature(basis); Z = 2.0, lmax = 1)
sphere = shell_local_angular_profile(32)
V = atomic_interaction(operators, build_atomic_shell_local_angular_assembly(centers(basis), fill(sphere, length(basis))))
```
"""
function atomic_interaction(
    radial_operators::RadialAtomicOperators,
    angular_assembly::AtomicShellLocalInjectedAngularAssembly;
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    _require_a_shell_for_each_radial_function(radial_operators, angular_assembly)
    return first(_assemble_atomic_injected_angular_interaction_with_plan(radial_operators, angular_assembly; interaction_lmax))
end

function _require_a_shell_for_each_radial_function(radial_operators, angular_assembly)
    functions, shells = size(radial_operators.overlap, 1), length(angular_assembly.shells)
    functions == shells ||
        throw(ArgumentError("there are $functions radial functions but $shells angular bases, and each radial function needs one"))
end

atomic_interaction(benchmark::AtomicInjectedAngularOneBodyBenchmark; interaction_lmax::Union{Symbol,Integer} = :auto) =
    atomic_interaction(benchmark.radial_operators, benchmark.angular_assembly; interaction_lmax)

const _assemble_atomic_injected_angular_interaction = atomic_interaction   # programs use this older name

function _restricted_density_density_fock(
    one_body::AbstractMatrix{<:Real},
    interaction::AbstractMatrix{<:Real},
    density::AbstractMatrix{<:Real},
)
    H = Matrix{Float64}(one_body)
    V = Matrix{Float64}(interaction)
    rho = 0.5 .* (Matrix{Float64}(density) .+ transpose(Matrix{Float64}(density)))
    occupations = vec(diag(rho))
    F = H + 2.0 .* Diagonal(V * occupations) - rho .* V
    return 0.5 .* (F .+ transpose(F))
end

function _restricted_density_density_energy(
    one_body::AbstractMatrix{<:Real},
    interaction::AbstractMatrix{<:Real},
    density::AbstractMatrix{<:Real},
)
    H = Matrix{Float64}(one_body)
    V = Matrix{Float64}(interaction)
    rho = 0.5 .* (Matrix{Float64}(density) .+ transpose(Matrix{Float64}(density)))
    occupations = vec(diag(rho))
    direct = 2.0 * dot(occupations, V * occupations)
    exchange = dot(vec(rho), vec(V .* rho))
    return 2.0 * tr(rho * H) + direct - exchange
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

    H = 0.5 .* (Matrix{Float64}(one_body) .+ transpose(Matrix{Float64}(one_body)))
    V = 0.5 .* (Matrix{Float64}(interaction) .+ transpose(Matrix{Float64}(interaction)))
    S = 0.5 .* (Matrix{Float64}(overlap) .+ transpose(Matrix{Float64}(overlap)))
    # The injected/angular working basis is intended to be orthonormal. Any
    # residual overlap defect is tracked as a conditioning diagnostic only.
    overlap_identity_error =
        opnorm(S - Matrix{Float64}(I, size(S, 1), size(S, 2)), Inf)

    initial = eigen(Symmetric(H))
    density =
        nocc == 0 ? zeros(Float64, norb, norb) :
        initial.vectors[:, 1:nocc] * transpose(initial.vectors[:, 1:nocc])
    density = 0.5 .* (density .+ transpose(density))

    energies = Float64[]
    residuals = Float64[]
    energy_change = Inf
    converged = false
    iterations = 0

    result = nothing
    for iteration in 1:maxiter
        iterations = iteration
        fock = _restricted_density_density_fock(H, V, density)
        eig = eigen(Symmetric(fock))
        occupied = nocc == 0 ? zeros(Float64, norb, 0) : eig.vectors[:, 1:nocc]
        density_new =
            nocc == 0 ? zeros(Float64, norb, norb) :
            occupied * transpose(occupied)
        density_new = 0.5 .* (density_new .+ transpose(density_new))
        mixed_density = (1 - damping) .* density_new .+ damping .* density
        mixed_density = 0.5 .* (mixed_density .+ transpose(mixed_density))

        mixed_fock = _restricted_density_density_fock(H, V, mixed_density)
        mixed_eig = eigen(Symmetric(mixed_fock))
        mixed_occupied =
            nocc == 0 ? zeros(Float64, norb, 0) : mixed_eig.vectors[:, 1:nocc]
        mixed_projector =
            nocc == 0 ? zeros(Float64, norb, norb) :
            mixed_occupied * transpose(mixed_occupied)
        mixed_projector = 0.5 .* (mixed_projector .+ transpose(mixed_projector))
        mixed_occupations = 2.0 .* vec(diag(mixed_density))
        energy = _restricted_density_density_energy(H, V, mixed_density)
        residual = opnorm(mixed_projector - mixed_density, Inf)
        energy_change = isempty(energies) ? Inf : abs(energy - energies[end])
        push!(energies, energy)
        push!(residuals, residual)

        density = mixed_density
        result = (
            density = mixed_density,
            occupations = mixed_occupations,
            fock = mixed_fock,
            coefficients = Matrix{Float64}(mixed_eig.vectors),
            occupied_coefficients = mixed_occupied,
            orbital_energies = Vector{Float64}(mixed_eig.values),
            energy = energy,
        )

        if residual <= tol && energy_change <= tol
            converged = true
            break
        end
    end

    result === nothing && error("_closed_shell_density_density_scf failed to produce an SCF iterate")
    electron_count = sum(result.occupations)
    return merge(
        result,
        (
            energies = energies,
            residuals = residuals,
            iterations = iterations,
            converged = converged,
            energy_change = energy_change,
            electron_count = electron_count,
            electron_count_error = abs(electron_count - nelec),
            max_occupation = maximum(result.occupations),
            min_occupation = minimum(result.occupations),
            overlap_identity_error = overlap_identity_error,
        ),
    )
end

"""
    build_atomic_injected_angular_one_body_benchmark(radial_ops::RadialAtomicOperators;
                                                     shell_orders=nothing,
                                                     beta=2.0,
                                                     l_inject=:auto,
                                                     tau=1e-12,
                                                     whiten=:svd,
                                                     ord_min=minimum(sphere_point_set_orders()),
                                                     ord_max=maximum(sphere_point_set_orders()),
                                                     r_lo=0.15,
                                                     r_hi=7.0,
                                                     w_lo=0.2,
                                                     w_hi=0.7)

Build the first atom-side angular one-electron benchmark on top of the
shell-local injected angular assembly layer.

The benchmark uses the shell centers already present in `radial_ops` as the
radial-shell schedule and assembles the one-electron central Hamiltonian

    T_r + V_nuc + (1 / r^2) L^2

with exact shell-pair angular overlap and kinetic blocks.
"""
function build_atomic_injected_angular_one_body_benchmark(
    radial_ops::RadialAtomicOperators;
    shell_orders::Union{Nothing,AbstractVector{<:Integer}} = nothing,
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    ord_min::Int = minimum(sphere_point_set_orders()),
    ord_max::Int = maximum(sphere_point_set_orders()),
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
)
    assembly = build_atomic_shell_local_angular_assembly(
        radial_ops.shell_centers_r;
        shell_orders = shell_orders,
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
        ord_min = ord_min,
        ord_max = ord_max,
        r_lo = r_lo,
        r_hi = r_hi,
        w_lo = w_lo,
        w_hi = w_hi,
    )
    return build_atomic_injected_angular_one_body_benchmark(radial_ops, assembly)
end

"""
    build_atomic_injected_angular_one_body_benchmark(radial_ops::RadialAtomicOperators,
                                                     assembly::AtomicShellLocalInjectedAngularAssembly)

Assemble the first atom-side angular one-electron benchmark from an explicit
radial one-body substrate and a prebuilt shell-local angular assembly.
"""
function build_atomic_injected_angular_one_body_benchmark(
    radial_ops::RadialAtomicOperators,
    assembly::AtomicShellLocalInjectedAngularAssembly,
)
    _require_a_shell_for_each_radial_function(radial_ops, assembly)
    radial_dim = nshells = length(assembly.shells)
    shell_ranges = _matrix_ranges(assembly.shell_offsets, assembly.shell_dimensions)
    overlap = zeros(Float64, size(assembly.overlap))
    hamiltonian = zeros(Float64, size(assembly.overlap))
    inverse_r2 = centrifugal(radial_ops, 1)
    radial_one_body = radial_ops.kinetic + radial_ops.nuclear

    for a in 1:nshells
        ia = shell_ranges[a]
        for b in 1:nshells
            ib = shell_ranges[b]
            overlap[ia, ib] .= radial_ops.overlap[a, b] .* assembly.overlap_blocks[a, b]
            hamiltonian[ia, ib] .=
                radial_one_body[a, b] .* assembly.overlap_blocks[a, b] .+
                inverse_r2[a, b] .* assembly.kinetic_blocks[a, b]
        end
    end

    exact_common_lmax = minimum(assembly.shell_exact_lmax)
    exact_channels = ylm_channels(exact_common_lmax)
    exact_channel_ranges = _exact_channel_ranges(nshells, exact_channels)
    exact_transform = _assembly_exact_channel_transform(assembly, exact_channels)
    exact_overlap = _exact_channel_overlap_matrix(radial_ops, exact_channels)
    exact_hamiltonian = _exact_channel_hamiltonian_matrix(radial_ops, exact_channels, inverse_r2)

    return AtomicInjectedAngularOneBodyBenchmark(
        radial_ops,
        assembly,
        shell_ranges,
        overlap,
        hamiltonian,
        inverse_r2,
        exact_common_lmax,
        exact_channels,
        exact_channel_ranges,
        exact_transform,
        exact_overlap,
        exact_hamiltonian,
    )
end

"""
    build_atomic_injected_angular_cartesian_moments(benchmark::AtomicInjectedAngularOneBodyBenchmark;
                                                    radial_basis=nothing,
                                                    radial_grid=nothing,
                                                    overlap_tol=1e-8)

Build the in-memory Cartesian one-electron moment bundle for the injected
angular atomic line on top of an existing one-body benchmark.

The bundle returns:

- `S`
- `X`, `Y`, `Z`
- `X2`, `Y2`, `Z2`
- `R2`

Moments use the radial operators' retained quadrature samples without
rebuilding the basis or grid. Supply both `radial_basis` and `radial_grid`
only when their ordered nodes, weights, and signed basis samples match the
retained data exactly. Both routes check the retained overlap with
`overlap_tol`. Operators without retained samples cannot verify this source.
The source field records `:retained_quadrature_samples` or
`:explicit_basis_and_grid` for a verified pair.
"""
function build_atomic_injected_angular_cartesian_moments(
    benchmark::AtomicInjectedAngularOneBodyBenchmark;
    radial_basis::Union{Nothing,RadialBasis} = nothing,
    radial_grid::Union{Nothing,RadialQuadratureGrid} = nothing,
    overlap_tol::Real = 1.0e-8,
)
    samples, radial_source = _resolve_atomic_angular_cartesian_radial_source(
        benchmark.radial_operators;
        radial_basis = radial_basis,
        radial_grid = radial_grid,
        overlap_tol = overlap_tol,
    )
    radial_r = _radial_polynomial_matrix(samples.points, samples.weights, samples.values; power = 1)
    radial_r2 = _radial_polynomial_matrix(samples.points, samples.weights, samples.values; power = 2)
    assembly = benchmark.angular_assembly

    X = _assemble_atomic_injected_angular_cartesian_matrix(
        radial_r,
        assembly,
        _cartesian_dipole_components(:x),
    )
    Y = _assemble_atomic_injected_angular_cartesian_matrix(
        radial_r,
        assembly,
        _cartesian_dipole_components(:y),
    )
    Z = _assemble_atomic_injected_angular_cartesian_matrix(
        radial_r,
        assembly,
        _cartesian_dipole_components(:z),
    )
    X2 = _assemble_atomic_injected_angular_cartesian_matrix(
        radial_r2,
        assembly,
        _cartesian_quadratic_components(:x),
    )
    Y2 = _assemble_atomic_injected_angular_cartesian_matrix(
        radial_r2,
        assembly,
        _cartesian_quadratic_components(:y),
    )
    Z2 = _assemble_atomic_injected_angular_cartesian_matrix(
        radial_r2,
        assembly,
        _cartesian_quadratic_components(:z),
    )
    R2 = _assemble_atomic_injected_angular_radius_squared(radial_r2, assembly)

    return AtomicInjectedAngularCartesianMomentBundle(
        benchmark.radial_operators,
        assembly,
        benchmark.shell_ranges,
        benchmark.exact_common_lmax,
        radial_source,
        Matrix{Float64}(benchmark.overlap),
        X,
        Y,
        Z,
        X2,
        Y2,
        Z2,
        R2,
    )
end

"""
    build_atomic_injected_angular_cartesian_moments(radial_ops::RadialAtomicOperators,
                                                    assembly::AtomicShellLocalInjectedAngularAssembly;
                                                    kwargs...)

Build the in-memory Cartesian moment bundle from an explicit radial substrate
and a prebuilt shell-local angular assembly.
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
    build_atomic_injected_angular_cartesian_moments(radial_ops::RadialAtomicOperators;
                                                    shell_orders=nothing,
                                                    beta=2.0,
                                                    l_inject=:auto,
                                                    tau=1e-12,
                                                    whiten=:svd,
                                                    ord_min=minimum(sphere_point_set_orders()),
                                                    ord_max=maximum(sphere_point_set_orders()),
                                                    r_lo=0.15,
                                                    r_hi=7.0,
                                                    w_lo=0.2,
                                                    w_hi=0.7,
                                                    radial_basis=nothing,
                                                    radial_grid=nothing,
                                                    overlap_tol=1e-8)

Build the in-memory Cartesian moment bundle directly from the same high-level
arguments used by the injected angular one-body benchmark path.
"""
function build_atomic_injected_angular_cartesian_moments(
    radial_ops::RadialAtomicOperators;
    shell_orders::Union{Nothing,AbstractVector{<:Integer}} = nothing,
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    ord_min::Int = minimum(sphere_point_set_orders()),
    ord_max::Int = maximum(sphere_point_set_orders()),
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
    radial_basis::Union{Nothing,RadialBasis} = nothing,
    radial_grid::Union{Nothing,RadialQuadratureGrid} = nothing,
    overlap_tol::Real = 1.0e-8,
)
    benchmark = build_atomic_injected_angular_one_body_benchmark(
        radial_ops;
        shell_orders = shell_orders,
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
        ord_min = ord_min,
        ord_max = ord_max,
        r_lo = r_lo,
        r_hi = r_hi,
        w_lo = w_lo,
        w_hi = w_hi,
    )
    return build_atomic_injected_angular_cartesian_moments(
        benchmark;
        radial_basis = radial_basis,
        radial_grid = radial_grid,
        overlap_tol = overlap_tol,
    )
end

"""
    atomic_injected_angular_one_body_diagnostics(benchmark::AtomicInjectedAngularOneBodyBenchmark)

Return compact diagnostics for the first atom-side angular one-electron
benchmark.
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
    build_atomic_injected_angular_hf_style_benchmark(radial_ops::RadialAtomicOperators;
                                                     shell_orders=nothing,
                                                     beta=2.0,
                                                     l_inject=:auto,
                                                     tau=1e-12,
                                                     whiten=:svd,
                                                     nelec::Int=2,
                                                     maxiter::Int=50,
                                                     damping::Real=0.25,
                                                     tol::Real=1e-8,
                                                     ord_min=minimum(sphere_point_set_orders()),
                                                     ord_max=maximum(sphere_point_set_orders()),
                                                     r_lo=0.15,
                                                     r_hi=7.0,
                                                     w_lo=0.2,
                                                     w_hi=0.7)

Hartree-Fock for an atom with closed shells, in radial gausslets times angular gausslets, and in the same radial functions
times spherical harmonics. The result is an [`AtomicInjectedAngularHFStyleBenchmark`](@ref), which says when the two can be
compared.
"""
function build_atomic_injected_angular_hf_style_benchmark(
    radial_ops::RadialAtomicOperators;
    shell_orders::Union{Nothing,AbstractVector{<:Integer}} = nothing,
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    nelec::Int = 2,
    maxiter::Int = 50,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
    ord_min::Int = minimum(sphere_point_set_orders()),
    ord_max::Int = maximum(sphere_point_set_orders()),
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    one_body = build_atomic_injected_angular_one_body_benchmark(
        radial_ops;
        shell_orders = shell_orders,
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
        ord_min = ord_min,
        ord_max = ord_max,
        r_lo = r_lo,
        r_hi = r_hi,
        w_lo = w_lo,
        w_hi = w_hi,
    )
    return build_atomic_injected_angular_hf_style_benchmark(
        radial_ops,
        one_body;
        nelec = nelec,
        maxiter = maxiter,
        damping = damping,
        tol = tol,
        interaction_lmax,
    )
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
    # The harmonics of the reference are complex, the angular gausslets real. So with a partly filled shell the two can end in
    # different states. In a closed shell every m holds as many electrons as m = 0.
    held = Dict{Tuple{Int,Int},Float64}()
    for (i, orbital) in enumerate(orbitals(exact_ida_reference))
        lm = (orbital.channel.l, orbital.channel.m)
        held[lm] = get(held, lm, 0.0) + exact.density_alpha[i, i]
    end
    maximum(abs(n - held[(l, 0)]) for ((l, m), n) in held) < 1.0e-3 || @warn "The reference in spherical harmonics has a partly " *
        "filled shell. It can be in another state than the angular gausslets, so do not compare the two energies." nelec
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
    atomic_injected_angular_hf_style_diagnostics(benchmark::AtomicInjectedAngularHFStyleBenchmark)

Return compact diagnostics for the first angular HF-style benchmark.
"""
function atomic_injected_angular_hf_style_diagnostics(
    benchmark::AtomicInjectedAngularHFStyleBenchmark,
)
    full = benchmark.scf_result
    exact = benchmark.exact_scf_result
    ncompare = min(4, length(full.orbital_energies), length(exact.orbital_energies))

    return (
        nshells = length(benchmark.one_body.angular_assembly.shells),
        total_dim = size(benchmark.one_body.overlap, 1),
        shell_orders = copy(benchmark.one_body.angular_assembly.shell_orders),
        exact_common_lmax = benchmark.one_body.exact_common_lmax,
        benchmark.interaction_lmax_plan...,
        interaction_symmetry_error = opnorm(benchmark.interaction - transpose(benchmark.interaction), Inf),
        full_converged = full.converged,
        full_iterations = full.iterations,
        full_energy = full.energy,
        full_residual = isempty(full.residuals) ? Inf : full.residuals[end],
        full_electron_count_error = full.electron_count_error,
        exact_converged = exact.converged,
        exact_iterations = exact.iterations,
        exact_energy = exact.energy,
        exact_residual = isempty(exact.residuals) ? Inf : exact.residuals[end],
        exact_electron_count_error = exact.electron_count_error,
        energy_difference_to_exact_reference = full.energy - exact.energy,
        ground_orbital_energy_error = abs(full.orbital_energies[1] - exact.orbital_energies[1]),
        orbital_energy_count = ncompare,
        full_low_orbital_energies = full.orbital_energies[1:ncompare],
        exact_low_orbital_energies = exact.orbital_energies[1:ncompare],
        exact_reference_low_orbital_error =
            maximum(abs.(full.orbital_energies[1:ncompare] .- exact.orbital_energies[1:ncompare])),
    )
end

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(
        radial_ops::RadialAtomicOperators;
        shell_orders=nothing,
        beta=2.0,
        l_inject=:auto,
        tau=1e-12,
        whiten=:svd,
        nelec::Int=2,
        maxiter::Int=50,
        damping::Real=0.25,
        tol::Real=1e-8,
        ord_min=minimum(sphere_point_set_orders()),
        ord_max=maximum(sphere_point_set_orders()),
        r_lo=0.15,
        r_hi=7.0,
        w_lo=0.2,
        w_hi=0.7,
        nup=nothing,
        ndn=nothing,
        psiup0=nothing,
        psidn0=nothing,
    )

Build the first in-memory HFDMRG-facing HF payload/adapter on top of the
angular benchmark line.

`interaction_lmax` sets the multipole cap of the density-density interaction.
The default `:auto` uses every `L` in the shell interaction moment tables
(`maximum(angular_assembly.shell_interaction_lcap)`) and evaluates radial
multipoles that `radial_ops` does not store from its retained quadrature
samples. `:stored` reproduces the pre-2026-10 cap, which stops at the
stored range (`L <= 2 * lmax` of `atomic_operators`). An integer sets an
explicit cap bounded by the available moment span. The cap actually used is reported by
`atomic_injected_angular_hfdmrg_hf_adapter_diagnostics`.

The current adapter uses the dense density-density route expected by
`HFDMRG.solve_hfdmrg(H, V, psiup0, psidn0; ...)`, where V is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions. It deliberately avoids the
separate mixed-basis file-export question. This entrypoint assembles the
Hamiltonian and interaction directly from the one-body angular benchmark line;
it does not run the repo's internal HF-style SCF.
"""
function build_atomic_injected_angular_hfdmrg_hf_adapter(
    radial_ops::RadialAtomicOperators;
    shell_orders::Union{Nothing,AbstractVector{<:Integer}} = nothing,
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    nelec::Int = 2,
    maxiter::Int = 50,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
    ord_min::Int = minimum(sphere_point_set_orders()),
    ord_max::Int = maximum(sphere_point_set_orders()),
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
    nup::Union{Nothing,Int} = nothing,
    ndn::Union{Nothing,Int} = nothing,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    one_body = build_atomic_injected_angular_one_body_benchmark(
        radial_ops;
        shell_orders = shell_orders,
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
        ord_min = ord_min,
        ord_max = ord_max,
        r_lo = r_lo,
        r_hi = r_hi,
        w_lo = w_lo,
        w_hi = w_hi,
    )
    _ = (maxiter, damping, tol)
    default_nup, default_ndn = _default_angular_hfdmrg_spin_counts_from_nelec(nelec)
    resolved_nup = something(nup, psiup0 === nothing ? default_nup : size(psiup0, 2))
    resolved_ndn = something(ndn, psidn0 === nothing ? default_ndn : size(psidn0, 2))
    return build_atomic_injected_angular_hfdmrg_hf_adapter(
        one_body;
        nup = resolved_nup,
        ndn = resolved_ndn,
        psiup0 = psiup0,
        psidn0 = psidn0,
        interaction_lmax,
    )
end

"""
    build_atomic_injected_angular_hfdmrg_hf_seeds(
        one_body::AtomicInjectedAngularOneBodyBenchmark;
        nup=1,
        ndn=nup,
    )

Build the default open-shell-capable HFDMRG seed orbitals from the current
one-body angular benchmark object.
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

function build_atomic_injected_angular_hfdmrg_hf_seeds(
    benchmark::AtomicInjectedAngularHFStyleBenchmark;
    nup::Int = size(benchmark.scf_result.occupied_coefficients, 2),
    ndn::Int = nup,
)
    return build_atomic_injected_angular_hfdmrg_hf_seeds(benchmark.one_body; nup = nup, ndn = ndn)
end

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark::AtomicInjectedAngularOneBodyBenchmark;
        interaction=nothing,
        nup=1,
        ndn=nup,
        psiup0=nothing,
        psidn0=nothing,
    )

Build the dense in-memory HFDMRG-facing HF adapter directly from the current
angular one-body benchmark object and density-density interaction, with explicit
open-shell occupation and seed control.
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
    build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark::AtomicInjectedAngularHFStyleBenchmark;
        nup=size(benchmark.scf_result.occupied_coefficients, 2),
        ndn=nup,
        psiup0=nothing,
        psidn0=nothing,
    )

Build the dense in-memory HFDMRG-facing HF adapter directly from the current
angular HF-style benchmark object, with explicit open-shell occupation and seed
control.
"""
function build_atomic_injected_angular_hfdmrg_hf_adapter(
    benchmark::AtomicInjectedAngularHFStyleBenchmark;
    nup::Int = size(benchmark.scf_result.occupied_coefficients, 2),
    ndn::Int = nup,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
)
    return build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark.one_body;
        interaction = benchmark.interaction,
        nup = nup,
        ndn = ndn,
        psiup0 = psiup0,
        psidn0 = psidn0,
        hf_style = benchmark,
    )
end

"""
    build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark::AtomicInjectedAngularSmallEDBenchmark;
        kwargs...
    )

Build the same adapter starting from the small-ED benchmark wrapper.
"""
function build_atomic_injected_angular_hfdmrg_hf_adapter(
    benchmark::AtomicInjectedAngularSmallEDBenchmark;
    kwargs...,
)
    return build_atomic_injected_angular_hfdmrg_hf_adapter(benchmark.hf_style; kwargs...)
end

"""
    build_atomic_injected_angular_hfdmrg_payload(args...; kwargs...)

Build the primary in-memory HFDMRG-facing HF payload for the current angular
benchmark line.

This is the recommended producer-side handshake for paper-facing and other
consumer-side use. It returns the current
`AtomicInjectedAngularHFDMRGHFAdapter` payload object containing the dense
`H`, `V`, seeds, occupations, and diagnostics/provenance needed to call
`HFDMRG.solve_hfdmrg(...)` directly. V is [already divided by the integrals](@ref "Is V divided by the integrals?") of the functions.
"""
function build_atomic_injected_angular_hfdmrg_payload(args...; kwargs...)
    return build_atomic_injected_angular_hfdmrg_hf_adapter(args...; kwargs...)
end

"""
    atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(
        adapter::AtomicInjectedAngularHFDMRGHFAdapter
    )

Return compact diagnostics for the in-memory angular HFDMRG-facing HF adapter.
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
    run_atomic_injected_angular_hfdmrg_hf(
        adapter::AtomicInjectedAngularHFDMRGHFAdapter;
        hfmod=nothing,
        nblockcenter=1,
        maxiter=40,
        blocksize=nothing,
        cutoff=1e-10,
        scf_cutoff=cutoff/10,
        verbose=false,
    )

Run the first in-memory HFDMRG-facing HF handshake on top of the angular
benchmark line.

This keeps the scope narrow: it is a thin convenience wrapper over
`HFDMRG.solve_hfdmrg(...)` using the payload's dense density-density data. It
is not a mixed-basis file-export solution and not a true many-body DMRG
adapter.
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
    if adapter.solver_mode == :restricted_closed_shell
        psiup, psidn, energy = hf.solve_hfdmrg(
            adapter.hamiltonian,
            adapter.interaction,
            adapter.psiup0;
            nblockcenter = nblockcenter,
            maxiter = maxiter,
            blocksize = resolved_blocksize,
            cutoff = cutoff,
            scf_cutoff = scf_cutoff,
            verbose = verbose,
        )
    else
        psiup, psidn, energy = hf.solve_hfdmrg(
            adapter.hamiltonian,
            adapter.interaction,
            adapter.psiup0,
            adapter.psidn0;
            nblockcenter = nblockcenter,
            maxiter = maxiter,
            blocksize = resolved_blocksize,
            cutoff = cutoff,
            scf_cutoff = scf_cutoff,
            verbose = verbose,
        )
    end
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

function run_atomic_injected_angular_hfdmrg_hf(
    benchmark::Union{
        AtomicInjectedAngularHFStyleBenchmark,
        AtomicInjectedAngularSmallEDBenchmark,
    };
    nup::Int = _default_angular_hfdmrg_spin_count(benchmark),
    ndn::Int = nup,
    psiup0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    psidn0::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    kwargs...,
)
    adapter = build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark;
        nup = nup,
        ndn = ndn,
        psiup0 = psiup0,
        psidn0 = psidn0,
    )
    return run_atomic_injected_angular_hfdmrg_hf(adapter; kwargs...)
end

"""
    build_atomic_injected_angular_small_ed_benchmark(radial_ops::RadialAtomicOperators;
                                                     shell_orders=nothing,
                                                     beta=2.0,
                                                     l_inject=:auto,
                                                     tau=1e-12,
                                                     whiten=:svd,
                                                     nelec::Int=2,
                                                     maxiter::Int=50,
                                                     damping::Real=0.25,
                                                     tol::Real=1e-8,
                                                     ord_min=minimum(sphere_point_set_orders()),
                                                     ord_max=maximum(sphere_point_set_orders()),
                                                     r_lo=0.15,
                                                     r_hi=7.0,
                                                     w_lo=0.2,
                                                     w_hi=0.7)

Build the first narrow interacting small-ED angular benchmark on top of the
existing one-electron and HF-style benchmark layer. The interaction is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions.
"""
function build_atomic_injected_angular_small_ed_benchmark(
    radial_ops::RadialAtomicOperators;
    shell_orders::Union{Nothing,AbstractVector{<:Integer}} = nothing,
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    nelec::Int = 2,
    maxiter::Int = 50,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
    ord_min::Int = minimum(sphere_point_set_orders()),
    ord_max::Int = maximum(sphere_point_set_orders()),
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    hf_style = build_atomic_injected_angular_hf_style_benchmark(
        radial_ops;
        shell_orders = shell_orders,
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
        nelec = nelec,
        maxiter = maxiter,
        damping = damping,
        tol = tol,
        ord_min = ord_min,
        ord_max = ord_max,
        r_lo = r_lo,
        r_hi = r_hi,
        w_lo = w_lo,
        w_hi = w_hi,
        interaction_lmax,
    )
    return build_atomic_injected_angular_small_ed_benchmark(radial_ops, hf_style)
end

function build_atomic_injected_angular_small_ed_benchmark(
    radial_ops::RadialAtomicOperators,
    hf_style::AtomicInjectedAngularHFStyleBenchmark,
)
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
    atomic_injected_angular_small_ed_diagnostics(benchmark::AtomicInjectedAngularSmallEDBenchmark)

Return compact diagnostics for the first narrow interacting angular small-ED
benchmark.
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

"""
    OrdinaryCartesianOrbital3D

One orbital index in the paper-faithful Qiu-White residual-Gaussian reference
path.

The object records whether the orbital is a Cartesian gausslet product orbital
or a residual Gaussian together with the associated center and, for residual
Gaussians, the matched widths used in the MWG diagnostics.
"""
struct OrdinaryCartesianOrbital3D
    index::Int
    kind::Symbol
    label::String
    x::Float64
    y::Float64
    z::Float64
    wx::Float64
    wy::Float64
    wz::Float64
end

function Base.show(io::IO, orbital::OrdinaryCartesianOrbital3D)
    print(
        io,
        "OrdinaryCartesianOrbital3D(index=",
        orbital.index,
        ", kind=:",
        orbital.kind,
        ", label=\"",
        orbital.label,
        "\", center=(",
        orbital.x,
        ", ",
        orbital.y,
        ", ",
        orbital.z,
        ")",
    )
    if orbital.kind == :residual_gaussian
        print(
            io,
            ", widths=(",
            orbital.wx,
            ", ",
            orbital.wy,
            ", ",
            orbital.wz,
            ")",
        )
    end
    print(io, ")")
end

"""
    OrdinaryCartesianOperators3D

The Hamiltonian of one atom on a full lattice with residual Gaussians.

This object keeps the final basis as the full 3D gausslet product basis plus
orthonormalized 3D residual Gaussians. The one-body matrices are built exactly
in the raw gausslet-plus-GTO space and transformed into the final basis when a
residual supplement is present, while the two-electron interaction stays in the
same two-index integral-diagonal approximation (IDA) representation used for
the gausslet channel. `interaction_matrix` is V, [already divided by the integrals](@ref "Is V divided by the integrals?")
of the functions.
"""
struct OrdinaryCartesianOperators3D{B,D}
    basis::B
    gaussian_data::D
    gausslet_backend::Symbol
    interaction_treatment::Symbol
    expansion::CoulombGaussianExpansion
    overlap::Matrix{Float64}
    one_body_hamiltonian::Matrix{Float64}
    interaction_matrix::Matrix{Float64}
    orbital_data::Vector{OrdinaryCartesianOrbital3D}
    gausslet_count::Int
    residual_count::Int
    raw_to_final::Matrix{Float64}
    residual_centers::Matrix{Float64}
    residual_widths::Matrix{Float64}
    nuclear_term_storage::Symbol
end

"""
    QWRGResidualSpaceDiagnostics

Focused overlap/rank diagnostics for the Qiu-White residual-space construction.

This records the raw supplement-space overlap spectrum, the residualized
supplement spectrum before the keep rule is applied, the diagnostic null-rank
threshold, the actual keep threshold used by the current route, and the final
kept/discarded counts.
"""
struct QWRGResidualSpaceDiagnostics
    gausslet_count::Int
    gaussian_count::Int
    raw_overlap_dimension::Int
    overlap_ga_size::Tuple{Int,Int}
    overlap_aa_size::Tuple{Int,Int}
    gausslet_overlap_error::Float64
    supplement_null_rank_tol::Float64
    supplement_numerical_rank::Int
    residual_null_rank_tol::Float64
    residual_numerical_rank::Int
    keep_policy::Symbol
    keep_tol::Float64
    accept_tol::Float64
    kept_count::Int
    discarded_count::Int
    kept_block_stabilization_null_tol::Float64
    kept_block_stabilization_correction_passes::Int
    kept_block_pre_stabilization_overlap_error::Float64
    kept_block_post_stabilization_overlap_error::Float64
    kept_block_pre_stabilization_symmetry_defect::Float64
    kept_block_post_stabilization_symmetry_defect::Float64
    kept_block_pre_stabilization_min_eigenvalue::Float64
    kept_block_pre_stabilization_max_eigenvalue::Float64
    kept_block_post_stabilization_min_eigenvalue::Float64
    kept_block_post_stabilization_max_eigenvalue::Float64
    kept_block_pre_stabilization_negative_count::Int
    kept_block_post_stabilization_negative_count::Int
    kept_block_pre_stabilization_near_null_count::Int
    kept_block_post_stabilization_near_null_count::Int
    supplement_overlap_eigenvalues::Vector{Float64}
    residual_overlap_eigenvalues::Vector{Float64}
    kept_indices::Vector{Int}
    discarded_indices::Vector{Int}
    kept_eigenvalues::Vector{Float64}
    discarded_eigenvalues::Vector{Float64}
end

function Base.show(io::IO, diagnostics::QWRGResidualSpaceDiagnostics)
    print(
        io,
        "QWRGResidualSpaceDiagnostics(ngausslet=",
        diagnostics.gausslet_count,
        ", ngaussian=",
        diagnostics.gaussian_count,
        ", residual_rank=",
        diagnostics.residual_numerical_rank,
        ", kept=",
        diagnostics.kept_count,
        ", keep_policy=:",
        diagnostics.keep_policy,
        ", keep_tol=",
        diagnostics.keep_tol,
        ", accept_tol=",
        diagnostics.accept_tol,
        ", stab_passes=",
        diagnostics.kept_block_stabilization_correction_passes,
        ", pre_stab_error=",
        diagnostics.kept_block_pre_stabilization_overlap_error,
        ", post_stab_error=",
        diagnostics.kept_block_post_stabilization_overlap_error,
        ")",
    )
end

function _qwrg_mapped_odd_count_for_extent(
    mapping_value::AbstractCoordinateMapping,
    xmax::Real;
    reference_spacing::Real = 1.0,
)
    xmax_value = Float64(xmax)
    spacing_value = Float64(reference_spacing)
    xmax_value > 0.0 || throw(ArgumentError("mapped extent helper requires xmax > 0"))
    spacing_value > 0.0 || throw(ArgumentError("mapped extent helper requires reference_spacing > 0"))
    uedge = uofx(mapping_value, xmax_value)
    count = 2 * ceil(Int, uedge / spacing_value) + 1
    isodd(count) || throw(ArgumentError("mapped extent helper must produce an odd count"))
    return count
end

function _qwrg_mapped_odd_count_for_interval(
    mapping_value::AbstractCoordinateMapping,
    xmin::Real,
    xmax::Real;
    reference_spacing::Real = 1.0,
)
    xmin_value = Float64(xmin)
    xmax_value = Float64(xmax)
    xmin_value < xmax_value || throw(ArgumentError("mapped interval helper requires xmin < xmax"))
    spacing_value = Float64(reference_spacing)
    spacing_value > 0.0 || throw(ArgumentError("mapped interval helper requires reference_spacing > 0"))
    uextent = max(abs(uofx(mapping_value, xmin_value)), abs(uofx(mapping_value, xmax_value)))
    count = 2 * ceil(Int, uextent / spacing_value) + 1
    isodd(count) || throw(ArgumentError("mapped interval helper must produce an odd count"))
    return count
end

function Base.show(io::IO, operators::OrdinaryCartesianOperators3D)
    print(
        io,
        "OrdinaryCartesianOperators3D(gausslet_backend=:",
        operators.gausslet_backend,
        ", interaction=:",
        operators.interaction_treatment,
        ", ngausslet=",
        operators.gausslet_count,
        ", nresidual=",
        operators.residual_count,
        ", nuclear_terms=:",
        operators.nuclear_term_storage,
        ", reference=true)",
    )
end

orbitals(operators::OrdinaryCartesianOperators3D) = operators.orbital_data

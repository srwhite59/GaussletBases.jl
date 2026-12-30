"""
    OrdinaryCartesianOrbital3D

One orbital index in the paper-faithful Qiu-White residual-Gaussian reference
path.

The object records whether the orbital is a Cartesian gausslet product orbital
or a residual Gaussian together with the associated center and, for residual
Gaussians, the matched widths used in the MWG diagnostics. `owner_nucleus_index`
is `0` for unowned fixed/gausslet orbitals and the 1-based nucleus index for
atom-local residual Gaussians.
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
    owner_nucleus_index::Int
end

function OrdinaryCartesianOrbital3D(
    index::Integer,
    kind::Symbol,
    label::AbstractString,
    x::Real,
    y::Real,
    z::Real,
    wx::Real,
    wy::Real,
    wz::Real,
)
    return OrdinaryCartesianOrbital3D(
        Int(index),
        kind,
        String(label),
        Float64(x),
        Float64(y),
        Float64(z),
        Float64(wx),
        Float64(wy),
        Float64(wz),
        0,
    )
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
    orbital.owner_nucleus_index == 0 || print(io, ", owner_nucleus_index=", orbital.owner_nucleus_index)
    print(io, ")")
end

"""
    OrdinaryCartesianOperators3D

Ordinary Cartesian operator payload for the current pure-Cartesian and
hybrid-residual construction routes.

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
    residual_nucleus_indices::Vector{Int}
    nuclear_charges::Union{Nothing,Vector{Float64}}
    kinetic_one_body::Union{Nothing,Matrix{Float64}}
    nuclear_one_body_by_center::Union{Nothing,Vector{Matrix{Float64}}}
    nuclear_term_storage::Symbol
end

function OrdinaryCartesianOperators3D(
    basis,
    gaussian_data,
    gausslet_backend,
    interaction_treatment,
    expansion,
    overlap,
    one_body_hamiltonian,
    interaction_matrix,
    orbital_data,
    gausslet_count,
    residual_count,
    raw_to_final,
    residual_centers,
    residual_widths,
)
    return OrdinaryCartesianOperators3D(
        basis,
        gaussian_data,
        gausslet_backend,
        interaction_treatment,
        expansion,
        overlap,
        one_body_hamiltonian,
        interaction_matrix,
        orbital_data,
        gausslet_count,
        residual_count,
        raw_to_final,
        residual_centers,
        residual_widths,
        zeros(Int, residual_count),
        nothing,
        nothing,
        nothing,
        :total_only,
    )
end

function OrdinaryCartesianOperators3D(
    basis,
    gaussian_data,
    gausslet_backend,
    interaction_treatment,
    expansion,
    overlap,
    one_body_hamiltonian,
    interaction_matrix,
    orbital_data,
    gausslet_count,
    residual_count,
    raw_to_final,
    residual_centers,
    residual_widths,
    nuclear_charges,
    kinetic_one_body,
    nuclear_one_body_by_center,
    nuclear_term_storage,
)
    return OrdinaryCartesianOperators3D(
        basis,
        gaussian_data,
        gausslet_backend,
        interaction_treatment,
        expansion,
        overlap,
        one_body_hamiltonian,
        interaction_matrix,
        orbital_data,
        gausslet_count,
        residual_count,
        raw_to_final,
        residual_centers,
        residual_widths,
        zeros(Int, residual_count),
        nuclear_charges,
        kinetic_one_body,
        nuclear_one_body_by_center,
        nuclear_term_storage,
    )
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

abstract type AbstractBondAlignedOrdinaryQWBasis3D end

"""
    BondAlignedDiatomicQWBasis3D

Container for a mapped Cartesian product basis whose distinguished axis follows
one diatomic bond. Construct it with `bond_aligned_homonuclear_qw_basis`.

The bond axis uses a combined two-center mapping, while the transverse axes
share one single-center mapping. This is not a general molecular-geometry
container.
"""
struct BondAlignedDiatomicQWBasis3D{B<:MappedUniformBasis} <: AbstractBondAlignedOrdinaryQWBasis3D
    bond_axis::Symbol
    basis_x::B
    basis_y::B
    basis_z::B
    nuclei::Vector{NTuple{3,Float64}}
    nuclear_charges::Vector{Float64}
    target_core_spacing::Float64
end

function Base.show(io::IO, basis::BondAlignedDiatomicQWBasis3D)
    print(
        io,
        "BondAlignedDiatomicQWBasis3D(bond_axis=:",
        basis.bond_axis,
        ", nx=",
        length(basis.basis_x),
        ", ny=",
        length(basis.basis_y),
        ", nz=",
        length(basis.basis_z),
        ", nuclei=",
        basis.nuclei,
        ", nuclear_charges=",
        basis.nuclear_charges,
        ", target_core_spacing=",
        basis.target_core_spacing,
        ")",
    )
end

function _qwrg_axis_coordinate(
    point::NTuple{3,Float64},
    axis::Symbol,
)
    axis == :x && return point[1]
    axis == :y && return point[2]
    axis == :z && return point[3]
    throw(ArgumentError("axis must be :x, :y, or :z"))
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

function _qwrg_bond_aligned_homonuclear_nuclei(
    bond_length::Real,
    bond_axis::Symbol,
)
    half = 0.5 * Float64(bond_length)
    bond_axis == :x && return [(-half, 0.0, 0.0), (half, 0.0, 0.0)]
    bond_axis == :y && return [(0.0, -half, 0.0), (0.0, half, 0.0)]
    bond_axis == :z && return [(0.0, 0.0, -half), (0.0, 0.0, half)]
    throw(ArgumentError("bond_axis must be :x, :y, or :z"))
end

"""
    bond_aligned_homonuclear_qw_basis(; bond_length, nuclear_charge = 1.0, core_spacing = 0.5, tail_spacing = 10.0,
                                      xmax_parallel = 8.0, xmax_transverse = 6.0, bond_axis = :z, family = :G10, reference_spacing = 1.0)

A full lattice of gausslets for two equal nuclei, `bond_length` bohr apart on the axis `bond_axis` and symmetric about the origin.

`core_spacing` is about the distance between neighbors at a nucleus and `tail_spacing` about the one far away, for `reference_spacing = 1`,
which multiplies both. The real distances at a nucleus can be some percent larger. The lattice reaches at least to
`xmax_parallel` along the bond and to `xmax_transverse` across it, both from the origin. All lengths are in bohr.
For new work use [`cartesian_base_hamiltonian`](@ref), which needs far fewer functions.
"""
function bond_aligned_homonuclear_qw_basis(;
    family = :G10,
    bond_length::Real,
    core_spacing::Real = 0.5,
    xmax_parallel::Real = 8.0,
    xmax_transverse::Real = 6.0,
    bond_axis::Symbol = :z,
    nuclear_charge::Real = 1.0,
    reference_spacing::Real = 1.0,
    tail_spacing::Real = 10.0,
)
    core_spacing_value = Float64(core_spacing)
    nuclear_charge_value = Float64(nuclear_charge)
    core_spacing_value > 0.0 || throw(ArgumentError("bond_aligned_homonuclear_qw_basis requires core_spacing > 0"))
    nuclear_charge_value > 0.0 || throw(ArgumentError("bond_aligned_homonuclear_qw_basis requires nuclear_charge > 0"))

    nuclei = _qwrg_bond_aligned_homonuclear_nuclei(bond_length, bond_axis)
    parallel_centers = Float64[_qwrg_axis_coordinate(nucleus, bond_axis) for nucleus in nuclei]
    core_range = sqrt(core_spacing_value / nuclear_charge_value)

    # Alg Nested-Diatomic-Map step 4 and 6: use a combined inverse-sqrt map on
    # the bond axis and one shared single-center map on the transverse axes.
    # See docs/src/algorithms/cartesian_nested_diatomic_coordinate_distortion.md.
    parallel_mapping = fit_combined_invsqrt_mapping(
        centers = parallel_centers,
        core_ranges = fill(core_range, length(parallel_centers)),
        target_spacings = fill(core_spacing_value, length(parallel_centers)),
        tail_spacing = tail_spacing,
    )
    transverse_mapping = fit_combined_invsqrt_mapping(
        centers = [0.0],
        core_ranges = [core_range],
        target_spacings = [core_spacing_value],
        tail_spacing = tail_spacing,
    )

    count_parallel = _qwrg_mapped_odd_count_for_extent(
        parallel_mapping,
        xmax_parallel;
        reference_spacing = reference_spacing,
    )
    count_transverse = _qwrg_mapped_odd_count_for_extent(
        transverse_mapping,
        xmax_transverse;
        reference_spacing = reference_spacing,
    )

    parallel_basis = build_basis(MappedUniformBasisSpec(
        family;
        count = count_parallel,
        mapping = parallel_mapping,
        reference_spacing = reference_spacing,
    ))
    transverse_basis = build_basis(MappedUniformBasisSpec(
        family;
        count = count_transverse,
        mapping = transverse_mapping,
        reference_spacing = reference_spacing,
    ))

    basis_x = bond_axis == :x ? parallel_basis : transverse_basis
    basis_y = bond_axis == :y ? parallel_basis : transverse_basis
    basis_z = bond_axis == :z ? parallel_basis : transverse_basis
    return BondAlignedDiatomicQWBasis3D(
        bond_axis,
        basis_x,
        basis_y,
        basis_z,
        nuclei,
        fill(nuclear_charge_value, length(nuclei)),
        core_spacing_value,
    )
end

function _qwrg_basis_for_axis(
    basis::AbstractBondAlignedOrdinaryQWBasis3D,
    axis::Symbol,
)
    axis == :x && return basis.basis_x
    axis == :y && return basis.basis_y
    axis == :z && return basis.basis_z
    throw(ArgumentError("axis must be :x, :y, or :z"))
end

function _qwrg_bond_axis_local_spacings(
    basis::AbstractBondAlignedOrdinaryQWBasis3D,
)
    axis_symbol = basis.bond_axis
    axis_basis = _qwrg_basis_for_axis(basis, axis_symbol)
    axis_mapping = mapping(axis_basis)
    return Float64[
        1.0 / dudx(axis_mapping, _qwrg_axis_coordinate(nucleus, axis_symbol)) for
        nucleus in basis.nuclei
    ]
end

function _qwrg_bond_axis_order(
    basis::AbstractBondAlignedOrdinaryQWBasis3D,
)
    axis_symbol = basis.bond_axis
    coordinates = Float64[_qwrg_axis_coordinate(nucleus, axis_symbol) for nucleus in basis.nuclei]
    return sortperm(coordinates), coordinates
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

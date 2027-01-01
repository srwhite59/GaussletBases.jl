"""
    CartesianBasisMetadata3D

What a [`CartesianBasisRepresentation3D`](@ref) says about its basis: the kind (`basis_kind`), the three rows it comes from, the number of
functions (`final_dimension`), their names and centers (`basis_labels`, `basis_centers`).
"""
struct CartesianBasisMetadata3D{AT <: NamedTuple, RT <: NamedTuple}
    basis_kind::Symbol
    axis_sharing::Symbol
    axis_metadata::AT
    parent_kind::Symbol
    parent_axis_counts::NTuple{3,Int}
    parent_dimension::Int
    final_dimension::Int
    working_box::Union{Nothing,NTuple{3,UnitRange{Int}}}
    basis_labels::Vector{String}
    basis_centers::Matrix{Float64}
    route_metadata::RT
end

function Base.show(io::IO, metadata::CartesianBasisMetadata3D)
    print(
        io,
        "CartesianBasisMetadata3D(kind=:",
        metadata.basis_kind,
        ", nfinal=",
        metadata.final_dimension,
        ", parent_kind=:",
        metadata.parent_kind,
        ", axis_sharing=:",
        metadata.axis_sharing,
        ")",
    )
end

"""
    CartesianBasisRepresentation3D

A Cartesian basis written down in full: the three rows of one-dimensional functions, and the coefficients that make the functions of the
basis from their products and, where there are any, from added Gaussians. [`basis_representation`](@ref) makes it, and
[`cross_overlap`](@ref) and [`transfer_orbitals`](@ref) take it. It holds no matrices of a Hamiltonian. If you change one by hand, the functions must
stay orthonormal, and with added Gaussians the first ones must stay those of the lattice, with their sign.

Use `basis_representation(operators)` for the atom made by [`ordinary_cartesian_qiu_white_operators`](@ref). The results of
[`cartesian_base_working_basis`](@ref), [`cartesian_residual_gto_mwg_system`](@ref) and [`cartesian_collinear_working_basis`](@ref) have no such
form. The two calls take them as they are.
"""
struct CartesianBasisRepresentation3D{
    MT <: CartesianBasisMetadata3D,
    AT <: NamedTuple,
    PT <: NamedTuple,
}
    metadata::MT
    axis_representations::AT
    contraction_kind::Symbol
    coefficient_matrix::Union{Nothing,Matrix{Float64},SparseArrays.SparseMatrixCSC{Float64,Int}}
    parent_labels::Vector{String}
    parent_centers::Matrix{Float64}
    support_indices::Union{Nothing,Vector{Int}}
    support_states::Union{Nothing,Vector{NTuple{3,Int}}}
    parent_data::PT
end

function Base.show(io::IO, representation::CartesianBasisRepresentation3D)
    print(
        io,
        "CartesianBasisRepresentation3D(kind=:",
        representation.metadata.basis_kind,
        ", nfinal=",
        representation.metadata.final_dimension,
        ", parent_kind=:",
        representation.metadata.parent_kind,
        ", contraction=:",
        representation.contraction_kind,
        ")",
    )
end

basis_metadata(representation::CartesianBasisRepresentation3D) = representation.metadata
basis_representation(representation::CartesianBasisRepresentation3D) = representation

"""
    CartesianGaussianShellOrbitalRepresentation3D(label, angular_powers, center, exponents, coefficients, primitive_normalization)

A sum of Gaussians on one center A: `Σ_k coefficients[k] N_k (x − A_x)^i (y − A_y)^j (z − A_z)^l exp(−exponents[k] |r − A|²)`, with
`angular_powers` = (i, j, l). The factor `N_k` normalizes each Gaussian for itself. The sum need not be normalized. `label` is a name, and
`primitive_normalization` always `:axiswise_normalized_cartesian_gaussian`.
"""
struct CartesianGaussianShellOrbitalRepresentation3D
    label::String
    angular_powers::NTuple{3,Int}
    center::NTuple{3,Float64}
    exponents::Vector{Float64}
    coefficients::Vector{Float64}
    primitive_normalization::Symbol
end

function Base.show(io::IO, orbital::CartesianGaussianShellOrbitalRepresentation3D)
    print(
        io,
        "CartesianGaussianShellOrbitalRepresentation3D(label=",
        repr(orbital.label),
        ", l=(",
        orbital.angular_powers[1],
        ",",
        orbital.angular_powers[2],
        ",",
        orbital.angular_powers[3],
        "), nprimitive=",
        length(orbital.exponents),
        ")",
    )
end

"""
    CartesianGaussianShellSupplementRepresentation3D(kind, orbitals, metadata)

A list of Gaussians, for example to add them to a Cartesian basis. `orbitals` has a [`CartesianGaussianShellOrbitalRepresentation3D`](@ref)
for each. `kind` is a name of your choice, such as `:my_gaussians`, and `metadata` holds notes, `(;)` for none.
"""
struct CartesianGaussianShellSupplementRepresentation3D{MT <: NamedTuple}
    supplement_kind::Symbol
    orbitals::Vector{CartesianGaussianShellOrbitalRepresentation3D}
    metadata::MT
end

function Base.show(io::IO, supplement::CartesianGaussianShellSupplementRepresentation3D)
    print(
        io,
        "CartesianGaussianShellSupplementRepresentation3D(kind=:",
        supplement.supplement_kind,
        ", norbitals=",
        length(supplement.orbitals),
        ")",
    )
end

basis_representation(supplement::CartesianGaussianShellSupplementRepresentation3D) = supplement
basis_metadata(supplement::CartesianGaussianShellSupplementRepresentation3D) = supplement.metadata

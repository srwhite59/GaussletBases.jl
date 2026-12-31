function _cartesian_product_labels(
    orbitals::AbstractVector{<:CartesianProductOrbital3D},
)
    return [string("g(", orbital.ix, ",", orbital.iy, ",", orbital.iz, ")") for orbital in orbitals]
end

function _cartesian_labels(orbitals::AbstractVector{<:OrdinaryCartesianOrbital3D})
    return String[String(orbital.label) for orbital in orbitals]
end

function _cartesian_center_matrix(
    orbitals::AbstractVector{<:CartesianProductOrbital3D},
)
    centers_out = Matrix{Float64}(undef, length(orbitals), 3)
    for (row, orbital) in pairs(orbitals)
        centers_out[row, 1] = orbital.x
        centers_out[row, 2] = orbital.y
        centers_out[row, 3] = orbital.z
    end
    return centers_out
end

function _cartesian_center_matrix(
    orbitals::AbstractVector{<:OrdinaryCartesianOrbital3D},
)
    centers_out = Matrix{Float64}(undef, length(orbitals), 3)
    for (row, orbital) in pairs(orbitals)
        centers_out[row, 1] = orbital.x
        centers_out[row, 2] = orbital.y
        centers_out[row, 3] = orbital.z
    end
    return centers_out
end

function _cartesian_axis_representation(basis::MappedUniformBasis)
    # The mapped ordinary Cartesian lane should expose the post-proxy,
    # post-cleanup working layer rather than the upstream distorted primitives.
    return _mapped_ordinary_working_basis_representation(basis)
end

function _cartesian_axis_representations(basis::MappedUniformBasis)
    representation = _cartesian_axis_representation(basis)
    return (x = representation, y = representation, z = representation)
end

function _cartesian_axis_metadata(axis_representations::NamedTuple)
    return (
        x = axis_representations.x.metadata,
        y = axis_representations.y.metadata,
        z = axis_representations.z.metadata,
    )
end

function _cartesian_axis_signature(representation::BasisRepresentation1D)
    metadata = representation.metadata
    return (
        metadata.basis_kind,
        metadata.family_name,
        metadata.center_data,
        metadata.reference_center_data,
        metadata.integral_weight_data,
        metadata.basis_labels,
        metadata.coefficient_matrix,
    )
end

function _cartesian_axes_match(
    left::BasisRepresentation1D,
    right::BasisRepresentation1D,
)
    left === right && return true
    return isequal(_cartesian_axis_signature(left), _cartesian_axis_signature(right))
end

function _cartesian_axis_sharing(axis_representations::NamedTuple)
    xy = _cartesian_axes_match(axis_representations.x, axis_representations.y)
    xz = _cartesian_axes_match(axis_representations.x, axis_representations.z)
    yz = _cartesian_axes_match(axis_representations.y, axis_representations.z)
    xy && yz && return :shared_xyz
    xy && return :shared_xy
    xz && return :shared_xz
    yz && return :shared_yz
    return :separate_axes
end

function _cartesian_axis_counts(axis_representations::NamedTuple)
    return (
        length(axis_representations.x.metadata.center_data),
        length(axis_representations.y.metadata.center_data),
        length(axis_representations.z.metadata.center_data),
    )
end

function _cartesian_axis_centers(axis_representations::NamedTuple)
    return (
        axis_representations.x.metadata.center_data,
        axis_representations.y.metadata.center_data,
        axis_representations.z.metadata.center_data,
    )
end

function _cartesian_direct_product_representation(
    axis_representations::NamedTuple;
    route_metadata::NamedTuple = (;),
)
    axis_metadata = _cartesian_axis_metadata(axis_representations)
    axis_counts = _cartesian_axis_counts(axis_representations)
    x_centers, y_centers, z_centers = _cartesian_axis_centers(axis_representations)
    orbitals = _mapped_cartesian_orbitals(x_centers, y_centers, z_centers)
    labels = _cartesian_product_labels(orbitals)
    centers_matrix = _cartesian_center_matrix(orbitals)
    metadata = CartesianBasisMetadata3D(
        :direct_product,
        _cartesian_axis_sharing(axis_representations),
        axis_metadata,
        :cartesian_product_basis,
        axis_counts,
        length(orbitals),
        length(orbitals),
        nothing,
        labels,
        centers_matrix,
        route_metadata,
    )
    return CartesianBasisRepresentation3D(
        metadata,
        axis_representations,
        :identity,
        nothing,
        copy(labels),
        copy(centers_matrix),
        nothing,
        nothing,
        (;),
    )
end

function _cartesian_direct_product_representation(
    basis::MappedUniformBasis;
    route_metadata::NamedTuple = (;),
)
    return _cartesian_direct_product_representation(
        _cartesian_axis_representations(basis);
        route_metadata = route_metadata,
    )
end

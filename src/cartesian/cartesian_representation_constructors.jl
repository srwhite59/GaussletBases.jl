_cartesian_center_matrix(orbitals) = Float64[getproperty(orbital, axis) for orbital in orbitals, axis in (:x, :y, :z)]

# The functions of the axis after the cleanup, not the stretched Gaussians they are made of.
_cartesian_axis_representation(basis::MappedUniformBasis) = _mapped_ordinary_working_basis_representation(basis)

_cartesian_axis_metadata(axis_representations::NamedTuple) = map(axis -> axis.metadata, axis_representations)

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

function _cartesian_direct_product_representation(axis_representations::NamedTuple)
    axis_metadata = _cartesian_axis_metadata(axis_representations)
    axis_centers = map(metadata -> metadata.center_data, Tuple(axis_metadata))
    orbitals = _mapped_cartesian_orbitals(axis_centers...)
    labels = ["g($(orbital.ix),$(orbital.iy),$(orbital.iz))" for orbital in orbitals]
    centers_matrix = _cartesian_center_matrix(orbitals)
    metadata = CartesianBasisMetadata3D(
        :direct_product,
        _cartesian_axis_sharing(axis_representations),
        axis_metadata,
        :cartesian_product_basis,
        map(length, axis_centers),
        length(orbitals),
        length(orbitals),
        nothing,
        labels,
        centers_matrix,
        (;),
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

function _cartesian_direct_product_representation(basis::MappedUniformBasis)
    axis = _cartesian_axis_representation(basis)
    return _cartesian_direct_product_representation((x = axis, y = axis, z = axis))
end

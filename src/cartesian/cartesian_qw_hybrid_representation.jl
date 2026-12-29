function _qwrg_cartesian_parent_representation(
    operators::OrdinaryCartesianOperators3D,
)
    basis = operators.basis
    basis isa _NestedFixedBlock3D && return basis_representation(basis)
    basis isa AbstractBondAlignedOrdinaryQWBasis3D && return basis_representation(basis)
    basis isa MappedUniformBasis && return _cartesian_direct_product_representation(basis)
    throw(
        ArgumentError(
            "Cartesian basis representation does not yet support QW parent basis $(typeof(basis))",
        ),
    )
end

function basis_representation(operators::OrdinaryCartesianOperators3D)
    cartesian_parent = _qwrg_cartesian_parent_representation(operators)
    axis_representations = cartesian_parent.axis_representations
    axis_metadata = _cartesian_axis_metadata(axis_representations)
    size(cartesian_parent.metadata.basis_centers, 1) == operators.gausslet_count || throw(
        ArgumentError(
            "QW Cartesian basis representation requires the parent Cartesian representation to match gausslet_count",
        ),
    )
    supplement_representation = _cartesian_supplement_representation(operators.gaussian_data)
    parent_labels = vcat(
        cartesian_parent.metadata.basis_labels,
        [orbital.label for orbital in supplement_representation.orbitals],
    )
    parent_centers = vcat(
        cartesian_parent.metadata.basis_centers,
        _cartesian_supplement_center_matrix(supplement_representation),
    )
    size(operators.raw_to_final, 1) == length(parent_labels) || throw(
        ArgumentError(
            "QW Cartesian basis representation requires raw_to_final rows to match the explicit raw parent basis dimension",
        ),
    )
    final_labels = _cartesian_labels(operators.orbital_data)
    final_centers = _cartesian_center_matrix(operators.orbital_data)
    metadata = CartesianBasisMetadata3D(
        :hybrid_residual,
        _cartesian_axis_sharing(axis_representations),
        axis_metadata,
        :cartesian_plus_supplement_raw,
        cartesian_parent.metadata.parent_axis_counts,
        size(operators.raw_to_final, 1),
        size(operators.raw_to_final, 2),
        cartesian_parent.metadata.working_box,
        final_labels,
        final_centers,
        (
            gausslet_count = operators.gausslet_count,
            residual_count = operators.residual_count,
            supplement_kind = supplement_representation.supplement_kind,
            supplement_lmax = getfield(supplement_representation.metadata, :lmax),
        ),
    )
    return CartesianBasisRepresentation3D(
        metadata,
        axis_representations,
        :dense,
        Matrix{Float64}(operators.raw_to_final),
        parent_labels,
        parent_centers,
        nothing,
        nothing,
        (; cartesian_parent_representation = cartesian_parent, supplement_representation),
    )
end

basis_metadata(operators::OrdinaryCartesianOperators3D) = basis_representation(operators).metadata

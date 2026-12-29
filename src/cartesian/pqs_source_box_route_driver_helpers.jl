# Private support for `bin/cartesian_ham_builder.jl`.
#
# Keep route bookkeeping here so the executable driver can stay human-facing:
# editable defaults, overrides, visible stages, print, and save.


# Small local utility helpers.

function _pqs_route_driver_axis_counts(parent_axis_counts)
    isnothing(parent_axis_counts) && return nothing
    if hasproperty(parent_axis_counts, :x)
        return (
            x = Int(parent_axis_counts.x),
            y = Int(parent_axis_counts.y),
            z = Int(parent_axis_counts.z),
        )
    end
    length(parent_axis_counts) == 3 || throw(
        ArgumentError("route driver parent_axis_counts must have three axes"),
    )
    return (
        x = Int(parent_axis_counts[1]),
        y = Int(parent_axis_counts[2]),
        z = Int(parent_axis_counts[3]),
    )
end

function _pqs_route_driver_axis_count_tuple(counts)
    isnothing(counts) && return nothing
    return (counts.x, counts.y, counts.z)
end

function _pqs_route_driver_parent_source_box(counts)
    isnothing(counts) && return nothing
    return (x = 1:counts.x, y = 1:counts.y, z = 1:counts.z)
end

function _pqs_route_driver_type_label(object)
    isnothing(object) && return "unavailable"
    return string(nameof(typeof(object)))
end

struct _PQSRouteDriverInventoryRows
    labels::Vector{Symbol}
    values::Vector{Any}
    index_by_label::Dict{Symbol,Int}
end

function _PQSRouteDriverInventoryRows(labels, values)
    label_vector = Symbol[Symbol(label) for label in labels]
    value_vector = Any[value for value in values]
    length(label_vector) == length(value_vector) ||
        throw(DimensionMismatch("inventory row label/value length mismatch"))
    return _PQSRouteDriverInventoryRows(
        label_vector,
        value_vector,
        Dict(label => index for (index, label) in pairs(label_vector)),
    )
end

Base.keys(rows::_PQSRouteDriverInventoryRows) = rows.labels
Base.length(rows::_PQSRouteDriverInventoryRows) = length(rows.labels)
Base.propertynames(rows::_PQSRouteDriverInventoryRows, private::Bool = false) =
    private ? (:labels, :values, :index_by_label) : copy(rows.labels)

Base.hasproperty(rows::_PQSRouteDriverInventoryRows, label::Symbol) =
    label in (:labels, :values, :index_by_label) || haskey(rows.index_by_label, label)

function Base.getproperty(rows::_PQSRouteDriverInventoryRows, label::Symbol)
    label in (:labels, :values, :index_by_label) && return getfield(rows, label)
    index = get(rows.index_by_label, label, 0)
    index > 0 || throw(ArgumentError("unknown route inventory label $(label)"))
    return rows.values[index]
end

Base.getindex(rows::_PQSRouteDriverInventoryRows, label::Symbol) = getproperty(rows, label)

_pqs_source_box_route_driver_inventory_rows(labels, values) =
    _PQSRouteDriverInventoryRows(labels, values)

_pqs_source_box_route_driver_unit_rows(retained_units, field) =
    _pqs_source_box_route_driver_inventory_rows(
        (unit.unit_key for unit in retained_units),
        (getproperty(unit, field) for unit in retained_units),
    )


# Input checks and standard setup.

function _pqs_source_box_route_driver_check_inputs(route_recipe)
    route_recipe.route_family in (:pqs_source_box, :white_lindsey_low_order) || throw(
        ArgumentError("route_family must be :pqs_source_box or :white_lindsey_low_order"),
    )
    route_recipe.pair_factor_normalization in (:density_normalized, :raw_weighted) || throw(
        ArgumentError(
            "pair_factor_normalization must be :density_normalized or :raw_weighted",
        ),
    )
    return nothing
end

function _pqs_source_box_route_driver_positive_integer(value, name::Symbol)
    if value isa Integer
        result = Int(value)
    elseif value isa Real && isinteger(value)
        result = Int(value)
    else
        throw(ArgumentError("$(name) must be a positive integer"))
    end
    result > 0 || throw(ArgumentError("$(name) must be positive"))
    return result
end

function _pqs_source_box_route_driver_positive_float(value, name::Symbol)
    result = Float64(value)
    isfinite(result) && result > 0.0 ||
        throw(ArgumentError("$(name) must be finite and positive"))
    return result
end

function _pqs_source_box_route_driver_public_ns_core_side(n_s)
    n_s_int = _pqs_source_box_route_driver_positive_integer(n_s, :n_s)
    core_cube_side = isodd(n_s_int) ? n_s_int : n_s_int + 1
    core_cube_side > 0 && isodd(core_cube_side) && core_cube_side >= n_s_int ||
        throw(ArgumentError("direct core side must be positive, odd, and at least n_s"))
    return core_cube_side
end

function _pqs_source_box_route_driver_standard_setup(system_inputs, spacing_inputs)
    q = _pqs_source_box_route_driver_positive_integer(spacing_inputs.q, :q)
    n_s = _pqs_source_box_route_driver_positive_integer(spacing_inputs.n_s, :n_s)
    core_cube_side = _pqs_source_box_route_driver_public_ns_core_side(n_s)
    core_spacing = spacing_inputs.core_spacing
    s_factor = _pqs_source_box_route_driver_positive_float(
        get(spacing_inputs, :s_factor, 1.0), :s_factor)
    mapping_s_standard_by_atom =
        isnothing(core_spacing) ?
        ntuple(_ -> nothing, length(system_inputs.nuclear_charges)) :
        Tuple(sqrt(Float64(charge) * Float64(core_spacing)) for
            charge in system_inputs.nuclear_charges)
    mapping_s_effective_by_atom =
        isnothing(core_spacing) ?
        ntuple(_ -> nothing, length(system_inputs.nuclear_charges)) :
        Tuple(s_factor * value for value in mapping_s_standard_by_atom)
    parent_radius = max(Int(ceil(Float64(system_inputs.radius))), n_s)
    parent_axis = -parent_radius:parent_radius
    return (;
        nuclear_charges = Tuple(system_inputs.nuclear_charges),
        atom_locations = Tuple(system_inputs.atom_locations),
        q,
        radius = system_inputs.radius,
        reference_spacing = spacing_inputs.reference_spacing,
        tail_spacing = spacing_inputs.tail_spacing,
        q_to_core_spacing_rule = spacing_inputs.q_to_core_spacing_rule,
        core_spacing,
        s_factor,
        mapping_s_factor = s_factor,
        mapping_s_standard = length(mapping_s_standard_by_atom) == 1 ?
            only(mapping_s_standard_by_atom) : mapping_s_standard_by_atom,
        mapping_s_effective = length(mapping_s_effective_by_atom) == 1 ?
            only(mapping_s_effective_by_atom) : mapping_s_effective_by_atom,
        mapping_s_standard_by_atom,
        mapping_s_effective_by_atom,
        xmax_parallel = get(spacing_inputs, :xmax_parallel, nothing),
        xmax_transverse = get(spacing_inputs, :xmax_transverse, nothing),
        n_s,
        core_cube_side,
        core_cube_side_rule = :public_ns_direct_core_side,
        parent_box_rule = :radius_index_box,
        parent_box = (x = parent_axis, y = parent_axis, z = parent_axis),
        mapping_s = isnothing(core_spacing) ? nothing :
            length(mapping_s_effective_by_atom) == 1 ?
            only(mapping_s_effective_by_atom) : mapping_s_effective_by_atom,
        mapping_s_by_atom = mapping_s_effective_by_atom,
    )
end

function _cartesian_center_list_axis_records(
    center_table,
    axis_index::Int,
    core_spacing::Real,
    s_factor::Real,
)
    records = Dict{Float64,Tuple{Float64,Float64}}()
    for center in center_table
        coordinate = Float64(center.location[axis_index])
        charge = Float64(center.nuclear_charge)
        charge > 0.0 || throw(ArgumentError("Cartesian parent centers require positive nuclear charges"))
        core_range = sqrt(Float64(core_spacing) / charge) / Float64(s_factor)
        target_spacing = Float64(core_spacing)
        records[coordinate] =
            haskey(records, coordinate) ?
            (min(records[coordinate][1], core_range), min(records[coordinate][2], target_spacing)) :
            (core_range, target_spacing)
    end
    coordinates = sort(collect(keys(records)))
    return coordinates,
           [records[coordinate][1] for coordinate in coordinates],
           [records[coordinate][2] for coordinate in coordinates]
end

function _cartesian_center_list_axis_extent(
    center_table,
    axis_index::Int,
    standard_setup,
)
    coordinates = Float64[Float64(center.location[axis_index]) for center in center_table]
    active_axis = maximum(coordinates) - minimum(coordinates) > 1.0e-12
    requested =
        active_axis ?
        get(standard_setup, :xmax_parallel, nothing) :
        get(standard_setup, :xmax_transverse, nothing)
    return Float64(something(requested, standard_setup.radius))
end

function _cartesian_center_list_parent_axis(
    center_table,
    standard_setup,
    parent_inputs,
    axis_index::Int,
)
    isnothing(standard_setup.core_spacing) &&
        throw(ArgumentError("center-list Cartesian parent construction requires core_spacing"))
    coordinates, core_ranges, target_spacings =
        _cartesian_center_list_axis_records(
            center_table,
            axis_index,
            standard_setup.core_spacing,
            standard_setup.s_factor,
        )
    # Lattice and box belong to the nuclei: both are measured from the middle between the outer ones.
    middle = (first(coordinates) + last(coordinates)) / 2
    mapping = fit_combined_invsqrt_mapping(
        centers = coordinates,
        core_ranges = core_ranges,
        target_spacings = target_spacings,
        tail_spacing = standard_setup.tail_spacing,
        origin = middle,
    )
    extent = _cartesian_center_list_axis_extent(center_table, axis_index, standard_setup)
    count = _qwrg_mapped_odd_count_for_interval(
        mapping,
        middle - extent,
        middle + extent;
        reference_spacing = standard_setup.reference_spacing,
    )
    family = get(parent_inputs, :parent_axis_family,
        :G10)
    axis = build_basis(MappedUniformBasisSpec(
        family;
        count,
        mapping,
        reference_spacing = standard_setup.reference_spacing,
    ))
    return axis, count
end

function _cartesian_center_list_parent_basis_object(
    center_table,
    classification,
    standard_setup,
    parent_inputs,
)
    classification.system_classification == :one_center && return nothing
    axes_and_counts = ntuple(
        axis_index ->
            _cartesian_center_list_parent_axis(
                center_table,
                standard_setup,
                parent_inputs,
                axis_index,
            ),
        3,
    )
    axes = (x = axes_and_counts[1][1], y = axes_and_counts[2][1],
        z = axes_and_counts[3][1])
    counts = (x = axes_and_counts[1][2], y = axes_and_counts[2][2],
        z = axes_and_counts[3][2])
    return CartesianParentGaussletBases.CartesianParentGaussletBasis3D(
        axes;
        metadata = (
            basis_family = :center_list_mapped_uniform_cartesian_product,
            axis_basis_helper = :_cartesian_center_list_parent_basis_object,
            reference_spacing = standard_setup.reference_spacing,
            core_spacing = standard_setup.core_spacing,
            mapping_s_factor = standard_setup.mapping_s_factor,
            mapping_s_standard_by_atom = standard_setup.mapping_s_standard_by_atom,
            mapping_s_effective_by_atom = standard_setup.mapping_s_effective_by_atom,
            atom_symbols = Tuple(center.atom_symbol for center in center_table),
            nuclear_charges = Tuple(center.nuclear_charge for center in center_table),
            atom_locations = Tuple(center.location for center in center_table),
            axis_counts = counts,
        ),
    )
end

function _cartesian_axis_bundle_from_parent_basis_object(parent_basis_object, parent_inputs)
    axes = CartesianParentGaussletBases.parent_axes(parent_basis_object)
    hasproperty(parent_inputs, :coulomb_expansion) ||
        throw(ArgumentError("Cartesian parent inputs require a producer-owned Coulomb expansion"))
    expansion = parent_inputs.coulomb_expansion
    expansion isa CoulombGaussianExpansion ||
        throw(ArgumentError("Cartesian parent Coulomb expansion has the wrong type"))
    backend =
        hasproperty(parent_inputs, :parent_axis_bundle_backend) ?
        parent_inputs.parent_axis_bundle_backend :
        :pgdg_localized_experimental
    function _axis_bundle(axis)
        bundle = _mapped_ordinary_gausslet_1d_bundle(
            axis;
            exponents = expansion.exponents,
            center = 0.0,
            backend,
        )
        pgdg = bundle.pgdg_intermediate
        length(pgdg.exponents) == length(expansion) &&
            pgdg.exponents == expansion.exponents ||
            throw(ArgumentError("parent PGDG Coulomb exponent sequence mismatch"))
        return bundle
    end
    return _CartesianNestedAxisBundles3D(
        _axis_bundle(axes.x),
        _axis_bundle(axes.y),
        _axis_bundle(axes.z),
    )
end

function _cartesian_parent_symbol_tuple(atom_symbols)
    atom_symbols isa AbstractString && return (atom_symbols,)
    atom_symbols isa Symbol && return (atom_symbols,)
    return Tuple(atom_symbols)
end

function _cartesian_parent_location_tuple(location)
    length(location) == 3 || throw(
        ArgumentError("cartesian parent center locations must be three-dimensional"),
    )
    return (Float64(location[1]), Float64(location[2]), Float64(location[3]))
end

function _cartesian_parent_center_table(system, standard_setup)
    atom_symbols = _cartesian_parent_symbol_tuple(system.atom_symbols)
    nuclear_charges = Tuple(standard_setup.nuclear_charges)
    atom_locations = Tuple(standard_setup.atom_locations)
    length(atom_symbols) == length(nuclear_charges) == length(atom_locations) || throw(
        ArgumentError("cartesian parent requires matching atom symbols, charges, and locations"),
    )
    return Tuple(
        (
            center_index = index,
            center_key = Symbol(:center_, index),
            atom_symbol = atom_symbols[index],
            nuclear_charge = nuclear_charges[index],
            location = _cartesian_parent_location_tuple(atom_locations[index]),
        ) for index in eachindex(atom_symbols)
    )
end

function _cartesian_parent_axis_metadata(center_table; atol::Float64 = 1.0e-12)
    isempty(center_table) && throw(
        ArgumentError("cartesian parent requires at least one center"),
    )
    reference_location = first(center_table).location
    active_axes = Tuple(
        axis for (axis, axis_index) in zip((:x, :y, :z), 1:3)
        if any(
            center ->
                abs(center.location[axis_index] - reference_location[axis_index]) > atol,
            center_table,
        )
    )
    axis_aligned = length(active_axes) <= 1
    chain_axis = axis_aligned && !isempty(active_axes) ? only(active_axes) : nothing
    axis_index_by_symbol = (x = 1, y = 2, z = 3)
    center_axis_coordinates =
        isnothing(chain_axis) ?
        () :
        Tuple(center.location[getproperty(axis_index_by_symbol, chain_axis)] for center in center_table)

    return (
        active_axes,
        axis_aligned,
        bond_axis = length(center_table) == 2 ? chain_axis : nothing,
        chain_axis,
        center_axis_coordinates,
        center_axis_order = isempty(center_axis_coordinates) ?
            () :
            Tuple(sortperm(collect(center_axis_coordinates))),
    )
end

function _cartesian_parent_system_classification(center_table, axis_metadata)
    atom_count = length(center_table)
    if atom_count == 1
        return (
            system_classification = :one_center,
            bond_axis = nothing,
            chain_axis = nothing,
        )
    elseif atom_count == 2 && !isnothing(axis_metadata.bond_axis)
        return (
            system_classification = :bond_aligned_diatomic,
            bond_axis = axis_metadata.bond_axis,
            chain_axis = axis_metadata.chain_axis,
        )
    elseif atom_count == 2
        return (
            system_classification = :non_axis_aligned_diatomic,
            bond_axis = nothing,
            chain_axis = nothing,
        )
    elseif !isnothing(axis_metadata.chain_axis)
        return (
            system_classification = :axis_aligned_chain_metadata_only,
            bond_axis = nothing,
            chain_axis = axis_metadata.chain_axis,
        )
    end
    return (
        system_classification = :unsupported_general_multi_atom,
        bond_axis = nothing,
        chain_axis = nothing,
    )
end

function _cartesian_one_center_parent_mapping(center, standard_setup, parent_inputs)
    rule = get(parent_inputs, :parent_mapping_rule, :identity_mapping)
    rule === :identity_mapping && return IdentityMapping(), :IdentityMapping
    rule === :white_lindsey_atomic_mapping || throw(
        ArgumentError("unsupported one-center parent_mapping_rule $(repr(rule))"),
    )
    d = get(parent_inputs, :parent_mapping_d, nothing)
    isnothing(d) && throw(
        ArgumentError("white_lindsey_atomic_mapping parent mapping requires parent_mapping_d"),
    )
    Z = something(get(parent_inputs, :parent_mapping_Z, nothing), center.nuclear_charge)
    tail_spacing =
        something(get(parent_inputs, :parent_mapping_tail_spacing, nothing),
            standard_setup.tail_spacing)
    return white_lindsey_atomic_mapping(;
        Z = Float64(Z),
        d = Float64(d),
        tail_spacing = Float64(tail_spacing),
        s_factor = get(parent_inputs, :parent_mapping_s_factor,
            standard_setup.s_factor),
    ), :white_lindsey_atomic_mapping
end

function _cartesian_one_center_parent_basis_object(
    center_table,
    classification,
    standard_setup,
    route_axis_counts,
    parent_inputs,
)
    classification.system_classification == :one_center || return nothing

    counts = route_axis_counts.parent_axis_counts
    isnothing(counts) &&
        throw(ArgumentError("one-center Cartesian parent construction requires axis counts"))

    center = first(center_table)
    origin_centered = all(abs.(center.location) .<= 1.0e-12)
    origin_centered || throw(
        ArgumentError("one-center Cartesian parent construction expects an origin-centered atom"),
    )

    family = get(parent_inputs, :parent_axis_family, :G10)
    mapping, mapping_label =
        _cartesian_one_center_parent_mapping(center, standard_setup, parent_inputs)
    axis_cache = Dict{Int, Any}()
    function _axis_for_count(count)
        axis_count = Int(count)
        get!(axis_cache, axis_count) do
            build_basis(MappedUniformBasisSpec(
                family;
                count = axis_count,
                mapping,
                reference_spacing = standard_setup.reference_spacing,
            ))
        end
    end

    return CartesianParentGaussletBases.CartesianParentGaussletBasis3D(
        (;
            x = _axis_for_count(counts.x),
            y = _axis_for_count(counts.y),
            z = _axis_for_count(counts.z),
        );
        metadata = (
            basis_family = :one_center_mapped_uniform_cartesian_product,
            axis_basis_helper = :_cartesian_one_center_parent_basis_object,
            axis_family = Symbol(family),
            mapping = mapping_label,
            mapping_s_factor = standard_setup.mapping_s_factor,
            mapping_s_standard = standard_setup.mapping_s_standard,
            mapping_s_effective = standard_setup.mapping_s_effective,
            reference_spacing = standard_setup.reference_spacing,
            atom_symbol = center.atom_symbol,
            nuclear_charge = center.nuclear_charge,
            atom_location = center.location,
            axis_counts = counts,
        ),
    )
end

function _cartesian_parent_object_carry(
    center_table,
    classification,
    standard_setup,
    parent_axis,
    route_axis_counts,
    parent_inputs,
)
    one_center_parent_basis =
        _cartesian_one_center_parent_basis_object(
            center_table, classification, standard_setup,
            route_axis_counts, parent_inputs)
    center_list_parent_basis =
        isnothing(one_center_parent_basis) ?
        _cartesian_center_list_parent_basis_object(
            center_table,
            classification,
            standard_setup,
            parent_inputs,
        ) :
        nothing
    parent_basis_object =
        isnothing(one_center_parent_basis) ?
        center_list_parent_basis :
        one_center_parent_basis
    isnothing(parent_basis_object) &&
        throw(ArgumentError("Cartesian parent construction did not produce a parent basis object"))

    axis_bundle_object =
        _cartesian_axis_bundle_from_parent_basis_object(
            parent_basis_object,
            parent_inputs,
        )

    return (;
        parent_basis_object,
        parent_axis_bundle_object = axis_bundle_object,
        parent_axis_counts =
            _pqs_route_driver_axis_counts(
                CartesianParentGaussletBases.parent_axis_counts(parent_basis_object),
            ),
    )
end

# Parent-axis construction.

function _pqs_source_box_route_driver_parent_axis(
    standard_setup,
    system_inputs,
)
    requested_counts = _pqs_route_driver_axis_counts(system_inputs.parent_axis_counts)
    axis_counts = isnothing(requested_counts) ? (;
        x = length(standard_setup.parent_box.x),
        y = length(standard_setup.parent_box.y),
        z = length(standard_setup.parent_box.z),
    ) : requested_counts
    geometry = (;
        bond_axis = hasproperty(system_inputs, :bond_axis) ? system_inputs.bond_axis : nothing,
        bond_length =
            hasproperty(system_inputs, :bond_length) ? system_inputs.bond_length : nothing,
    )

    return (;
        parent_axis_counts = axis_counts,
        geometry,
    )
end


# Route axis counts.

function _pqs_source_box_route_driver_route_axis_counts(
    standard_setup,
    parent_axis,
)
    counts = parent_axis.parent_axis_counts
    counts.x >= standard_setup.q &&
        counts.y >= standard_setup.q &&
        counts.z >= standard_setup.q ||
        throw(ArgumentError("parent axis counts must be at least q on every axis"))

    return (;
        parent_axis_counts = counts,
    )
end


# Route facts, contracts, diagnostics, and report assembly.

function _pqs_source_box_route_driver_shared_unit_fields()
    return (
        :unit_key,
        :unit_role,
        :retained_unit_kind,
        :source_family,
        :source_box,
        :source_dimensions,
        :source_dimension,
        :retained_rule_kind,
        :retained_rule_derivation,
        :retained_range,
        :retained_count,
        :provenance_label,
        :weight_semantics,
    )
end

function _pqs_source_box_route_driver_pair_entry_fields()
    return (
        :pair_key,
        :pair_family,
        :pair_kind,
        :source_box_algorithmic_path,
        :fallback_oracle_path,
        :transpose_policy,
        :output_representation,
    )
end

function _pqs_source_box_route_driver_check_record_fields(record, expected_fields, label)
    actual_fields = Tuple(keys(record))
    actual_fields == expected_fields || throw(
        ArgumentError("$(label) fields $(actual_fields) do not match $(expected_fields)"),
    )
    return record
end

function _pqs_source_box_route_driver_unit_record(;
    unit_key,
    unit_role,
    retained_unit_kind,
    source_family,
    source_box,
    source_dimensions,
    source_dimension = isnothing(source_dimensions) ? nothing : prod(source_dimensions),
    retained_rule_kind,
    retained_rule_derivation,
    retained_range,
    retained_count,
    provenance_label,
    weight_semantics,
)
    if !isnothing(source_dimensions) && !isnothing(source_dimension)
        derived_source_dimension = prod(source_dimensions)
        source_dimension == derived_source_dimension || throw(
            ArgumentError("source_dimension $(source_dimension) does not match $(derived_source_dimension)"),
        )
    end

    record = (;
        unit_key,
        unit_role,
        retained_unit_kind,
        source_family,
        source_box,
        source_dimensions,
        source_dimension,
        retained_rule_kind,
        retained_rule_derivation,
        retained_range,
        retained_count,
        provenance_label,
        weight_semantics,
    )
    return _pqs_source_box_route_driver_check_record_fields(
        record,
        _pqs_source_box_route_driver_shared_unit_fields(),
        :retained_unit,
    )
end

function _pqs_source_box_route_driver_inventory_retained_dimension(retained_units)
    isempty(retained_units) && return 0
    any(unit -> isnothing(unit.retained_range), retained_units) && return nothing
    return maximum(last(unit.retained_range) for unit in retained_units)
end

function _pqs_source_box_route_driver_unit_inventory(retained_units)
    expected_fields = _pqs_source_box_route_driver_shared_unit_fields()
    for unit in retained_units
        _pqs_source_box_route_driver_check_record_fields(
            unit,
            expected_fields,
            :retained_unit,
        )
    end

    return (;
        retained_units,
        source_boxes =
            _pqs_source_box_route_driver_unit_rows(retained_units, :source_box),
        source_dimensions =
            _pqs_source_box_route_driver_unit_rows(retained_units, :source_dimensions),
        retained_counts =
            _pqs_source_box_route_driver_unit_rows(retained_units, :retained_count),
        ranges =
            _pqs_source_box_route_driver_unit_rows(retained_units, :retained_range),
        retained_dimension =
            _pqs_source_box_route_driver_inventory_retained_dimension(retained_units),
    )
end

function _pqs_source_box_route_driver_inventory_map_matches(existing, derived)
    length(keys(existing)) == length(keys(derived)) || return false
    for key in keys(derived)
        hasproperty(existing, key) || return false
        getproperty(existing, key) == getproperty(derived, key) || return false
    end
    return true
end

function _pqs_source_box_route_driver_pair_inventory(
    pair_entries;
    expected_families = nothing,
)
    expected_fields = _pqs_source_box_route_driver_pair_entry_fields()
    for entry in pair_entries
        _pqs_source_box_route_driver_check_record_fields(
            entry,
            expected_fields,
            :pair_entry,
        )
    end
    families = isnothing(expected_families) ?
        Symbol[family for family in unique(entry.pair_family for entry in pair_entries)] :
        Symbol[Symbol(family) for family in expected_families]
    pair_family_counts = _pqs_source_box_route_driver_inventory_rows(
        families,
        (count(entry -> entry.pair_family == family, pair_entries) for family in families),
    )
    return (; pair_entries, pair_family_counts)
end

# High-level driver facade.

function cartesian_system(system_inputs)
    return system_inputs
end

function cartesian_recipe(route_inputs)
    if hasproperty(route_inputs, :source_box) &&
       hasproperty(route_inputs, :white_lindsey)
        route_recipe = route_inputs
    else
        run_h1 = get(route_inputs, :run_h1, true)
        run_h1_j = get(route_inputs, :run_h1_j, false)
        private_rhf_inputs =
            get(route_inputs, :private_rhf_inputs, (; run_private_rhf = false))
        run_private_rhf = get(private_rhf_inputs, :run_private_rhf, false)
        run_final_basis = get(route_inputs, :run_final_basis, nothing)
        source_box_recipe = route_inputs.route_family == :pqs_source_box ? (;
            route_shape = route_inputs.route_shape,
            product_body_rule = route_inputs.product_body_rule,
            pqs_retained_rule = route_inputs.pqs_retained_rule,
            product_retained_rule = route_inputs.product_retained_rule,
            source_span = get(route_inputs, :source_span, :ordinary)) : nothing
        white_lindsey_recipe = route_inputs.route_family == :white_lindsey_low_order ? (;
            route_shape = route_inputs.white_lindsey_route_shape,
            mapping_rule = route_inputs.white_lindsey_mapping_rule,
            nesting_rule = route_inputs.white_lindsey_nesting_rule,
            retained_rule = route_inputs.white_lindsey_retained_rule,
            operator_rule = route_inputs.white_lindsey_operator_rule) : nothing
        route_recipe = (;
            route_family = route_inputs.route_family,
            route_kind = route_inputs.route_kind,
            terms = route_inputs.terms,
            pair_factor_normalization = route_inputs.pair_factor_normalization,
            source_box = source_box_recipe,
            white_lindsey = white_lindsey_recipe,
            supplement_policy = get(route_inputs, :supplement_policy, nothing),
            supplement_basis = get(route_inputs, :supplement_basis, nothing),
            supplement_lmax = get(route_inputs, :supplement_lmax, nothing),
            supplement_uncontracted =
                get(route_inputs, :supplement_uncontracted, nothing),
            run_final_basis =
                isnothing(run_final_basis) ?
                (run_h1 || run_h1_j || run_private_rhf) :
                run_final_basis,
            run_h1,
            run_h1_j,
            private_rhf_inputs,
        )
    end

    _pqs_source_box_route_driver_check_inputs(route_recipe)
    return route_recipe
end

function cartesian_parent(system, spacing_inputs, parent_inputs, recipe)
    standard_setup =
        _pqs_source_box_route_driver_standard_setup(system, spacing_inputs)
    center_table = _cartesian_parent_center_table(system, standard_setup)
    center_axis_metadata = _cartesian_parent_axis_metadata(center_table)
    classification =
        _cartesian_parent_system_classification(center_table, center_axis_metadata)
    parent_axis =
        _pqs_source_box_route_driver_parent_axis(
            standard_setup, system)
    route_axis_counts =
        _pqs_source_box_route_driver_route_axis_counts(
            standard_setup, parent_axis)
    object_carry = _cartesian_parent_object_carry(
        center_table, classification, standard_setup,
        parent_axis, route_axis_counts, parent_inputs)
    parent_axis_counts =
        isnothing(object_carry.parent_axis_counts) ?
        route_axis_counts.parent_axis_counts :
        object_carry.parent_axis_counts

    return (;
        system,
        spacing_inputs,
        parent_inputs,
        standard_setup,
        atom_count = length(center_table),
        atom_symbols = Tuple(center.atom_symbol for center in center_table),
        nuclear_charges = Tuple(center.nuclear_charge for center in center_table),
        atom_locations = Tuple(center.location for center in center_table),
        center_table,
        system_classification = classification.system_classification,
        bond_axis = classification.bond_axis,
        axis_counts = parent_axis_counts,
        physical_box = standard_setup.parent_box,
        parent_basis_object = object_carry.parent_basis_object,
        parent_axis_bundle_object = object_carry.parent_axis_bundle_object,
    )
end

function _pqs_source_box_route_driver_terminal_parent_axes(parent)
    axes = CartesianParentGaussletBases.parent_axes(parent.parent_basis_object)
    return (
        collect(axes.x.center_data),
        collect(axes.y.center_data),
        collect(axes.z.center_data),
    )
end

function _pqs_source_box_route_driver_terminal_nuclear_positions(parent)
    return Tuple(
        ntuple(axis -> Float64(location[axis]), 3)
        for location in parent.atom_locations
    )
end

function _pqs_source_box_route_driver_shell_stage_terminal_shellification(
    parent,
    recipe,
)
    parent_axes = _pqs_source_box_route_driver_terminal_parent_axes(parent)
    nuclear_positions =
        _pqs_source_box_route_driver_terminal_nuclear_positions(parent)
    policy =
        parent.system_classification == :one_center ?
        CartesianShellification.OneCenterShellification(;
            core_side = parent.standard_setup.core_cube_side,
            q = parent.standard_setup.n_s,
        ) :
        CartesianShellification.AtomOutwardShellification(;
            core_side = parent.standard_setup.core_cube_side,
            q = parent.standard_setup.n_s,
            bond_axis = parent.bond_axis,
        )
    plan = CartesianShellification.shellify(parent_axes, nuclear_positions, policy)
    scaffold = CartesianShellification.scaffold(
        plan;
        route_family = recipe.route_family,
    )
    return (;
        status = :available_terminal_cartesian_shellification_geometry,
        blocker = nothing,
        policy,
        plan,
        raw_plan = CartesianShellification.raw_plan(plan),
        scaffold,
        region_count = scaffold.region_count,
        ordered_region_roles = scaffold.ordered_region_roles,
        spatial_policy_order = scaffold.spatial_policy_order,
        coverage_complete = scaffold.coverage.coverage_complete,
        central_gap_region_count = scaffold.central_gap_region_count,
        central_midpoint_slab_count = scaffold.central_midpoint_slab_count,
        central_distorted_product_box_count =
            scaffold.central_distorted_product_box_count,
        central_distorted_product_box_metadata =
            scaffold.central_distorted_product_box_metadata,
    )
end

function _pqs_source_box_route_driver_blocked_terminal_shellification(
    parent,
    recipe,
    error,
)
    return (;
        status = :blocked_terminal_cartesian_shellification_geometry,
        blocker = Symbol(nameof(typeof(error))),
        blocker_message = sprint(showerror, error),
        policy = nothing,
        plan = nothing,
        raw_plan = nothing,
        scaffold = nothing,
        route_family = recipe.route_family,
        system_classification = parent.system_classification,
        bond_axis = parent.bond_axis,
        core_side = parent.standard_setup.core_cube_side,
        q = parent.standard_setup.q,
        parent_axis_counts = parent.axis_counts,
    )
end

function _pqs_source_box_route_driver_shell_stage_low_order_shellization(
    parent,
    recipe;
)
    uses_terminal_shellification =
        (
            recipe.route_family == :white_lindsey_low_order &&
            parent.system_classification in (:one_center, :bond_aligned_diatomic)
        ) ||
        (
            recipe.route_family == :pqs_source_box &&
            parent.system_classification in (:one_center, :bond_aligned_diatomic)
        )
    uses_terminal_shellification ||
        return nothing

    terminal = try
        _pqs_source_box_route_driver_shell_stage_terminal_shellification(
            parent,
            recipe,
        )
    catch error
        (error isa ArgumentError || error isa DimensionMismatch) || rethrow()
        _pqs_source_box_route_driver_blocked_terminal_shellification(
            parent,
            recipe,
            error,
        )
    end
    return (;
        status = terminal.status,
        blocker = terminal.blocker,
        blocker_message = get(terminal, :blocker_message, nothing),
        route_family = recipe.route_family,
        shellification_kind = :terminal_cartesian_shellification_geometry,
        terminal_shellification = terminal,
        shellification_plan = get(terminal, :plan, nothing),
        raw_shellification_plan = get(terminal, :raw_plan, nothing),
        shellification_scaffold = get(terminal, :scaffold, nothing),
        region_count = get(terminal, :region_count, nothing),
        ordered_region_roles = get(terminal, :ordered_region_roles, ()),
        spatial_policy_order = get(terminal, :spatial_policy_order, nothing),
        coverage_complete = get(terminal, :coverage_complete, false),
        central_gap_region_count = get(terminal, :central_gap_region_count, 0),
        central_midpoint_slab_count =
            get(terminal, :central_midpoint_slab_count, 0),
        central_distorted_product_box_count =
            get(terminal, :central_distorted_product_box_count, 0),
        central_distorted_product_box_metadata =
            get(terminal, :central_distorted_product_box_metadata, ()),
    )
end

function cartesian_shells(
    parent,
    spacing_inputs,
    recipe;
)
    route_skeleton =
        _pqs_source_box_route_driver_route_skeleton(
            parent.axis_counts, spacing_inputs, recipe)
    shellification =
        _pqs_source_box_route_driver_shell_stage_low_order_shellization(
            parent,
            recipe;
        )
    retained_units = collect(route_skeleton.retained_units)
    pair_entries = collect(route_skeleton.pair_entries)

    return (;
        spacing_inputs,
        route_family = route_skeleton.route_family,
        route_kind = get(route_skeleton, :route_kind, recipe.route_kind),
        shellification_status =
            isnothing(shellification) ?
            :not_requested :
            shellification.status,
        shellification_blocker =
            isnothing(shellification) ?
            nothing :
            shellification.blocker,
        shellification_blocker_message =
            isnothing(shellification) ?
            nothing :
            get(shellification, :blocker_message, nothing),
        shellification_plan =
            isnothing(shellification) ?
            nothing :
            shellification.shellification_plan,
        shellification_scaffold =
            isnothing(shellification) ?
            nothing :
            shellification.shellification_scaffold,
        shellification_kind =
            isnothing(shellification) ?
            nothing :
            shellification.shellification_kind,
        route_shape = route_skeleton.route_shape,
        retained_units,
        pair_entries,
        pair_family_counts = route_skeleton.pair_family_counts,
    )
end

function _pqs_source_box_route_driver_terminal_lowering_family(route_family)
    route_family == :white_lindsey_low_order &&
        return :white_lindsey_low_order
    route_family == :pqs_source_box && return :pqs
    return nothing
end

function _pqs_source_box_route_driver_empty_terminal_lowering_contract_kind_counts()
    return _cartesian_terminal_region_lowering_contract_kind_counts(())
end

function _pqs_source_box_route_driver_terminal_lowering_policy(
    route_lowering_family,
    retained_q,
)
    route_lowering_family == :white_lindsey_low_order &&
        return CartesianTerminalLowering.WhiteLindseyLowering()
    if route_lowering_family == :pqs
        q = _pqs_source_box_route_driver_positive_integer(retained_q, :q)
        return CartesianTerminalLowering.PQSLowering(q = q)
    end
    return nothing
end

function _pqs_source_box_route_driver_wl_contract_with_retained_count(contract, q::Int)
    contract.lowering_kind === :white_lindsey_boundary_strata || return contract
    return CartesianTerminalLowering.TerminalLoweringContract(
        contract.contract_key,
        contract.terminal_region_key,
        contract.terminal_region_role,
        contract.terminal_region_kind,
        contract.lowering_kind,
        contract.owned_support,
        contract.source_cpbs,
        contract.retained_rule,
        contract.realization_rule,
        contract.final_unit_granularity,
        contract.materialized,
        merge(contract.metadata, (; white_lindsey_retained_count_1d = q)),
    )
end

function _pqs_source_box_route_driver_wl_retained_count_plan(plan, retained_q)
    CartesianTerminalLowering.policy_kind(plan.policy) === :white_lindsey_terminal_lowering ||
        return plan
    q = _pqs_source_box_route_driver_positive_integer(retained_q, :q)
    selected = CartesianTerminalLowering.TerminalLoweringContract[
        _pqs_source_box_route_driver_wl_contract_with_retained_count(contract, Int(q))
        for contract in CartesianTerminalLowering.selected_contracts(plan)
    ]
    return CartesianTerminalLowering.TerminalLoweringPlan(
        plan.policy, plan.available_contracts, selected, plan.summary, plan.metadata)
end

function _pqs_source_box_route_driver_complete_shell_source_dimensions(parent, region, q::Int)
    raw = region.raw_region
    isnothing(raw.inner_exclusion_box) &&
        throw(ArgumentError("shared complete-shell source dimensions require an inner exclusion box"))
    basis = (; nuclei = parent.standard_setup.atom_locations)
    retention = _nested_resolve_complete_shell_retention(q)
    live_timing = timing_live_enabled()
    set_timing_live!(false)
    try
        return _nested_diatomic_source_box_dimension_plan(
            basis,
            parent.parent_axis_bundle_object,
            raw.outer_box,
            raw.inner_exclusion_box,
            retention;
            bond_axis = get(raw.metadata, :bond_axis, parent.bond_axis),
            nside = q,
            selected_q = q,
            shared_shell_angular_resolution_scale = 1.4,
            support_count = raw.support_count,
        )
    finally
        set_timing_live!(live_timing)
    end
end

function _pqs_source_box_route_driver_aspect_shell_contract(contract, dimensions)
    wl_metadata = contract.lowering_kind === :white_lindsey_boundary_strata ?
        merge(contract.metadata, (;
            source_mode_shape = dimensions.source_mode_dims,
            source_mode_policy =
                :diatomic_shared_shell_adaptive_angular_source_box,
        )) : nothing
    return CartesianTerminalLowering.TerminalLoweringContract(
        contract.contract_key,
        contract.terminal_region_key,
        contract.terminal_region_role,
        contract.terminal_region_kind,
        contract.lowering_kind,
        contract.owned_support,
        contract.source_cpbs,
        contract.retained_rule,
        contract.realization_rule,
        contract.final_unit_granularity,
        contract.materialized,
        isnothing(wl_metadata) ? merge(contract.metadata, (;
            source_mode_shape = dimensions.source_mode_dims,
            raw_source_dims = dimensions.raw_source_dims,
            selected_q = dimensions.selected_q,
            raw_q = dimensions.raw_q,
            raw_L = dimensions.raw_L,
            L = dimensions.raw_L,
            axis_selector_retained_counts =
                dimensions.axis_selector_retained_counts,
            pqs_retained_count =
                _nested_diatomic_projected_q_shell_retained_count(
                    dimensions.source_mode_dims,
                ),
            source_mode_policy =
                :diatomic_shared_shell_adaptive_angular_source_box,
        )) : wl_metadata,
    )
end

function _pqs_source_box_route_driver_aspect_shell_lowering_plan(
    parent,
    shellification_plan,
    plan,
    retained_q,
)
    plan isa CartesianTerminalLowering.TerminalLoweringPlan || return plan
    policy_kind = CartesianTerminalLowering.policy_kind(plan.policy)
    policy_kind in (:pqs_terminal_lowering, :white_lindsey_terminal_lowering) ||
        return plan
    parent.system_classification === :bond_aligned_diatomic || return plan
    parent.bond_axis === :z || return plan
    q = _pqs_source_box_route_driver_positive_integer(
        policy_kind === :pqs_terminal_lowering ?
        retained_q : parent.standard_setup.n_s,
        :q,
    )
    region_by_key = Dict(
        region.key => region for region in
        CartesianShellification.terminal_regions(shellification_plan)
    )
    dimensions_by_region = Dict{Symbol,Any}()
    function enriched(contract)
        contract.lowering_kind in
            (:pqs_filled_source_cpb, :white_lindsey_boundary_strata) ||
            return contract
        contract.terminal_region_kind === :complete_shell || return contract
        region = get(region_by_key, contract.terminal_region_key, nothing)
        isnothing(region) && return contract
        region.role === :shared_molecular_shell || return contract
        dimensions = get!(dimensions_by_region, contract.terminal_region_key) do
            _pqs_source_box_route_driver_complete_shell_source_dimensions(
                parent,
                region,
                q,
            )
        end
        return _pqs_source_box_route_driver_aspect_shell_contract(contract, dimensions)
    end
    available = CartesianTerminalLowering.TerminalLoweringContract[
        enriched(contract) for contract in CartesianTerminalLowering.available_contracts(plan)
    ]
    selected = CartesianTerminalLowering.TerminalLoweringContract[
        enriched(contract) for contract in CartesianTerminalLowering.selected_contracts(plan)
    ]
    return CartesianTerminalLowering.TerminalLoweringPlan(
        plan.policy, available, selected, plan.summary, plan.metadata)
end

function _pqs_source_box_route_driver_source_mode_overrides(overrides, route_q)
    q = _pqs_source_box_route_driver_positive_integer(route_q, :q)
    normalized = NamedTuple{(:role, :shell_index, :owner, :source_q),
        Tuple{Symbol,Int,Symbol,Int}}[]
    (overrides isa Tuple || overrides isa AbstractVector) ||
        throw(ArgumentError("source_mode_overrides must be a tuple or vector of records"))
    isempty(overrides) && return normalized
    selectors = Set{Tuple{Symbol,Int,Symbol}}()
    expected = Set((:role, :shell_index, :owner, :source_q))
    for record in overrides
        record isa NamedTuple && length(propertynames(record)) == 4 &&
            Set(propertynames(record)) == expected ||
            throw(ArgumentError("source_mode_overrides records require exactly role, shell_index, owner, source_q"))
        role = record.role
        role in (:atom_local_shell, :shared_molecular_shell) ||
            throw(ArgumentError("source_mode_overrides role is unsupported"))
        record.shell_index isa Integer && !(record.shell_index isa Bool) &&
            record.shell_index > 0 ||
            throw(ArgumentError("source_mode_overrides shell_index must be a positive non-Boolean integer"))
        record.owner === :all ||
            throw(ArgumentError("source_mode_overrides owner must be :all"))
        record.source_q isa Integer && !(record.source_q isa Bool) &&
            record.source_q >= 3 && record.source_q != q ||
            throw(ArgumentError("source_mode_overrides source_q must be a non-Boolean integer at least 3 and different from route q"))
        selector = (role, Int(record.shell_index), :all)
        selector in selectors &&
            throw(ArgumentError("duplicate source_mode_overrides selector $(selector)"))
        push!(selectors, selector)
        push!(normalized, (; role, shell_index = Int(record.shell_index),
            owner = :all, source_q = Int(record.source_q)))
    end
    sort!(normalized; by = row ->
        (row.role === :atom_local_shell ? 1 : 2, row.shell_index))
    return normalized
end

function _pqs_source_box_route_driver_atom_shell_override_contract(contract, source_q)
    shape = (source_q, source_q, source_q)
    return CartesianTerminalLowering.TerminalLoweringContract(
        contract.contract_key, contract.terminal_region_key,
        contract.terminal_region_role, contract.terminal_region_kind,
        contract.lowering_kind, contract.owned_support, contract.source_cpbs,
        contract.retained_rule, contract.realization_rule,
        contract.final_unit_granularity, contract.materialized,
        merge(contract.metadata, (; source_mode_shape = shape,
            pqs_retained_count =
                _nested_diatomic_projected_q_shell_retained_count(shape))))
end

function _pqs_source_box_route_driver_source_mode_override_plan(
    parent, shellification_plan, plan, normalized)
    isempty(normalized) && return plan
    plan isa CartesianTerminalLowering.TerminalLoweringPlan ||
        throw(ArgumentError("source_mode_overrides require a terminal lowering plan"))
    CartesianTerminalLowering.policy_kind(plan.policy) === :pqs_terminal_lowering ||
        throw(ArgumentError("source_mode_overrides require PQS lowering"))
    regions = CartesianShellification.terminal_regions(shellification_plan)
    region_by_key = Dict(region.key => region for region in regions)
    selected = CartesianTerminalLowering.selected_contracts(plan)
    eligible = Dict(contract.terminal_region_key => contract for contract in selected
        if contract.lowering_kind === :pqs_filled_source_cpb &&
            contract.terminal_region_kind === :complete_shell)
    match_map = Dict{Symbol,Any}()
    for override in normalized
        matches = [region for region in regions
            if region.role === override.role &&
                region.raw_region.shell_index == override.shell_index &&
                haskey(eligible, region.key)]
        if override.role === :atom_local_shell
            length(matches) == 2 || throw(ArgumentError(
                "atom-local source_mode_overrides must match a complete symmetric owner pair"))
            sort([Int(region.raw_region.atom_index) for region in matches]) == [1, 2] ||
                throw(ArgumentError("atom-local source_mode_overrides owner pair is incomplete"))
        else
            length(matches) == 1 || throw(ArgumentError(
                "shared-shell source_mode_overrides must match exactly one region"))
        end
        for region in matches
            match_map[region.key] = override
        end
    end
    dimensions = Dict{Symbol,Any}()
    function rewritten(contract)
        contract.lowering_kind === :pqs_filled_source_cpb || return contract
        contract.terminal_region_kind === :complete_shell || return contract
        override = get(match_map, contract.terminal_region_key, nothing)
        isnothing(override) && return contract
        region = region_by_key[contract.terminal_region_key]
        override.role === :atom_local_shell &&
            return _pqs_source_box_route_driver_atom_shell_override_contract(
                contract, override.source_q)
        dims = get!(dimensions, contract.terminal_region_key) do
            _pqs_source_box_route_driver_complete_shell_source_dimensions(
                parent, region, override.source_q)
        end
        return _pqs_source_box_route_driver_aspect_shell_contract(contract, dims)
    end
    available_contracts = CartesianTerminalLowering.TerminalLoweringContract[
        rewritten(contract) for contract in
        CartesianTerminalLowering.available_contracts(plan)]
    selected_contracts = CartesianTerminalLowering.TerminalLoweringContract[
        rewritten(contract) for contract in selected]
    return CartesianTerminalLowering.TerminalLoweringPlan(
        plan.policy, available_contracts, selected_contracts,
        plan.summary, plan.metadata)
end

function _pqs_source_box_route_driver_terminal_lowering_plan(
    parent,
    shellification_plan,
    route_lowering_family,
    retained_q,
    source_span,
    source_mode_overrides,
)
    normalized_overrides =
        _pqs_source_box_route_driver_source_mode_overrides(
            source_mode_overrides, retained_q)
    if !isempty(normalized_overrides)
        parent.system_classification === :bond_aligned_diatomic ||
            throw(ArgumentError(
                "source_mode_overrides require a bond-aligned diatomic"))
        parent.bond_axis === :z || throw(ArgumentError(
            "source_mode_overrides require the z-axis diatomic path"))
        source_span === :ordinary || throw(ArgumentError(
            "source_mode_overrides require source_span=:ordinary"))
    end
    shellification_plan isa CartesianShellification.ShellificationPlan || return nothing

    policy =
        _pqs_source_box_route_driver_terminal_lowering_policy(
            route_lowering_family,
            retained_q,
        )
    if isnothing(policy)
        isempty(normalized_overrides) && return nothing
        throw(ArgumentError("source_mode_overrides require PQS lowering"))
    end
    plan = CartesianTerminalLowering.lower_terminal_regions(shellification_plan, policy)
    plan = _pqs_source_box_route_driver_wl_retained_count_plan(plan, retained_q)
    plan = _pqs_source_box_route_driver_aspect_shell_lowering_plan(
        parent,
        shellification_plan,
        plan,
        retained_q,
    )
    return _pqs_source_box_route_driver_source_mode_override_plan(
        parent, shellification_plan, plan, normalized_overrides)
end

function _pqs_source_box_route_driver_terminal_lowering_metadata(
    contract,
    field::Symbol,
    default = nothing,
)
    return hasproperty(contract.metadata, field) ?
           getproperty(contract.metadata, field) :
           default
end

function _pqs_source_box_route_driver_terminal_region_key(unit)
    return Symbol("terminal_region_", string(unit.terminal_region_order_index))
end

function _pqs_source_box_route_driver_unit_for_terminal_lowering_contract(
    unit_inventory,
    contract,
)
    matched_unit = nothing
    match_count = 0
    for unit in unit_inventory.terminal_region_units
        _pqs_source_box_route_driver_terminal_region_key(unit) ==
            contract.terminal_region_key || continue
        matched_unit = unit
        match_count += 1
    end
    match_count == 1 ||
        throw(
            ArgumentError(
                "expected exactly one terminal-region unit for $(contract.terminal_region_key)",
            ),
        )
    return matched_unit
end

function _pqs_source_box_route_driver_terminal_lowering_source_cpb_plan_kind(
    contract,
)
    kind = CartesianTerminalLowering.lowering_kind(contract)
    kind === :direct_core_identity_cpb && return :direct_coordinate_product_source
    kind == :white_lindsey_boundary_strata &&
        return :complete_shell_boundary_strata
    kind == :pqs_filled_source_cpb && return :filled_source_cpb
    kind == :distorted_product_box_comx &&
        return :central_distorted_product_box_source
    return :terminal_lowering_source_cpb
end

function _pqs_source_box_route_driver_terminal_lowering_source_cpb_plan_box(
    contract,
)
    source_cpbs = CartesianTerminalLowering.source_cpbs(contract)
    length(source_cpbs) == 1 || return nothing
    return CartesianCPB.intervals(only(source_cpbs))
end

function _pqs_source_box_route_driver_terminal_lowering_source_family_counts(
    contract,
)
    return (;
        facet_cpb =
            _pqs_source_box_route_driver_terminal_lowering_metadata(
                contract,
                :facet_count,
                0,
            ),
        edge_cpb =
            _pqs_source_box_route_driver_terminal_lowering_metadata(
                contract,
                :edge_count,
                0,
            ),
        corner_cpb =
            _pqs_source_box_route_driver_terminal_lowering_metadata(
                contract,
                :corner_count,
                0,
            ),
    )
end

function _pqs_source_box_route_driver_terminal_lowering_retained_rule(contract)
    kind = CartesianTerminalLowering.lowering_kind(contract)
    kind == :white_lindsey_boundary_strata &&
        return :white_lindsey_boundary_strata_children
    kind == :pqs_filled_source_cpb &&
        return :boundary_comx_product_mode_selection
    return contract.retained_rule
end

function _pqs_source_box_route_driver_terminal_lowering_shell_realization_status(
    contract,
)
    kind = CartesianTerminalLowering.lowering_kind(contract)
    kind == :pqs_filled_source_cpb &&
        return :projection_lowdin_planned_not_materialized
    return :not_materialized
end

function _pqs_source_box_route_driver_terminal_lowering_final_granularity(
    contract,
)
    kind = CartesianTerminalLowering.lowering_kind(contract)
    kind == :white_lindsey_boundary_strata &&
        return :white_lindsey_boundary_strata_children_planned
    kind == :pqs_filled_source_cpb &&
        return :single_pqs_shell_realized_unit_planned
    kind == :distorted_product_box_comx &&
        return :single_distorted_product_box_unit_planned
    return :single_direct_source_cpb
end

function _pqs_source_box_route_driver_terminal_lowering_contract_record(
    contract,
    unit,
    contract_index::Int,
)
    lowering_kind = CartesianTerminalLowering.lowering_kind(contract)
    source_cpbs = CartesianTerminalLowering.source_cpbs(contract)
    source_cpb_plan_box =
        _pqs_source_box_route_driver_terminal_lowering_source_cpb_plan_box(
            contract,
        )
    source_cpb_count = length(source_cpbs)
    identity_like =
        _pqs_source_box_route_driver_terminal_lowering_metadata(
            contract,
            :identity_like,
            false,
        )
    source_cpb_plan_equals_owned_support =
        unit.terminal_region_kind != :complete_shell
    source_mode_shape =
        _pqs_source_box_route_driver_terminal_lowering_metadata(
            contract,
            :source_mode_shape,
            nothing,
        )
    return (;
        object_kind = :cartesian_terminal_region_lowering_contract,
        status = :planned_not_materialized,
        contract_index,
        contract_key =
            Symbol(String(unit.unit_key), "_", String(lowering_kind)),
        terminal_region_key = contract.terminal_region_key,
        unit_index = unit.unit_index,
        unit_key = unit.unit_key,
        unit_role = unit.unit_role,
        unit_kind = unit.unit_kind,
        terminal_region_order_index = unit.terminal_region_order_index,
        terminal_region_role = unit.terminal_region_role,
        terminal_region_kind = unit.terminal_region_kind,
        lowering_contract_kind = lowering_kind,
        outer_box = unit.outer_box,
        box = unit.outer_box,
        inner_exclusion_box = unit.inner_exclusion_box,
        support_count = unit.support_count,
        owned_support_status = unit.owned_support_status,
        owned_support_is_cpb = unit.owned_support_is_cpb,
        shellification_region_is_cpb = unit.shellification_region_is_cpb,
        shellification_region_is_lowering_source =
            unit.shellification_region_is_lowering_source,
        source_cpb = source_cpb_count == 1 ? only(source_cpbs) : nothing,
        source_cpbs,
        source_cpb_plan_status = :planned_not_materialized,
        source_cpb_plan_box,
        source_cpb_plan_kind =
            _pqs_source_box_route_driver_terminal_lowering_source_cpb_plan_kind(
                contract,
            ),
        source_cpb_plan_equals_owned_support,
        source_cpb_count,
        source_cpb_family_counts =
            _pqs_source_box_route_driver_terminal_lowering_source_family_counts(
                contract,
            ),
        identity_like_source_contract = identity_like,
        retained_rule =
            _pqs_source_box_route_driver_terminal_lowering_retained_rule(
                contract,
            ),
        source_mode_shape,
        q =
            _pqs_source_box_route_driver_terminal_lowering_metadata(
                contract,
                :q,
                nothing,
            ),
        L =
            _pqs_source_box_route_driver_terminal_lowering_metadata(
                contract,
                :L,
                nothing,
            ),
        aspect_ratio =
            _pqs_source_box_route_driver_terminal_lowering_metadata(
                contract,
                :aspect_ratio,
                nothing,
            ),
        intermediate_retained_space_status =
            lowering_kind in (:pqs_filled_source_cpb, :distorted_product_box_comx) ?
            :planned_not_materialized :
            :not_materialized,
        shell_realization_status =
            _pqs_source_box_route_driver_terminal_lowering_shell_realization_status(
                contract,
            ),
        face_edge_corner_decomposition_required =
            lowering_kind == :white_lindsey_boundary_strata,
        final_unit_count_planned =
            lowering_kind == :white_lindsey_boundary_strata ? source_cpb_count : 1,
        final_unit_granularity =
            _pqs_source_box_route_driver_terminal_lowering_final_granularity(
                contract,
            ),
        metadata = merge(
            unit.metadata,
            (;
                terminal_lowering_contract_key = contract.contract_key,
                terminal_lowering_plan_contract = true,
            ),
        ),
        provenance = (;
            source = :terminal_lowering_plan_compatibility_adapter,
            unit_inventory_source =
                :_cartesian_terminal_shellification_region_unit_inventory,
            unit_key = unit.unit_key,
            terminal_region_key = contract.terminal_region_key,
            terminal_region_role = unit.terminal_region_role,
            terminal_region_kind = unit.terminal_region_kind,
        ),
    )
end

function _pqs_source_box_route_driver_terminal_lowering_contract_inventory_from_plan(
    terminal_lowering_plan,
    unit_inventory,
)
    terminal_lowering_plan isa CartesianTerminalLowering.TerminalLoweringPlan ||
        throw(
            ArgumentError(
                "terminal lowering compatibility inventory requires a TerminalLoweringPlan",
            ),
        )
    unit_inventory.object_kind == :cartesian_terminal_region_unit_inventory ||
        throw(
            ArgumentError(
                "terminal lowering compatibility inventory requires a terminal-region unit inventory",
            ),
        )

    typed_contracts =
        CartesianTerminalLowering.available_contracts(terminal_lowering_plan)
    lowering_contracts = [
        _pqs_source_box_route_driver_terminal_lowering_contract_record(
            contract,
            _pqs_source_box_route_driver_unit_for_terminal_lowering_contract(
                unit_inventory,
                contract,
            ),
            contract_index,
        )
        for (contract_index, contract) in enumerate(typed_contracts)
    ]
    return (;
        lowering_contract_count = length(lowering_contracts),
        lowering_contracts,
        lowering_contract_kinds =
            [contract.lowering_contract_kind for contract in lowering_contracts],
        lowering_contract_kind_counts =
            _cartesian_terminal_region_lowering_contract_kind_counts(
                lowering_contracts,
            ),
    )
end

function _pqs_source_box_route_driver_source_span(recipe)
    recipe.route_family === :pqs_source_box || return :ordinary
    source_span = get(recipe.source_box, :source_span, :ordinary)
    source_span in (:ordinary, :mapped_comx) ||
        throw(ArgumentError("PQS source_span must be :ordinary or :mapped_comx"))
    return source_span
end

function _pqs_source_box_route_driver_pqs_source_shape(unit)
    shape = haskey(unit.metadata, :source_mode_shape) ?
        unit.metadata.source_mode_shape :
        nothing
    if shape isa Tuple && length(shape) == 3 &&
       all(dim -> dim isa Integer && dim > 0, shape)
        return Tuple(Int(dim) for dim in shape)::NTuple{3,Int}
    end
    q = haskey(unit.metadata, :q) ? unit.metadata.q : nothing
    q isa Integer && q > 0 && return (Int(q), Int(q), Int(q))
    throw(ArgumentError("mapped-COMX PQS source span requires source mode dimensions"))
end

function _pqs_source_box_route_driver_mapped_comx_axis_facts(parent, unit)
    unit.unit_kind === :pqs_shell_retained_unit || return nothing
    length(unit.source_cpbs) == 1 ||
        throw(ArgumentError("mapped-COMX PQS source span requires one source CPB"))
    source_cpb = only(unit.source_cpbs)
    source_cpb isa CartesianCPB.CoordinateProductBox ||
        throw(ArgumentError("mapped-COMX PQS source span requires a coordinate product source box"))
    intervals = CartesianCPB.intervals(source_cpb)
    axis_sources = (
        _nested_axis_pgdg(parent.parent_axis_bundle_object, :x),
        _nested_axis_pgdg(parent.parent_axis_bundle_object, :y),
        _nested_axis_pgdg(parent.parent_axis_bundle_object, :z),
    )
    return CartesianPairBlockMaterialization.pqs_source_axis_transform_facts_from_pgdg_axes(
        axis_sources;
        source_intervals = intervals,
        source_mode_dims = _pqs_source_box_route_driver_pqs_source_shape(unit),
        source_span = :mapped_comx,
    )
end

function _pqs_source_box_route_driver_retained_unit_with_metadata(unit, metadata)
    return CartesianRetainedUnits.RetainedUnitRecord(
        unit.unit_key, unit.unit_index, unit.unit_kind, unit.source_contract_key,
        unit.terminal_region_key, unit.terminal_region_role,
        unit.terminal_region_kind, unit.lowering_kind, unit.retained_rule,
        unit.realization_rule, unit.owned_support, unit.source_cpbs,
        unit.source_cpb_index, unit.dimension_status, unit.dimension,
        unit.column_range_status, unit.column_range, unit.route_core_final_unit,
        unit.materialized, metadata,
    )
end

function _pqs_source_box_route_driver_native_shell_index_by_region(shellification_plan)
    indices = Dict{Symbol,Int}()
    for region in CartesianShellification.terminal_regions(shellification_plan)
        raw_index = region.raw_region.shell_index
        raw_index isa Integer && raw_index > 0 || continue
        indices[region.key] = Int(raw_index)
    end
    return indices
end

function _pqs_source_box_route_driver_enriched_retained_unit_plan(
    parent, shellification_plan, retained_unit_plan, source_span,
)
    shell_index_by_region =
        _pqs_source_box_route_driver_native_shell_index_by_region(shellification_plan)
    isempty(shell_index_by_region) && source_span === :ordinary && return retained_unit_plan
    units, changed = CartesianRetainedUnits.RetainedUnitRecord[], false
    for unit in CartesianRetainedUnits.units(retained_unit_plan)
        metadata = unit.metadata
        shell_index = get(shell_index_by_region, unit.terminal_region_key, nothing)
        metadata = isnothing(shell_index) ? metadata :
            merge(metadata, (; terminal_region_shell_index = shell_index))
        facts = source_span === :ordinary ? nothing :
            _pqs_source_box_route_driver_mapped_comx_axis_facts(parent, unit)
        metadata = isnothing(facts) ? metadata :
            merge(metadata, (;
                source_mode_shape = facts.source_mode_dims,
                raw_product_source_axis_transform_facts = facts.axis_transform_facts,
            ))
        unit_changed = metadata !== unit.metadata
        changed |= unit_changed
        push!(units, unit_changed ?
            _pqs_source_box_route_driver_retained_unit_with_metadata(unit, metadata) : unit)
    end
    changed || return retained_unit_plan
    return CartesianRetainedUnits.RetainedUnitPlan(
        retained_unit_plan.policy,
        retained_unit_plan.lowering_plan,
        units,
        retained_unit_plan.summary,
        retained_unit_plan.metadata,
    )
end

function _pqs_source_box_route_driver_unit_stage_low_order_summary(
    parent, shells, recipe; source_mode_overrides = ())
    shellification_plan = get(shells, :shellification_plan, nothing)
    shellification_scaffold = get(shells, :shellification_scaffold, nothing)
    shellification_kind = get(shells, :shellification_kind, nothing)
    (isnothing(shellification_plan) || isnothing(shellification_scaffold)) &&
        return nothing

    unit_inventory =
        _cartesian_terminal_shellification_region_unit_inventory(
            shellification_scaffold,
        )
    route_lowering_family =
        _pqs_source_box_route_driver_terminal_lowering_family(
            shells.route_family)
    source_span = _pqs_source_box_route_driver_source_span(recipe)
    lowering_plan =
        _pqs_source_box_route_driver_terminal_lowering_plan(
            parent,
            shellification_plan,
            route_lowering_family,
            shells.spacing_inputs.q,
            source_span,
            source_mode_overrides,
        )
    lowering_contract_inventory =
        lowering_plan isa CartesianTerminalLowering.TerminalLoweringPlan ?
        _pqs_source_box_route_driver_terminal_lowering_contract_inventory_from_plan(
            lowering_plan,
            unit_inventory,
        ) :
        nothing
    retained_unit_plan =
        lowering_plan isa CartesianTerminalLowering.TerminalLoweringPlan ?
        CartesianRetainedUnits.retained_unit_plan(lowering_plan) :
        nothing
    if retained_unit_plan isa CartesianRetainedUnits.RetainedUnitPlan
        retained_unit_plan = _pqs_source_box_route_driver_enriched_retained_unit_plan(
            parent,
            shellification_plan,
            retained_unit_plan,
            source_span,
        )
    end

    return (;
        shellification_kind,
        lowering_contract_inventory,
        retained_unit_plan,
    )
end

function cartesian_units(parent, shells, recipe; source_mode_overrides = ())
    low_order_units =
        _pqs_source_box_route_driver_unit_stage_low_order_summary(
            parent, shells, recipe; source_mode_overrides)
    retained_units = shells.retained_units
    pair_entries = shells.pair_entries
    unit_inventory = _pqs_source_box_route_driver_unit_inventory(retained_units)
    pair_inventory =
        _pqs_source_box_route_driver_pair_inventory(
            pair_entries;
            expected_families = keys(shells.pair_family_counts),
        )

    return (;
        parent,
        route_family = recipe.route_family,
        route_kind = recipe.route_kind,
        shellification_status =
            get(shells, :shellification_status, :not_requested),
        shellification_blocker =
            get(shells, :shellification_blocker, nothing),
        shellification_blocker_message =
            get(shells, :shellification_blocker_message, nothing),
        low_order_units,
        shellification_kind = shells.shellification_kind,
        route_shape = shells.route_shape,
        retained_units,
        retained_counts = unit_inventory.retained_counts,
        ranges = unit_inventory.ranges,
        retained_dimension = unit_inventory.retained_dimension,
        pair_entries,
        pair_family_counts = pair_inventory.pair_family_counts,
    )
end

function _pqs_source_box_route_driver_transform_stage_low_order_summary(units)
    low_order_units = get(units, :low_order_units, nothing)
    isnothing(low_order_units) && return nothing

    retained_unit_plan = low_order_units.retained_unit_plan
    retained_unit_transform_contract_plan =
        retained_unit_plan isa CartesianRetainedUnits.RetainedUnitPlan ?
        CartesianRetainedUnitTransformContracts.retained_unit_transform_contract_plan(
            retained_unit_plan,
        ) :
        nothing
    terminal_retained_rule_plan =
        _pqs_source_box_route_driver_terminal_retained_rule_plan(
            units.parent,
            low_order_units,
            retained_unit_plan,
            retained_unit_transform_contract_plan,
        )
    return (;
        retained_unit_transform_contract_plan,
        terminal_retained_rule_plan,
    )
end

function _pqs_source_box_route_driver_terminal_basis_realization(
    units,
    low_order_transforms,
    recipe,
)
    isnothing(low_order_transforms) && return nothing
    contract_plan = low_order_transforms.retained_unit_transform_contract_plan
    contracts =
        CartesianRetainedUnitTransformContracts.transform_contracts(contract_plan)
    if recipe.route_family === :pqs_source_box
        plan = low_order_transforms.terminal_retained_rule_plan
        plan.status === :available_terminal_retained_rule_plan || return nothing
        return CartesianFinalBasisRealization.pqs_terminal_basis_realization(
            plan.support_plan.terminal_support_records,
            plan.records,
            contracts,
            units.parent.parent_axis_bundle_object,
        )
    elseif recipe.route_family === :white_lindsey_low_order
        retained_units =
            CartesianRetainedUnits.units(contract_plan.retained_unit_plan)
        return CartesianFinalBasisRealization.white_lindsey_terminal_basis_realization(
            retained_units,
            contracts,
            units.parent.parent_axis_bundle_object,
        )
    end
    return nothing
end

function cartesian_transforms(units, recipe)
    retained_units = units.retained_units
    low_order_transforms =
        _pqs_source_box_route_driver_transform_stage_low_order_summary(units)
    terminal_basis_realization =
        _pqs_source_box_route_driver_terminal_basis_realization(
            units,
            low_order_transforms,
            recipe,
        )
    return (;
        route_family = recipe.route_family,
        route_kind = recipe.route_kind,
        retained_units,
        shellification_status =
            get(units, :shellification_status, :not_requested),
        shellification_blocker =
            get(units, :shellification_blocker, nothing),
        shellification_blocker_message =
            get(units, :shellification_blocker_message, nothing),
        low_order_transforms,
        terminal_retained_rule_plan =
            isnothing(low_order_transforms) ?
            nothing :
            low_order_transforms.terminal_retained_rule_plan,
        retained_unit_transform_contract_plan =
            isnothing(low_order_transforms) ?
            nothing :
            low_order_transforms.retained_unit_transform_contract_plan,
        terminal_basis_realization,
        shellification_kind = units.shellification_kind,
        pair_entries = units.pair_entries,
        pair_family_counts = units.pair_family_counts,
        retained_counts =
            _pqs_source_box_route_driver_unit_rows(retained_units, :retained_count),
        ranges =
            _pqs_source_box_route_driver_unit_rows(retained_units, :retained_range),
        retained_dimension =
            _pqs_source_box_route_driver_inventory_retained_dimension(retained_units),
    )
end

function _pqs_source_box_route_driver_pair_keys_from_entries(pair_entries)
    return [pair.pair_key for pair in pair_entries]
end

function _pqs_source_box_route_driver_pair_stage_low_order_summary(
    transforms,
)
    low_order_transforms = get(transforms, :low_order_transforms, nothing)
    isnothing(low_order_transforms) && return nothing

    return (;
        shellification_kind = get(transforms, :shellification_kind, nothing),
        pair_entries = transforms.pair_entries,
        pair_keys = _pqs_source_box_route_driver_pair_keys_from_entries(
            transforms.pair_entries),
        pair_family_counts = transforms.pair_family_counts,
    )
end

function cartesian_pair_terms(units, transforms, recipe)
    low_order_pairs =
        _pqs_source_box_route_driver_pair_stage_low_order_summary(
            transforms,
        )

    return (;
        route_family = recipe.route_family,
        route_kind = recipe.route_kind,
        retained_dimension = transforms.retained_dimension,
        low_order_pairs,
        pair_entries = transforms.pair_entries,
        pair_keys = _pqs_source_box_route_driver_pair_keys_from_entries(
            transforms.pair_entries),
        pair_family_counts = transforms.pair_family_counts,
    )
end

function _pqs_source_box_route_driver_assembly_stage_low_order_summary(pairs)
    low_order_pairs =
        hasproperty(pairs, :low_order_pairs) ? pairs.low_order_pairs : nothing
    isnothing(low_order_pairs) && return nothing

    pair_entries = hasproperty(low_order_pairs, :pair_entries) ?
                   low_order_pairs.pair_entries :
                   pairs.pair_entries
    return (;
        shellification_kind = low_order_pairs.shellification_kind,
        pair_entries,
        pair_keys = _pqs_source_box_route_driver_pair_keys_from_entries(
            pair_entries),
        pair_family_counts = hasproperty(low_order_pairs, :pair_family_counts) ?
                             low_order_pairs.pair_family_counts :
                             pairs.pair_family_counts,
    )
end

function _pqs_source_box_route_driver_descriptor_property(
    object,
    key::Symbol,
    default = nothing,
)
    object isa NamedTuple && haskey(object, key) && return getfield(object, key)
    hasproperty(object, key) && return getproperty(object, key)
    return default
end

function _pqs_source_box_route_driver_complete_core_shell_center_records(parent)
    center_table =
        hasproperty(parent, :center_table) ? parent.center_table : nothing
    isnothing(center_table) && return nothing, (:center_table,)
    centers = Tuple(center_table)
    isempty(centers) && return nothing, (:center_table,)
    records = Tuple(
        (;
            center_key = center.center_key,
            center_index = center.center_index,
            location = center.location,
            charge = Float64(center.nuclear_charge),
            nuclear_charge = Float64(center.nuclear_charge),
        ) for center in centers
    )
    return records, ()
end

function _pqs_source_box_route_driver_complete_core_shell_axis_layers(
    parent_axis_bundle_object,
)
    missing = Symbol[]
    layers = Dict{Symbol,Any}()
    for axis in (:x, :y, :z)
        pgdg = _nested_axis_pgdg(parent_axis_bundle_object, axis)
        if isnothing(pgdg)
            push!(missing, Symbol(axis, "_pgdg_intermediate"))
            continue
        end
        layer =
            _pqs_source_box_route_driver_descriptor_property(
                pgdg,
                :auxiliary_layer,
            )
        if isnothing(layer)
            push!(missing, Symbol(axis, "_auxiliary_layer"))
            continue
        end
        layers[axis] = layer
    end
    isempty(missing) || return nothing, Tuple(missing)
    return (x = layers[:x], y = layers[:y], z = layers[:z]), ()
end

function cartesian_assembly(parent, shells, units, transforms, pairs, recipe)
    low_order_assembly =
        _pqs_source_box_route_driver_assembly_stage_low_order_summary(pairs)
    return (;
        route_family = get(shells, :route_family, recipe.route_family),
        route_kind = get(shells, :route_kind, recipe.route_kind),
        route_shape = get(shells, :route_shape, nothing),
        low_order_assembly,
    )
end

function cartesian_report(system, parent, assembly, recipe)
    standard_setup = parent.standard_setup
    low_order_assembly = assembly.low_order_assembly

    source_recipe =
        recipe.route_family == :pqs_source_box ? recipe.source_box : recipe.white_lindsey
    private_rhf_inputs = get(recipe, :private_rhf_inputs, (;))
    system_metadata = (;
        atom_symbols = parent.atom_symbols,
        nuclear_charges = parent.nuclear_charges,
        atom_locations = parent.atom_locations,
        nup = get(system, :nup, nothing),
        ndn = get(system, :ndn, nothing),
        bond_axis = parent.bond_axis,
        bond_length = get(system, :bond_length, nothing),
        radius = get(system, :radius, nothing),
        map_backend = get(system, :map_backend, nothing),
    )
    recipe_metadata = (;
        route_family = recipe.route_family,
        route_kind = recipe.route_kind,
        route_shape = get(source_recipe, :route_shape, nothing),
        q = standard_setup.q,
        n_s = standard_setup.n_s,
        core_cube_side = standard_setup.core_cube_side,
        reference_spacing = standard_setup.reference_spacing,
        tail_spacing = standard_setup.tail_spacing,
        q_to_core_spacing_rule = standard_setup.q_to_core_spacing_rule,
        core_spacing = standard_setup.core_spacing,
        mapping_s_factor = standard_setup.mapping_s_factor,
        mapping_s_standard = standard_setup.mapping_s_standard,
        mapping_s_effective = standard_setup.mapping_s_effective,
        xmax_parallel = standard_setup.xmax_parallel,
        xmax_transverse = standard_setup.xmax_transverse,
        terms = recipe.terms,
        pair_factor_normalization = recipe.pair_factor_normalization,
        supplement_policy = get(recipe, :supplement_policy, nothing),
        run_final_basis = get(recipe, :run_final_basis, false),
        run_h1 = get(recipe, :run_h1, false),
        run_h1_j = get(recipe, :run_h1_j, false),
        run_private_rhf = get(private_rhf_inputs, :run_private_rhf, false),
        product_body_rule = get(source_recipe, :product_body_rule, nothing),
        pqs_retained_rule = get(source_recipe, :pqs_retained_rule, nothing),
        product_retained_rule = get(source_recipe, :product_retained_rule, nothing),
        white_lindsey_mapping_rule = get(source_recipe, :mapping_rule, nothing),
        white_lindsey_nesting_rule = get(source_recipe, :nesting_rule, nothing),
        white_lindsey_retained_rule = get(source_recipe, :retained_rule, nothing),
        white_lindsey_operator_rule = get(source_recipe, :operator_rule, nothing),
    )
    parent_summary = (;
        atom_count = parent.atom_count,
        system_classification = parent.system_classification,
        center_table = parent.center_table,
        axis_counts = parent.axis_counts,
        physical_box = parent.physical_box,
    )
    route_summary = (;
        route_shape = get(assembly, :route_shape, nothing),
        shellification_kind = get(low_order_assembly, :shellification_kind, nothing),
    )

    return (;
        generated_at = Base.Libc.strftime("%Y-%m-%dT%H:%M:%S", time()),
        route_family = get(assembly, :route_family, recipe.route_family),
        route_kind = get(assembly, :route_kind, recipe.route_kind),
        standard_setup,
        system_metadata,
        recipe_metadata,
        parent_summary,
        route_summary,
        parent_basis_object = parent.parent_basis_object,
        parent_axis_bundle_object = parent.parent_axis_bundle_object,
        axis_bundle_backend = parent.parent_inputs.parent_axis_bundle_backend,
    )
end

function _collinear_terminal_basis(axes, bundles, z, core_side, nref, outer_count, scale; q=nothing)
    C = CartesianFinalBasisRealization
    dims = ntuple(a -> length(axes[a]), 3)
    overlaps = ntuple(a -> _nested_axis_pgdg(bundles, (:x, :y, :z)[a]).overlap, 3)
    blocks = C.CartesianTerminalBasisBlock[]
    retention = _nested_resolve_complete_shell_retention(nref)
    nuclei = [(0.0, 0.0, position) for position in z]
    function append_block!(kind, indices, states, coefficients)
        isempty(indices) && return
        start = isempty(blocks) ? 1 : last(last(blocks).column_range) + 1
        n = isnothing(coefficients) ? length(indices) : size(coefficients, 2)
        push!(blocks, C.CartesianTerminalBasisBlock(Symbol(kind, "_", length(blocks) + 1),
            indices, states, coefficients, start:start+n-1))
    end
    function support(box, excluded)
        states = [(x, y, zz) for x in box[1] for y in box[2] for zz in box[3]
            if !any(all((x, y, zz)[a] in b[a] for a in 1:3) for b in excluded)]
        return [_cartesian_flat_index(s..., dims) for s in states], states
    end
    direct!(box, excluded) = append_block!(:direct, support(box, excluded)..., nothing)
    function shell!(outer, inner)
        indices, states = support(outer, [inner])
        shape = _nested_diatomic_source_box_dimension_plan((; nuclei), bundles,
            outer, inner, retention; bond_axis = :z, nside = nref, selected_q = nref,
            shared_shell_angular_resolution_scale = scale,
            support_count = length(states)).source_mode_dims
        if !isnothing(q)
            shape = (q, q, shape[3])
            all(0 < shape[a] <= length(outer[a]) for a in 1:3) ||
                throw(ArgumentError("prescribed q shell dimensions exceed source intervals"))
        end
        modes = _nested_projected_q_shell_boundary_comx_product_modes(shape)
        record = (unit_key = Symbol("shell_", length(blocks) + 1),
            support_indices = indices, support_states = states,
            outer_box = outer, source_mode_shape = shape)
        rule = (retained_rule_kind = :boundary_comx_product_mode_selection,
            transform_kind = :source_mode_column_selector, source_mode_dims = shape,
            source_mode_ordering = :x_major_y_major_z_fast,
            retained_column_indices = modes.column_indices,
            retained_mode_indices = modes.mode_indices, retained_count = length(modes.column_indices))
        result = C._realize_shell((support_record = record,),
            (metadata = (raw_product_source_retained_rule = rule,),),
            bundles, overlaps, 1e-10, 1e-14)
        append_block!(:shell, result...)
    end
    function slab!(piece)
        result = C._terminal_compact_thin_slab_block(
            [CartesianCPB.cpb(piece.box)], piece.metadata, bundles)
        _, states, coefficients = result
        C._matrix_identity_error(coefficients' *
            C._support_action(states, states, coefficients, overlaps)) <= 1e-10 ||
            throw(ArgumentError("collinear outer slab overlap is not identity"))
        append_block!(:outer, result...)
    end
    CartesianShellification._collinear_terminal_geometry(
        direct!, shell!, slab!, axes, z, core_side, outer_count)
    return C.CartesianTerminalBasisRealization(blocks, last(last(blocks).column_range), 0.0)
end

function _matched_h4_terminal_bases(a, b; ns, expansion::CoulombGaussianExpansion, padding=10.0)
    ns isa Integer && !(ns isa Bool) && 3 <= ns < typemax(Int) ||
        throw(ArgumentError("rectangle ns must be an integer >= 3, not Bool"))
    ns = Int(ns)
    positive(value, name) = _pqs_source_box_route_driver_positive_float(value, name)
    ax, by = positive(a, :a)/2, positive(b, :b)/2
    padding = positive(padding, :padding)
    min(ax, by) > 0 || throw(ArgumentError("rectangle half sides must be positive"))
    basis = (nuclei=[(x, y, 0.0) for x in (-ax, ax) for y in (-by, by)],)
    atoms = [(location = p, nuclear_charge = 1.0) for p in basis.nuclei]
    axes, bundles = @timeg "rectangle parent" begin
        parent_axes = ntuple(j -> first(_cartesian_center_list_parent_axis(atoms,
            (core_spacing=1.2/(ns-1), s_factor=1.0, reference_spacing=1.0, tail_spacing=2.8,
                radius=(ax, by, 0.0)[j]+padding), (;), j)), 3)
        parts = map(axis -> _mapped_ordinary_gausslet_1d_bundle(axis;
            exponents=expansion.exponents, backend=:pgdg_localized_experimental), parent_axes)
        parent_axes, _CartesianNestedAxisBundles3D(parts...)
    end
    C = CartesianFinalBasisRealization
    labels = (:x, :y, :z)
    pgdg = map(axis -> _nested_axis_pgdg(bundles, axis), labels)
    overlaps = map(axis -> axis.overlap, pgdg)
    pqs, wl = C.CartesianTerminalBasisBlock[], C.CartesianTerminalBasisBlock[]
    dims = length.(axes)
    nextcol(blocks) = isempty(blocks) ? 1 : last(last(blocks).column_range) + 1
    function support(box, excluded=())
        states = [(x, y, z) for x in box[1] for y in box[2] for z in box[3]
            if !any(b -> all((x, y, z)[j] in b[j] for j in 1:3), excluded)]
        return [_cartesian_flat_index(s..., dims) for s in states], states
    end
    function direct!(kind, box, excluded)
        indices, states = support(box, excluded)
        isempty(indices) && return
        record = (unit_key=Symbol(kind, "_", length(pqs)+1), support_indices=indices, support_states=states)
        C._append_direct!(pqs, (support_record=record,), bundles, overlaps, nextcol(pqs), 1e-10)
        push!(wl, last(pqs))
    end
    function shell!(outer, inner, merged)
        shape = @timeg "rectangle selector" begin
            band = any(merged) ? _nested_diatomic_shared_shell_reference_band(
                basis, bundles, outer; nside=ns, angular_resolution_scale=1.4) : nothing
            ntuple(3) do j
                merged[j] || return ns
                choice = _nested_diatomic_choose_shell_axis_retain_count(
                    basis, bundles, labels[j], inner[j], outer, band; minimum_retained=ns-2)
                @debug "Rectangle angular selector" outer axis=labels[j] choice.retain choice.parent_limited choice.lower_band_limited
                choice.retain + 2
            end
        end
        all(shape .<= length.(outer)) || throw(ArgumentError("rectangle shell counts exceed source"))
        indices, states = support(outer, (inner,))
        key = Symbol("shell_", length(pqs)+1)
        modes = _nested_projected_q_shell_boundary_comx_product_modes(shape)
        n = prod(shape) - prod(shape .- 2)
        record = (unit_key=key, support_indices=indices, support_states=states,
            outer_box=outer, source_mode_shape=shape)
        rule = (retained_rule_kind=:boundary_comx_product_mode_selection,
            transform_kind=:source_mode_column_selector, source_mode_dims=shape,
            source_mode_ordering=:x_major_y_major_z_fast, retained_column_indices=modes.column_indices,
            retained_mode_indices=modes.mode_indices, retained_count=n)
        @timeg "rectangle PQS realization" C._push_block!(pqs, key, C._realize_shell(
            (support_record=record,), (metadata=(raw_product_source_retained_rule=rule,),),
            bundles, overlaps, 1e-10, 1e-14)..., nextcol(pqs))
        @timeg "rectangle WL realization" begin
            strata = CartesianCPB.complete_shell_boundary_strata(CartesianCPB.cpb(outer), CartesianCPB.cpb(inner))
            coefficients = zeros(length(indices), n)
            col = 0
            for cpb in strata.all_strata
                rows, _, c = C._wl_boundary_stratum_block((source_cpbs=(cpb,),
                    terminal_region_role=:shared_molecular_shell,
                    metadata=(white_lindsey_retained_count_1d=ns-2, source_mode_shape=shape)), bundles)
                coefficients[searchsortedfirst.(Ref(indices), rows), col .+ Base.axes(c, 2)] .= c
                col += size(c, 2)
            end
            col == n || throw(ArgumentError("rectangle WL shell rank mismatch"))
            C._canonicalize!(coefficients, states, bundles, 1e-14)
            C._wl_validate_coefficients(states, coefficients, overlaps, 1e-10)
            C._push_block!(wl, key, indices, states, coefficients, nextcol(wl))
        end
        @debug "Rectangle shell" outer shape n
    end
    function exterior!(box, middle)
        @timeg "rectangle exterior realization" begin
            all(!middle[j] || length(box[j]) >= ns for j in 1:3) ||
                throw(ArgumentError("rectangle exterior counts exceed source"))
            factors = ntuple(j -> middle[j] ? _nested_doside_1d(pgdg[j], box[j], ns;
                enforce_symmetric_odd=false).local_coefficients : Matrix{Float64}(I, length(box[j]), length(box[j])), 3)
            indices, states = support(box)
            c = C._canonicalize!(kron(factors...), states, bundles, 1e-14)
            C._wl_validate_coefficients(states, c, overlaps, 1e-10)
            C._push_block!(pqs, Symbol("outer_", length(pqs)+1), indices, states, c, nextcol(pqs))
            push!(wl, last(pqs))
        end
    end
    @timeg "rectangle partition and realization" CartesianShellification._h4_rectangle_geometry(
        direct!, shell!, exterior!, centers.(axes), (ax, by), isodd(ns) ? ns : ns+1)
    return (; axes, bundles, pqs=C.CartesianTerminalBasisRealization(pqs, nextcol(pqs)-1, 0.0),
        wl=C.CartesianTerminalBasisRealization(wl, nextcol(wl)-1, 0.0))
end

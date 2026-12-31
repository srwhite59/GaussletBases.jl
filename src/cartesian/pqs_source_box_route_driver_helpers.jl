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

# `core_spacing` is one number for all nuclei, or one for each.
_spacing_at_each(nuclei, core_spacing::Real) = fill(Float64(core_spacing), length(nuclei))
_spacing_at_each(nuclei, core_spacing) = length(core_spacing) == length(nuclei) ? Float64.(collect(core_spacing)) :
    throw(DimensionMismatch("core_spacing must hold one number for each nucleus"))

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
        Tuple(sqrt(Float64(charge) * spacing) for (charge, spacing) in
            zip(system_inputs.nuclear_charges, _spacing_at_each(system_inputs.nuclear_charges, core_spacing)))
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
    core_spacing,
    s_factor::Real,
)
    records = Dict{Float64,Tuple{Float64,Float64}}()
    for (center, target_spacing) in zip(center_table, _spacing_at_each(center_table, core_spacing))
        coordinate = Float64(center.location[axis_index])
        charge = Float64(center.nuclear_charge)
        charge > 0.0 || throw(ArgumentError("Cartesian parent centers require positive nuclear charges"))
        core_range = sqrt(target_spacing / charge) / Float64(s_factor)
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
        _check_coulomb_exponents(pgdg.exponents, expansion,
            "parent PGDG Coulomb exponent sequence mismatch"; check_count = true)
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

function cartesian_parent(system, spacing_inputs, parent_inputs)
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

function _shell_shapes(parent, regions, is_wl, overrides)
    ns = parent.standard_setup.n_s
    normalized = _pqs_source_box_route_driver_source_mode_overrides(overrides, parent.standard_setup.q)
    if !isempty(normalized)
        parent.system_classification === :bond_aligned_diatomic ||
            throw(ArgumentError("source_mode_overrides require a bond-aligned diatomic"))
        parent.bond_axis === :z ||
            throw(ArgumentError("source_mode_overrides require the z-axis diatomic path"))
        is_wl && throw(ArgumentError("source_mode_overrides require PQS lowering"))
    end
    orders = fill(ns, length(regions))
    for override in normalized
        matches = findall(r -> r.role === override.role && r.shell_index == override.shell_index, regions)
        if override.role === :atom_local_shell
            length(matches) == 2 || throw(ArgumentError(
                "atom-local source_mode_overrides must match a complete symmetric owner pair"))
            sort([regions[i].atom_index for i in matches]) == [1, 2] ||
                throw(ArgumentError("atom-local source_mode_overrides owner pair is incomplete"))
        else
            length(matches) == 1 || throw(ArgumentError(
                "shared-shell source_mode_overrides must match exactly one region"))
        end
        orders[matches] .= override.source_q
    end

    bundles = parent.parent_axis_bundle_object
    # A light atom next to a heavy one can have a much finer grid across the bond.
    # If a shell is over three times as long as wide, use the angle rule along z.
    function long_and_thin(box)
        width(axis, range) = let centers = _nested_axis_pgdg(bundles, axis).centers
            centers[last(range)] - centers[first(range)]
        end
        return width(:z, box[3]) > 3 * width(:x, box[1])
    end

    shapes = Vector{Union{Nothing,NTuple{3,Int}}}(nothing, length(regions))
    for (i, region) in pairs(regions)
        region.region_kind === :complete_shell || continue
        q = orders[i]
        shared = region.role === :shared_molecular_shell
        if shared || (parent.bond_axis === :z && q == ns && long_and_thin(region.outer_box))
            shape = _nested_diatomic_source_box_dimension_plan(
                (; nuclei = parent.atom_locations), bundles, region.outer_box, region.inner_box,
                _nested_resolve_complete_shell_retention(q); bond_axis = :z, nside = q,
                shared_shell_angular_resolution_scale = parent.spacing_inputs.angular_resolution_scale,
            ).source_mode_dims
            shapes[i] = shared ? shape : (q, q, shape[3])
        else
            shapes[i] = (q, q, q)
        end
    end
    return shapes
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
        coefficients = C._realize_shell(states, outer, shape, bundles, overlaps, 1e-10, 1e-14)
        append_block!(:shell, indices, states, coefficients)
    end
    function slab!(piece)
        result = C._terminal_compact_thin_slab_block(
            piece.box, piece.axis, piece.side, outer_count, bundles)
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
            (core_spacing=_default_core_spacing(1.0, ns), s_factor=1.0, reference_spacing=1.0, tail_spacing=2.8,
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
        key = Symbol(kind, "_", length(pqs)+1)
        C._append_direct!(pqs, key, indices, states, bundles, overlaps, nextcol(pqs), 1e-10)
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
        n = prod(shape) - prod(shape .- 2)
        @timeg "rectangle PQS realization" begin
            coefficients = C._realize_shell(states, outer, shape, bundles, overlaps, 1e-10, 1e-14)
            C._push_block!(pqs, key, indices, states, coefficients, nextcol(pqs))
        end
        @timeg "rectangle WL realization" begin
            strata = CartesianCPB.complete_shell_boundary_strata(CartesianCPB.cpb(outer), CartesianCPB.cpb(inner))
            coefficients = zeros(length(indices), n)
            col = 0
            for cpb in strata.all_strata
                rows, _, c = C._wl_boundary_stratum_block(cpb, shape, bundles)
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
            factors = ntuple(j -> middle[j] ? _nested_doside_1d(pgdg[j], box[j], ns).local_coefficients :
                Matrix{Float64}(I, length(box[j]), length(box[j])), 3)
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

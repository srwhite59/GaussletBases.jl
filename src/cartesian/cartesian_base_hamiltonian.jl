const _CARTESIAN_BASE_SYSTEM_KEYS = Set((:atom_symbols, :nuclear_charges, :atom_locations, :nup, :ndn))
const _CARTESIAN_BASE_BASIS_KEYS = Set((:q, :ns, :core_spacing, :padding, :keep_within, :tail_spacing, :nesting, :s_factor,
    :coulomb_accuracy, :parent_axis_family, :reference_spacing, :source_span))

struct CartesianParentResidualRegion
    region_key::Symbol
    role::Symbol
    region_kind::Symbol
    shell_index::Union{Nothing,Int}
    owner::Union{Int,Symbol}
    support_indices::Vector{Int}
    terminal_column_range::UnitRange{Int}
    basis_fingerprint::String
end

struct CartesianParentBackedHamiltonianResult
    hamiltonian::CartesianIDAHamiltonian{Float64}
    composition::CartesianFinalBasisRealization.CartesianParentBackedInjectedComposition
    external_residual::CartesianResidualGaussians.CartesianResidualGaussianBasis
    position::NamedTuple{(:x,:y,:z),NTuple{3,Matrix{Float64}}}
    x2::NamedTuple{(:x,:y,:z),NTuple{3,Matrix{Float64}}}
end
"Stop with the names of the entries of `input` that are missing or unknown."
function _cartesian_base_check_keys(input, label, required, optional = ())
    supplied = Symbol.(keys(input))
    missing_keys, unknown = setdiff(required, supplied), setdiff(supplied, required, optional)
    isempty(missing_keys) && isempty(unknown) && return
    names(keys) = join(sort!(String[string(key) for key in keys]), ", ")
    message = String[]
    isempty(missing_keys) || push!(message, "$label lacks $(names(missing_keys))")
    isempty(unknown) || push!(message, "$label has the unknown entries $(names(unknown))")
    push!(message, join(["it $verb have $(names(list))" for (verb, list) in (("must", required), ("can", optional)) if !isempty(list)], ", and "))
    throw(ArgumentError(join(message, "; ")))
end

_cartesian_base_get_positive(basis, key, default) =
    haskey(basis, key) ? _cartesian_base_positive(getproperty(basis, key), "basis.$(key)") : default

function _cartesian_base_parent_axis_family(basis)
    family = haskey(basis, :parent_axis_family) ? basis.parent_axis_family : :G10
    family === :G10 || throw(ArgumentError("only parent_axis_family=:G10 is supported"))
    return family
end

function _cartesian_base_nesting(basis)
    value = haskey(basis, :nesting) ? basis.nesting : :pqs
    (value isa Symbol || value isa AbstractString) ||
        throw(ArgumentError("basis.nesting must be :pqs or :wl"))
    nesting = Symbol(value)
    nesting in (:pqs, :wl) || throw(ArgumentError("basis.nesting must be :pqs or :wl"))
    return nesting
end

function _cartesian_base_source_span(basis)
    value = haskey(basis, :source_span) ? basis.source_span : :ordinary
    value isa Union{Symbol,AbstractString} && Symbol(value) === :ordinary ||
        throw(ArgumentError("basis.source_span can only be :ordinary, so leave it out. The other choice, :mapped_comx, is " *
            "gone, because it could not reproduce a constant. Version 0.2.1 repeats old runs."))
    return :ordinary
end

function _cartesian_base_coulomb_accuracy(basis)
    value = haskey(basis, :coulomb_accuracy) ? basis.coulomb_accuracy : :high
    (value isa Symbol || value isa AbstractString) ||
        throw(ArgumentError("basis.coulomb_accuracy must be :compact or :high"))
    policy = Symbol(value)
    policy in (:compact, :high) ||
        throw(ArgumentError("basis.coulomb_accuracy must be :compact or :high"))
    return policy
end

function _cartesian_base_resolve_coulomb_expansion(policy::Symbol)
    policy in (:compact, :high) ||
        throw(ArgumentError("Coulomb expansion policy must be :compact or :high"))
    return coulomb_gaussian_expansion(doacc = policy === :high)
end

function _cartesian_base_positive(value, label)
    x = Float64(value)
    isfinite(x) && x > 0.0 || throw(ArgumentError("$(label) must be finite and positive"))
    return x
end

function _cartesian_base_s_factor(basis)
    return haskey(basis, :s_factor) ?
        _cartesian_base_positive(basis.s_factor, "basis.s_factor") :
        1.0
end

function _cartesian_base_atom_mapping_d(basis, core_spacing)
    haskey(basis, :d) || return core_spacing
    d = _cartesian_base_positive(basis.d, "basis.d")
    d == core_spacing || throw(ArgumentError("legacy basis.d must equal basis.core_spacing"))
    return core_spacing
end

function _cartesian_base_q(value)
    value isa Integer && !(value isa Bool) ||
        throw(ArgumentError("basis.q must be a positive integer"))
    q = Int(value)
    q > 0 || throw(ArgumentError("basis.q must be positive"))
    return q
end

function _cartesian_base_ns(value)
    value isa Integer && !(value isa Bool) ||
        throw(ArgumentError("basis.ns must be a positive integer"))
    ns = Int(value)
    ns > 0 || throw(ArgumentError("basis.ns must be positive"))
    return ns
end

function _cartesian_base_size_parts(basis, nesting)
    has_ns = haskey(basis, :ns)
    has_q = haskey(basis, :q)
    has_ns || has_q || throw(ArgumentError("basis needs q or ns, the size of the shells"))
    q_rule = nesting === :pqs ? :pqs_ns_equals_q : :wl_ns_minus_2
    if has_ns
        ns = _cartesian_base_ns(basis.ns)
        nesting === :wl && ns < 3 &&
            throw(ArgumentError("basis.ns must be at least 3 for nesting=:wl"))
        q = nesting === :pqs ? ns : ns - 2
        has_q && _cartesian_base_q(basis.q) != q &&
            throw(ArgumentError("basis.q is inconsistent with basis.ns and basis.nesting"))
        return (; ns, q, q_rule, ns_source = :public_ns)
    end
    q = _cartesian_base_q(basis.q)
    ns = nesting === :pqs ? q : q + 2
    return (; ns, q, q_rule, ns_source = :legacy_q_compatibility)
end

# The spacing at each nucleus: the standard one for its charge, one number for all, or one for each.
function _cartesian_base_core_spacings(basis, charges, ns)
    given = haskey(basis, :core_spacing) ? basis.core_spacing : _default_core_spacing.(charges, ns)
    spacings = given isa Real ? fill(given, length(charges)) : collect(given)
    length(spacings) == length(charges) ||
        throw(ArgumentError("basis.core_spacing must be a number, or hold one number for each nucleus"))
    return [_cartesian_base_positive(spacing, "basis.core_spacing") for spacing in spacings]
end

# How far the lattice reaches from the middle of the system. `padding` is the distance from the nuclei. The older names count
# from the middle, and `xmax_parallel` includes half the bond. With them and two equal
# nuclei all layers left over at a side make one slab, as in the earlier releases. With the usual settings that matters only in a box that is longer in one direction.
function _cartesian_base_box(basis, locations, charges)
    names = length(locations) == 1 ? (:radius,) : (:xmax_parallel, :xmax_transverse)
    given = filter(name -> haskey(basis, name), names)
    isempty(given) || !haskey(basis, :padding) ||
        throw(ArgumentError("basis has padding and $(join(given, " and ")). Both say how large the box is, so give one of them"))
    length(given) in (0, length(names)) ||
        throw(ArgumentError("basis has only one of $(join(names, " and ")). Give both, or padding in their place"))
    empty = (; radius = nothing, xmax_parallel = nothing, xmax_transverse = nothing, outer_by_layer = false)
    isempty(given) || return merge(empty, (; outer_by_layer = !allequal(charges) || !allequal(get(basis, :core_spacing, 1))),
        NamedTuple{names}(map(name -> _cartesian_base_positive(getproperty(basis, name), "basis.$name"), names)))
    padding = _cartesian_base_get_positive(basis, :padding, 10.0)
    length(locations) == 1 && return merge(empty, (; radius = padding))
    return merge(empty, (; xmax_parallel = padding + abs(locations[2][3] - locations[1][3]) / 2, xmax_transverse = padding,
        outer_by_layer = true))
end

function _cartesian_base_location(value)
    value isa Tuple || throw(ArgumentError("nuclear center must be a fixed 3-tuple"))
    length(value) == 3 || throw(ArgumentError("nuclear center must have three coordinates"))
    location = ntuple(axis -> Float64(value[axis]) + 0.0, 3)       # -0.0 becomes 0.0
    all(isfinite, location) || throw(ArgumentError("nuclear coordinates must be finite"))
    return location
end

const _ELEMENTS = split("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd " *
    "Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U")

function _cartesian_base_system_parts(system::NamedTuple)
    _cartesian_base_check_keys(system, "system", _CARTESIAN_BASE_SYSTEM_KEYS)
    for field in (:atom_symbols, :nuclear_charges, :atom_locations)
        getproperty(system, field) isa AbstractVector ||
            throw(ArgumentError("system.$(field) must be an AbstractVector"))
    end
    symbols = String.(system.atom_symbols)
    charges = Float64.(system.nuclear_charges)
    locations = _cartesian_base_location.(system.atom_locations)
    length(symbols) == length(charges) == length(locations) ||
        throw(ArgumentError("center collection lengths must match"))
    all(isfinite, charges) && all(>(0.0), charges) ||
        throw(ArgumentError("nuclear charges must be finite and positive"))
    for (symbol, charge) in zip(symbols, charges)
        Z = findfirst(==(titlecase(symbol)), _ELEMENTS)
        isnothing(Z) || charge == Z || !isinteger(charge) ||
            throw(ArgumentError("$symbol has the nuclear charge $Z, not $charge: atom_symbols and nuclear_charges must have the same order"))
    end
    system.nup isa Integer && system.ndn isa Integer &&
        !(system.nup isa Bool) && !(system.ndn isa Bool) ||
        throw(ArgumentError("nup and ndn must be nonnegative integers"))
    nup = Int(system.nup)
    ndn = Int(system.ndn)
    nup >= 0 && ndn >= 0 ||
        throw(ArgumentError("nup and ndn must be nonnegative integers"))
    nup + ndn > 0 || throw(ArgumentError("nup + ndn must be positive"))
    return (; symbols, charges, locations, nup, ndn)
end

const _CALL_FOR_OTHER_NUCLEI = "For other nuclei on the z axis use cartesian_collinear_working_basis. " *
    "Nuclei that are not on a line are not possible yet."

function _cartesian_base_inputs(system::NamedTuple, basis::NamedTuple)
    parts = _cartesian_base_system_parts(system)
    (; symbols, charges, locations) = parts
    length(symbols) in (1, 2) ||
        throw(ArgumentError("this call takes one atom at (0, 0, 0), or two atoms on the z axis. $_CALL_FOR_OTHER_NUCLEI"))
    single = length(symbols) == 1
    _cartesian_base_check_keys(basis, "basis", (),
        union(_CARTESIAN_BASE_BASIS_KEYS, single ? (:radius, :d) : (:xmax_parallel, :xmax_transverse, :angular_resolution_scale)))
    if single
        only(locations) == (0.0, 0.0, 0.0) || throw(ArgumentError("a single atom must be at (0, 0, 0)"))
    else
        all(location -> location[1] == 0.0 && location[2] == 0.0, locations) ||
            throw(ArgumentError("two atoms must lie on the z axis, with x = y = 0"))
        locations[1][3] != locations[2][3] || throw(ArgumentError("both atoms are at the same place"))
    end
    nesting = _cartesian_base_nesting(basis)
    size_parts = _cartesian_base_size_parts(basis, nesting)
    single || nesting === :pqs || size_parts.ns >= 4 ||
        throw(ArgumentError("basis.ns must be at least 4 for z-axis diatomic nesting=:wl"))
    core_spacings = _cartesian_base_core_spacings(basis, charges, size_parts.ns)
    # One number if it is the same for all nuclei, otherwise the list.
    core_spacing = allequal(core_spacings) ? first(core_spacings) : core_spacings
    return merge(parts, (; kind = single ? :h : :h2, size_parts..., core_spacing, core_spacings,
        s_factor = _cartesian_base_s_factor(basis),
        d = single ? _cartesian_base_atom_mapping_d(basis, core_spacing) : nothing,
        _cartesian_base_box(basis, locations, charges)..., nesting,
        source_span = _cartesian_base_source_span(basis),
        coulomb_accuracy = _cartesian_base_coulomb_accuracy(basis),
        parent_axis_family = _cartesian_base_parent_axis_family(basis),
        reference_spacing = _cartesian_base_get_positive(basis, :reference_spacing, 1.0),
        tail_spacing = _cartesian_base_get_positive(basis, :tail_spacing, 10.0),
        angular_resolution_scale = _cartesian_base_get_positive(basis, :angular_resolution_scale, single ? nothing : 1.4),
        keep_within = _cartesian_base_get_positive(basis, :keep_within, nothing)))
end

function _cartesian_base_route(kind, nesting)
    route_shape = kind === :h ? (:pqs_left, :product, :pqs_right) :
        (:atom_contact_core, :shared_shell_1, :shared_shell_2)
    route_kind = kind === :h ? :one_center_fixed_q_complete_core_shell :
        :bond_aligned_diatomic_independent_pqs_source_box_core_shell
    common = (; route_kind, terms = (:overlap,),
        pair_factor_normalization = :density_normalized, supplement_policy = nothing,
        run_final_basis = false, run_h1 = false, run_h1_j = false)
    nesting === :pqs && return merge(common, (;
        route_family = :pqs_source_box, route_shape,
        product_body_rule = :centered_single_z_slab,
        pqs_retained_rule = :boundary_comx_product_mode_selection,
        product_retained_rule = :product_doside_retained_unit))
    nesting === :wl && return merge(common, (;
        route_family = :white_lindsey_low_order,
        white_lindsey_route_shape = (:standard_cartesian_units, :low_order_comx_coarsening),
        white_lindsey_mapping_rule = :standard_unit_backbone_mapping_family,
        white_lindsey_nesting_rule = :unit_box_low_order_comx_coarsening,
        white_lindsey_retained_rule = :low_order_unit_comx_retained_basis,
        white_lindsey_operator_rule = :low_order_unit_operator_blocks))
    throw(ArgumentError("basis.nesting must be :pqs or :wl"))
end

function _cartesian_base_direct_core_side(ns)
    side = isodd(ns) ? ns : ns + 1
    side > 0 || throw(ArgumentError("derived public ns must be positive"))
    return side
end

function _cartesian_base_atom_parent_axis_counts(input)
    mapping = white_lindsey_atomic_mapping(;
        Z = only(input.charges),
        d = input.core_spacing,
        tail_spacing = input.tail_spacing,
        s_factor = input.s_factor)
    count = _qwrg_mapped_odd_count_for_extent(
        mapping,
        input.radius;
        reference_spacing = input.reference_spacing)
    side = max(count, _cartesian_base_direct_core_side(input.ns))
    return (x = side, y = side, z = side)
end

function _cartesian_base_stages(input, coulomb_expansion::CoulombGaussianExpansion;
    source_mode_overrides = ())
    atom_symbols = Tuple(Symbol.(input.symbols))
    nuclear_charges = Tuple(input.charges)
    atom_locations = Tuple(input.locations)
    spacing_inputs = (;
        q = input.q, n_s = input.ns, reference_spacing = input.reference_spacing, tail_spacing = input.tail_spacing,
        q_to_core_spacing_rule = input.q_rule, core_spacing = input.core_spacing,
        s_factor = input.s_factor, angular_resolution_scale = input.angular_resolution_scale,
        xmax_parallel = input.xmax_parallel, xmax_transverse = input.xmax_transverse, outer_by_layer = input.outer_by_layer)
    parent_inputs = (;
        parent_axis_bundle_backend = :pgdg_localized_experimental, parent_axis_family = input.parent_axis_family,
        coulomb_expansion,
        parent_mapping_tail_spacing = input.tail_spacing,
        parent_mapping_rule = input.kind === :h ? :white_lindsey_atomic_mapping : :identity_mapping,
        parent_mapping_Z = input.kind === :h ? only(input.charges) : nothing,
        parent_mapping_d = input.kind === :h ? input.core_spacing : nothing,
        parent_mapping_s_factor = input.kind === :h ? input.s_factor : nothing)
    if input.kind === :h
        system_inputs = (; atom_symbols, nuclear_charges, atom_locations,
            nup = input.nup, ndn = input.ndn, bond_axis = nothing, bond_length = nothing,
            radius = input.radius,
            parent_axis_counts = _cartesian_base_atom_parent_axis_counts(input),
            map_backend = :pgdg_localized_experimental)
    else
        z = (input.locations[1][3], input.locations[2][3])
        system_inputs = (; atom_symbols, nuclear_charges, atom_locations,
            nup = input.nup, ndn = input.ndn, bond_axis = :z, bond_length = abs(z[2] - z[1]),
            radius = max(input.xmax_parallel, input.xmax_transverse),
            parent_axis_counts = nothing, map_backend = :pgdg_localized_experimental)
    end
    system = cartesian_system(system_inputs)
    recipe = cartesian_recipe(_cartesian_base_route(input.kind, input.nesting))
    parent = cartesian_parent(system, spacing_inputs, parent_inputs, recipe)
    shells = cartesian_shells(parent, spacing_inputs, recipe)
    units = cartesian_units(parent, shells, recipe; source_mode_overrides)
    transforms = cartesian_transforms(units, recipe)
    return parent, transforms
end

function _cartesian_record_source_mode_facts(record, contract)
    support = record.support_record
    if record.transform_kind === :direct_identity_transform_contract
        dims = Tuple(Int.(length.(support.outer_box)))::NTuple{3,Int}
        return (; dims, modes = nothing,
            ordering = :x_major_y_major_z_fast, lowdin = false,
            construction_kind = support.lowering_contract_kind,
            axis_intervals = support.outer_box, seed_modes = nothing)
    elseif record.transform_kind === :pqs_source_modes_boundary_selection_shell_realization_contract
        isnothing(contract) && return nothing
        raw_plan = get(contract.metadata, :raw_product_source_plan, nothing)
        dims = isnothing(raw_plan) ?
            Tuple(Int.(support.source_mode_shape))::NTuple{3,Int} :
            raw_plan.source_mode_dims
        ordering = isnothing(raw_plan) ? :x_major_y_major_z_fast :
            raw_plan.source_mode_ordering
        modes = isnothing(raw_plan) ? nothing : raw_plan.source_mode_indices
        retained_rule = get(contract.metadata, :raw_product_source_retained_rule, nothing)
        seed_modes = isnothing(retained_rule) ? nothing : retained_rule.retained_mode_indices
        return (; dims, modes, ordering, lowdin = true,
            construction_kind = :pqs_boundary_comx_source_box,
            axis_intervals = support.outer_box, seed_modes)
    end
    return nothing
end

function _cartesian_append_source_modes!(mode_shells, mode_indices, mode_units, mode_labels,
    local_axes, mode_lowdin, id, unit_key, source_label, facts)
    function append_mode(mode_index, mode)
        push!(mode_shells, id); push!(mode_indices, mode_index); push!(mode_units, unit_key)
        push!(mode_labels, string(source_label, ":", mode[1], "_", mode[2], "_", mode[3]))
        push!(local_axes, mode); push!(mode_lowdin, facts.lowdin)
    end
    if isnothing(facts.modes)
        mode_index = 0
        for ix in 1:facts.dims[1], iy in 1:facts.dims[2], iz in 1:facts.dims[3]
            mode_index += 1
            append_mode(mode_index, (ix, iy, iz))
        end
    else
        for (mode_index, mode) in pairs(facts.modes)
            append_mode(mode_index, mode)
        end
    end
    return nothing
end

function _cartesian_append_seed_relations!(rel_cols, rel_shells, rel_labels, rel_axes,
    block, id, source_label, facts)
    isnothing(facts.seed_modes) && return nothing
    length(facts.seed_modes) == length(block.column_range) ||
        throw(DimensionMismatch("retained seed mode count does not match terminal columns"))
    for (local_col, col) in enumerate(block.column_range)
        mode = facts.seed_modes[local_col]
        push!(rel_cols, col); push!(rel_shells, id)
        push!(rel_labels, string(source_label, ":", mode[1], "_", mode[2], "_", mode[3]))
        push!(rel_axes, mode)
    end
    return nothing
end

function _cartesian_source_mode_provenance(transforms)
    low = get(transforms, :low_order_transforms, nothing)
    basis = get(transforms, :terminal_basis_realization, nothing)
    (isnothing(low) || isnothing(basis)) && return nothing
    plan = low.terminal_retained_rule_plan
    plan.status === :available_terminal_retained_rule_plan || return nothing
    contract_plan = low.retained_unit_transform_contract_plan
    contracts = Dict(contract.unit_key => contract for contract in contract_plan.contracts)
    blocks = Dict(block.unit_key => block for block in basis.blocks)
    shell_id = Int[]; unit_labels = Symbol[]; unit_kinds = Symbol[]
    starts = Int[]; stops = Int[]; labels = Symbol[]; kinds = Symbol[]
    axis_starts = Vector{NTuple{3,Int}}(); axis_stops = Vector{NTuple{3,Int}}()
    dims_rows = Vector{NTuple{3,Int}}(); mode_counts = Int[]; orderings = Symbol[]
    lowdin = Bool[]; shell_by_unit = Dict{Symbol,Tuple{Int,Symbol}}()
    mode_shells = Int[]; mode_indices = Int[]; mode_units = Symbol[]
    mode_labels = String[]; local_axes = Vector{NTuple{3,Int}}(); mode_lowdin = Bool[]
    rel_cols = Int[]; rel_shells = Int[]; rel_labels = String[]
    rel_axes = Vector{NTuple{3,Int}}()
    for record in plan.records
        block = get(blocks, record.support_record.unit_key, nothing)
        isnothing(block) && continue
        contract = get(contracts, record.transform_contract_unit_key, nothing)
        facts = _cartesian_record_source_mode_facts(record, contract)
        isnothing(facts) && continue
        id = length(shell_id) + 1
        source_label = Symbol(string(record.support_record.unit_key), "_source_shell")
        push!(shell_id, id); push!(unit_labels, record.support_record.unit_key)
        push!(unit_kinds, record.lowering_contract_kind)
        push!(starts, first(block.column_range)); push!(stops, last(block.column_range))
        push!(labels, source_label); push!(kinds, facts.construction_kind)
        push!(axis_starts, ntuple(axis -> first(facts.axis_intervals[axis]), 3))
        push!(axis_stops, ntuple(axis -> last(facts.axis_intervals[axis]), 3))
        push!(dims_rows, facts.dims)
        push!(mode_counts, isnothing(facts.modes) ? prod(facts.dims) : length(facts.modes))
        push!(orderings, facts.ordering); push!(lowdin, facts.lowdin)
        shell_by_unit[record.support_record.unit_key] = (id, source_label)
        _cartesian_append_source_modes!(mode_shells, mode_indices, mode_units, mode_labels,
            local_axes, mode_lowdin, id, record.support_record.unit_key, source_label, facts)
        _cartesian_append_seed_relations!(
            rel_cols, rel_shells, rel_labels, rel_axes, block, id, source_label, facts)
    end
    isempty(shell_id) && return nothing
    n_shells = length(shell_id); n_modes = length(mode_shells)
    shell_matrix(rows) = [rows[row][axis] for row in eachindex(rows), axis in 1:3]
    n_relations = length(rel_cols)
    return (;
        shell_by_unit,
        source_shells = (;
            status = :native_terminal_source_shells, schema_version = 1,
            row_count = n_shells, source_shell_id = shell_id,
            unit_label = unit_labels, unit_kind = unit_kinds,
            final_basis_start = starts, final_basis_stop = stops,
            source_shell_label = labels, construction_kind = kinds,
            axis_start = shell_matrix(axis_starts), axis_stop = shell_matrix(axis_stops),
            contracted_dims = shell_matrix(dims_rows), source_mode_count = mode_counts,
            source_mode_ordering = orderings, center_definition = fill(:unavailable, n_shells),
            center_status = fill(:unavailable, n_shells), lowdin_correction_applied = lowdin,
            shell_label_status = fill(:native, n_shells),
            ray_label_status = fill(:unavailable, n_shells),
            radial_order_status = fill(:unavailable, n_shells),
            inferred_from_centers = falses(n_shells), inferred_from_nearest_grid = falses(n_shells),
            inferred_from_support_order = falses(n_shells), inferred_from_support_indices = falses(n_shells),
            inferred_from_raw_to_final_support = falses(n_shells)),
        source_modes = (;
            status = :native_terminal_source_modes, schema_version = 1,
            row_count = n_modes, source_shell_id = mode_shells, mode_index = mode_indices,
            unit_label = mode_units, native_source_id_label = mode_labels,
            local_axis_x = [axis[1] for axis in local_axes],
            local_axis_y = [axis[2] for axis in local_axes],
            local_axis_z = [axis[3] for axis in local_axes],
            center_x = fill(NaN, n_modes), center_y = fill(NaN, n_modes),
            center_z = fill(NaN, n_modes), center_definition = fill(:unavailable, n_modes),
            center_status = fill(:unavailable, n_modes), lowdin_correction_applied = mode_lowdin,
            source_mode_status = fill(:native, n_modes), shell_label_status = fill(:native, n_modes),
            ray_label_status = fill(:unavailable, n_modes),
            radial_order_status = fill(:unavailable, n_modes),
            inferred_from_centers = falses(n_modes), inferred_from_nearest_grid = falses(n_modes),
            inferred_from_support_order = falses(n_modes), inferred_from_support_indices = falses(n_modes),
            inferred_from_raw_to_final_support = falses(n_modes)),
        final_basis_source_relations = (;
            final_basis_col = rel_cols, relation_index = ones(Int, n_relations),
            relation_kind = fill(:boundary_mode, n_relations),
            source_shell_id = rel_shells, source_mode_label = rel_labels,
            local_axis_x = [axis[1] for axis in rel_axes],
            local_axis_y = [axis[2] for axis in rel_axes],
            local_axis_z = [axis[3] for axis in rel_axes],
            relation_status = fill(:native_retained_boundary_seed, n_relations),
            shell_label_status = fill(:native, n_relations),
            ray_label_status = fill(:unavailable, n_relations),
            radial_order_status = fill(:unavailable, n_relations),
            coefficient_status = fill(:not_serialized, n_relations),
            weight_status = fill(:not_serialized, n_relations),
            span_status = fill(:unavailable, n_relations),
            inferred_from_centers = falses(n_relations),
            inferred_from_nearest_grid = falses(n_relations),
            inferred_from_support_order = falses(n_relations),
            inferred_from_support_indices = falses(n_relations),
            inferred_from_raw_to_final_support = falses(n_relations)))
end

function _cartesian_inventory_axis_edge(values, index, side)
    n = length(values)
    n == 1 && return Float64(only(values))
    spacing = index == 1 ? abs(values[2] - values[1]) :
        index == n ? abs(values[n] - values[n - 1]) :
        (abs(values[index] - values[index - 1]) +
            abs(values[index + 1] - values[index])) / 2
    return Float64(values[index] + (side === :low ? -spacing / 2 : spacing / 2))
end

function _cartesian_inventory_geometry(block, centers)
    box = ntuple(axis -> begin
        vals = (state[axis] for state in block.support_states)
        minimum(vals):maximum(state[axis] for state in block.support_states)
    end, 3)
    axis_values = (centers.x, centers.y, centers.z)
    physical = ntuple(axis -> (
        _cartesian_inventory_axis_edge(axis_values[axis], first(box[axis]), :low),
        _cartesian_inventory_axis_edge(axis_values[axis], last(box[axis]), :high),
    ), 3)
    return (; index_ranges = (; x = box[1], y = box[2], z = box[3]),
        physical_ranges = (; x = physical[1], y = physical[2], z = physical[3]))
end

function _cartesian_terminal_inventory_rows(transforms, bundles)
    low = get(transforms, :low_order_transforms, nothing)
    basis = get(transforms, :terminal_basis_realization, nothing)
    (isnothing(low) || isnothing(basis)) && return NamedTuple[]
    contract_plan = low.retained_unit_transform_contract_plan
    isnothing(contract_plan) && return NamedTuple[]
    units = CartesianRetainedUnits.units(contract_plan.retained_unit_plan)
    contracts = Dict(contract.unit_key => contract for contract in
        CartesianRetainedUnitTransformContracts.transform_contracts(contract_plan))
    blocks = Dict(block.unit_key => block for block in basis.blocks)
    block_key_by_retained = Dict{Symbol,Symbol}()
    plan = low.terminal_retained_rule_plan
    if !isnothing(plan) && hasproperty(plan, :records)
        for record in plan.records
            isnothing(record.retained_unit_key) && continue
            block_key_by_retained[record.retained_unit_key] = record.support_record.unit_key
        end
    end
    rows = NamedTuple[]
    key_index = Dict{Tuple,Int}()
    centers = _cartesian_manifest_axis_centers(bundles)
    for unit in units
        contract = get(contracts, unit.unit_key, nothing)
        block = get(blocks, transforms.route_family === :white_lindsey_low_order ? unit.unit_key :
            get(block_key_by_retained, unit.unit_key, unit.unit_key), nothing)
        (isnothing(contract) || isnothing(block)) && continue
        meta = contract.metadata
        geometry = _cartesian_inventory_geometry(block, centers)
        shell_index = get(meta, :terminal_region_shell_index, :unavailable)
        key = (
            unit.terminal_region_key, unit.terminal_region_kind, unit.lowering_kind,
            unit.unit_kind, contract.transform_path,
            isnothing(block.coefficients) ? :identity : :compact_product,
            shell_index, geometry.index_ranges, geometry.physical_ranges,
            get(meta, :slab_normal_axis, :unavailable),
            get(meta, :slab_side, :unavailable),
            Int(get(meta, :slab_thickness, 0)),
            Int(get(meta, :slab_stack_index, 0)),
            Int(get(meta, :slab_stack_count, 0)),
        )
        support_rows = length(block.support_indices)
        final_cols = length(block.column_range)
        if haskey(key_index, key)
            old = rows[key_index[key]]
            rows[key_index[key]] = merge(old, (;
                support_rows = old.support_rows + support_rows,
                final_cols = old.final_cols + final_cols,
                compression_ratio = (old.support_rows + support_rows) /
                    (old.final_cols + final_cols),
            ))
        else
            key_index[key] = length(rows) + 1
            push!(rows, (;
                region_key = key[1], region_kind = key[2], lowering_kind = key[3],
                retained_unit_kind = key[4], realization_kind = key[5],
                realization_class = key[6], shell_index = key[7],
                index_ranges = key[8], physical_ranges = key[9], support_rows, final_cols,
                compression_ratio = support_rows / final_cols,
                slab_axis = key[10], slab_side = key[11], slab_thickness = key[12],
                slab_stack_index = key[13], slab_stack_count = key[14],
            ))
        end
    end
    return rows
end

_cartesian_range_shape(box) = isnothing(box) ? nothing : Tuple(length.(box))
_cartesian_axis_spacing(values, index) = length(values) == 1 ? NaN : index == 1 ? abs(values[2] - values[1]) : index == length(values) ? abs(values[end] - values[end - 1]) : (abs(values[index] - values[index - 1]) + abs(values[index + 1] - values[index])) / 2
function _cartesian_median(values); isempty(values) && return NaN; sorted = sort!(collect(Float64.(values))); n = length(sorted); return isodd(n) ? sorted[(n + 1) ÷ 2] : (sorted[n ÷ 2] + sorted[n ÷ 2 + 1]) / 2; end
function _cartesian_axis_weight_stats(weights; threshold = 1.0e-14)
    values = Float64.(weights)
    negative_count = count(<(-threshold), values)
    near_zero_count = count(w -> abs(w) <= threshold, values)
    return (; count = length(values), sum = sum(values), min = minimum(values),
        max = maximum(values), abs_sum = sum(abs, values), negative_count,
        near_zero_count, threshold,
        warning = any(!isfinite, values) || negative_count > 0 || near_zero_count > 0)
end
function _cartesian_axis_due_diligence(parent, axis::Symbol, locations)
    pgdg = _nested_axis_pgdg(parent.parent_axis_bundle_object, axis); centers = Float64.(pgdg.centers)
    spacings = abs.(diff(centers)); axis_index = axis === :x ? 1 : axis === :y ? 2 : 3
    preview_count = min(length(centers), 8)
    nuclei = [begin
        coord = location[axis_index]
        _, index = findmin(abs.(centers .- coord))
        (; coordinate = coord, nearest_index = index, nearest_center = centers[index],
            snap_error = centers[index] - coord,
            nearest_spacing = _cartesian_axis_spacing(centers, index))
    end for location in locations]
    return (;
        axis, count = length(centers), centers, physical_min = centers[1],
        physical_max = centers[end], physical_length = centers[end] - centers[1],
        center_preview = centers[1:preview_count],
        center_table_truncated = preview_count < length(centers),
        spacing_min = isempty(spacings) ? NaN : minimum(spacings),
        spacing_median = _cartesian_median(spacings),
        spacing_max = isempty(spacings) ? NaN : maximum(spacings),
        nuclei, weight_stats = _cartesian_axis_weight_stats(pgdg.weights))
end
function _cartesian_expected_source_shape(row, source_shape)
    row.region_kind === :complete_shell || return nothing
    isnothing(source_shape) && return nothing
    axis = get(row, :bond_axis, :z)
    axis_index = axis === :x ? 1 : axis === :y ? 2 : 3
    lengths = (row.physical_x_length, row.physical_y_length, row.physical_z_length)
    other = Tuple(i for i in 1:3 if i != axis_index); transverse = (lengths[other[1]] + lengths[other[2]]) / 2
    transverse > 0 || return nothing
    dims = collect(Int.(source_shape))
    transverse_source = (dims[other[1]] + dims[other[2]]) / 2
    dims[axis_index] = max(dims[axis_index], round(Int, transverse_source * lengths[axis_index] / transverse))
    return Tuple(dims)
end
_cartesian_source_mode_count(shape) = isnothing(shape) ? 0 : prod(Int.(shape))
_cartesian_owner_class(role, kind) = kind === :direct_atom_contact_core ? :atom_contact_core : kind === :complete_shell ? :shared_molecular : kind === :angular_z_extension_slab ? :shared_angular_z_extension_slab : role
function _cartesian_due_warning_flags(predicates)
    active = Symbol[]
    for key in keys(predicates); getproperty(predicates, key) && push!(active, key); end
    return isempty(active) ? (:none,) : Tuple(active)
end
_cartesian_due_warning_summary(flags) = flags == (:none,) ? "none" : join(String.(flags), ",")
function _cartesian_terminal_due_rows(transforms, bundles)
    low = get(transforms, :low_order_transforms, nothing)
    basis = get(transforms, :terminal_basis_realization, nothing)
    is_wl = transforms.route_family === :white_lindsey_low_order
    missing = isnothing(low) || isnothing(basis) || isnothing(low.terminal_retained_rule_plan) ||
        (is_wl && isnothing(low.retained_unit_transform_contract_plan))
    is_wl && missing && throw(ArgumentError("White-Lindsey due diligence is missing required route objects"))
    missing && return NamedTuple[]
    inventory_rows = _cartesian_terminal_inventory_rows(transforms, bundles)
    inventory = Dict(row.region_key => row for row in inventory_rows)
    blocks = Dict(block.unit_key => block for block in basis.blocks)
    wl_units = is_wl ? CartesianRetainedUnits.units(low.retained_unit_transform_contract_plan.retained_unit_plan) : nothing
    isnothing(wl_units) || length(wl_units) == length(inventory_rows) ||
        throw(ArgumentError("White-Lindsey due-diligence inventory does not match retained units"))
    rows = NamedTuple[]
    records = isnothing(wl_units) ? low.terminal_retained_rule_plan.records : wl_units
    for (order_index, record) in pairs(records)
        support = is_wl ? nothing : record.support_record
        invrow = is_wl ? inventory_rows[order_index] :
            get(inventory, support.terminal_region_key, nothing)
        is_wl && invrow.region_key !== record.terminal_region_key &&
            throw(ArgumentError("White-Lindsey due-diligence inventory order mismatch"))
        block_key = is_wl ? record.unit_key : support.unit_key
        block = get(blocks, block_key, nothing)
        if isnothing(invrow) || isnothing(block)
            is_wl && throw(ArgumentError("White-Lindsey due diligence is missing a native terminal row"))
            continue
        end
        box = invrow.index_ranges
        terminal_order, retained_count, realization_status = is_wl ?
            (record.unit_index, invrow.final_cols, record.realization_rule) :
            (record.order_index, record.retained_count, record.realization_status)
        role, outer_box, inner_box = is_wl ?
            (record.terminal_region_role, (box.x, box.y, box.z), nothing) :
            (support.terminal_region_role, support.outer_box, support.inner_exclusion_box)
        wl_shell = is_wl && role === :shared_molecular_shell &&
            invrow.region_kind === :complete_shell
        source_mode_shape = if wl_shell
            shell_rows = filter(row -> row.region_key === invrow.region_key, inventory_rows)
            inner = ntuple(axis -> begin
                counts = unique(row.final_cols for row in shell_rows
                    if count(range -> length(range) > 1, row.index_ranges) == 1 &&
                        length(row.index_ranges[axis]) > 1)
                length(counts) == 1 ||
                    throw(ArgumentError("White-Lindsey shell edge counts are inconsistent"))
                only(counts)
            end, 3)
            shape = ntuple(axis -> inner[axis] + 2, 3)
            sum(row.final_cols for row in shell_rows) == prod(shape) - prod(inner) ||
                throw(ArgumentError("White-Lindsey shell columns do not match the common outer shape"))
            shape
        else
            is_wl ? nothing : support.source_mode_shape
        end
        retained_rule = is_wl ? record.retained_rule : support.retained_rule
        bond_axis = is_wl ?
            (invrow.slab_axis === :unavailable ? nothing : invrow.slab_axis) :
            support.bond_axis
        physical = invrow.physical_ranges; lengths = (physical.x[2] - physical.x[1],
            physical.y[2] - physical.y[1], physical.z[2] - physical.z[1])
        row0 = merge(invrow, (;
            terminal_order, role,
            owner_contact_shared = _cartesian_owner_class(role, invrow.region_kind),
            outer_box, outer_shape = _cartesian_range_shape(outer_box),
            inner_box, inner_shape = _cartesian_range_shape(inner_box),
            physical_x_length = Float64(lengths[1]), physical_y_length = Float64(lengths[2]),
            physical_z_length = Float64(lengths[3]),
            bond_axis_transverse_aspect = lengths[3] / max((lengths[1] + lengths[2]) / 2, eps(Float64)),
            max_physical_aspect = maximum(lengths) / max(minimum(lengths), eps(Float64)),
            source_mode_shape,
            source_mode_count = _cartesian_source_mode_count(source_mode_shape),
            retained_count, final_column_range = block.column_range,
            retained_rule, realization_status, bond_axis,
        ))
        expected = wl_shell ? source_mode_shape :
            _cartesian_expected_source_shape(row0, source_mode_shape)
        expected_retained = isnothing(expected) ? 0 :
            prod(Int.(expected)) - prod(max(dim - 2, 0) for dim in Int.(expected))
        warning_predicates = (;
            rectangular_physical_shell_cubic_source_modes =
                !wl_shell && invrow.region_kind === :complete_shell && !isnothing(source_mode_shape) && length(unique(source_mode_shape)) == 1 && row0.max_physical_aspect >= 1.25,
            expected_source_shape_larger_than_actual =
                !isnothing(expected) && _cartesian_source_mode_count(expected) > row0.source_mode_count,
            retained_count_below_aspect_balanced_scale =
                !wl_shell && expected_retained > 0 && retained_count < expected_retained,
            missing_shell_index = (invrow.region_kind === :complete_shell || occursin("slab", String(invrow.region_kind))) &&
                !(invrow.shell_index isa Integer && invrow.shell_index > 0),
            missing_physical_bounds = any(!isfinite, lengths),
            missing_source_mode_shape =
                invrow.region_kind === :complete_shell && isnothing(source_mode_shape),
            slab_without_native_metadata =
                occursin("slab", String(invrow.region_kind)) &&
                (invrow.slab_axis === :unavailable || invrow.slab_side === :unavailable ||
                    invrow.slab_thickness <= 0 || invrow.slab_stack_index <= 0 ||
                    invrow.slab_stack_index > invrow.slab_stack_count),
            unavailable_expected_shape = invrow.region_kind === :complete_shell && isnothing(expected))
        is_wl && any((warning_predicates.missing_shell_index, warning_predicates.missing_physical_bounds,
            warning_predicates.slab_without_native_metadata)) &&
            throw(ArgumentError("White-Lindsey due diligence is missing structural row facts"))
        warning_flags = _cartesian_due_warning_flags(warning_predicates)
        push!(rows, merge(row0, (;
            expected_aspect_balanced_source_mode_shape = expected,
            expected_aspect_retained_count = expected_retained,
            warning_flags,
            warning_summary = _cartesian_due_warning_summary(warning_flags))))
    end
    is_wl && collect(Iterators.flatten(row.final_column_range for row in rows)) !=
        collect(1:basis.final_dimension) &&
        throw(ArgumentError("White-Lindsey due-diligence rows do not partition final columns"))
    return rows
end
function _cartesian_due_dimensions(parent, basis, rows)
    parent_grid_size = prod(_cartesian_base_axis_counts_tuple(parent.axis_counts))
    sumkind(f) = sum(row -> f(row) ? row.final_cols : 0, rows; init = 0)
    direct = sumkind(row -> row.region_kind in (:direct_core, :direct_atom_contact_core)); complete = sumkind(row -> row.region_kind === :complete_shell)
    slab = sumkind(row -> occursin("slab", String(row.region_kind))); compact = sumkind(row -> row.realization_class === :compact_product)
    identity = sumkind(row -> row.realization_class === :identity)
    return (; parent_grid_size, direct_core_columns = direct, complete_shell_columns = complete,
        slab_columns = slab, compact_product_columns = compact, identity_columns = identity, base_final_dimension = basis.final_dimension,
        residual_dimension = :unavailable, augmented_dimension = :unavailable,
        large_identity_sector = identity > basis.final_dimension ÷ 2)
end
function _cartesian_terminal_due_diligence_report(input, parent, transforms)
    basis = transforms.terminal_basis_realization
    axes = Tuple(_cartesian_axis_due_diligence(parent, axis, input.locations) for axis in (:x, :y, :z))
    bounds = (; x = (axes[1].physical_min, axes[1].physical_max), y = (axes[2].physical_min, axes[2].physical_max), z = (axes[3].physical_min, axes[3].physical_max))
    rows = _cartesian_terminal_due_rows(transforms, parent.parent_axis_bundle_object)
    dimensions = _cartesian_due_dimensions(parent, basis, rows)
    geometry = (; kind = input.kind, nesting = input.nesting, source_span = input.source_span,
        atom_symbols = input.symbols, nuclear_charges = input.charges, nup = input.nup,
        ndn = input.ndn, atom_locations = input.locations, bond_axis = input.kind === :h2 ? :z : nothing,
        bond_length = input.kind === :h2 ? abs(input.locations[2][3] - input.locations[1][3]) : nothing,
        radius = input.radius, xmax_parallel = input.xmax_parallel, xmax_transverse = input.xmax_transverse, core_spacing = input.core_spacing,
        reference_spacing = input.reference_spacing, tail_spacing = input.tail_spacing,
        q = input.q, ns = input.ns, parent_axis_counts = _cartesian_base_axis_counts_tuple(parent.axis_counts),
        parent_physical_bounds = bounds)
    return (; geometry, parent_axes = axes, dimensions, terminal_rows = rows,
        warnings = (;
            axis_center_table_truncated = any(axis -> axis.center_table_truncated, axes),
            gausslet_weight_anomaly = any(axis -> axis.weight_stats.warning, axes),
            padding_or_radius_not_reflected_in_box = input.kind === :h ? minimum((max(abs(bounds.x[1]), abs(bounds.x[2])), max(abs(bounds.y[1]), abs(bounds.y[2])), max(abs(bounds.z[1]), abs(bounds.z[2])))) + 1.0e-12 < input.radius : minimum((max(abs(bounds.x[1]), abs(bounds.x[2])), max(abs(bounds.y[1]), abs(bounds.y[2])))) + 1.0e-12 < input.xmax_transverse || (bounds.z[2] - bounds.z[1]) / 2 + 1.0e-12 < input.xmax_parallel,
            large_identity_sector = dimensions.large_identity_sector))
end

_cartesian_base_atom_location_matrix(input) =
    [input.locations[row][axis] for row in eachindex(input.locations), axis in 1:3]

_cartesian_base_axis_counts_tuple(axis_counts) =
    (Int(axis_counts.x), Int(axis_counts.y), Int(axis_counts.z))

function _cartesian_base_mapping_s_standard(input)
    values = sqrt.(input.charges .* input.core_spacings)
    return input.kind === :h ? only(values) : values
end

function _cartesian_base_mapping_s_effective(input)
    standard = _cartesian_base_mapping_s_standard(input)
    return input.kind === :h ?
        input.s_factor * Float64(standard) :
        Float64[input.s_factor * value for value in standard]
end

function _cartesian_write_sidecar_values!(file, group, values)
    for key in keys(values); file["$(group)/$(key)"] = getproperty(values, key); end
end

function _cartesian_manifest_label_table(n)
    return (;
        final_basis_col = collect(1:n), sector = fill(:base, n),
        unit_label = fill(:unavailable, n), unit_kind = fill(:unavailable, n),
        source_region_label = fill(:unavailable, n), source_region_label_status = fill(:unavailable, n),
        source_box_label = fill(:unavailable, n), source_box_label_status = fill(:unavailable, n),
        owner_nucleus_index = zeros(Int, n), owner_label_status = fill(:unavailable, n),
        shell_label_status = fill(:unavailable, n), shell_index = zeros(Int, n),
        ray_label_status = fill(:unavailable, n), ray_id = zeros(Int, n),
        ray_family_label = fill(:unavailable, n), radial_order_status = fill(:unavailable, n),
        radial_order = zeros(Int, n),
        center_x = zeros(Float64, n), center_y = zeros(Float64, n), center_z = zeros(Float64, n),
        center_definition = fill(:unavailable, n), center_status = fill(:unavailable, n),
        lowdin_correction_applied = falses(n), supplement_label = fill("unavailable", n),
        angular_power_x = fill(-1, n), angular_power_y = fill(-1, n), angular_power_z = fill(-1, n),
        inferred_from_centers = falses(n), inferred_from_nearest_grid = falses(n),
        inferred_from_support_order = falses(n), inferred_from_support_indices = falses(n),
        inferred_from_raw_to_final_support = falses(n),
    )
end

_cartesian_manifest_axis_centers(bundles) =
    (; x = Float64.(_nested_axis_pgdg(bundles, :x).centers),
        y = Float64.(_nested_axis_pgdg(bundles, :y).centers),
        z = Float64.(_nested_axis_pgdg(bundles, :z).centers))

_cartesian_manifest_state_center(centers, state) =
    (centers.x[state[1]], centers.y[state[2]], centers.z[state[3]])

function _cartesian_manifest_block_center(centers, block, local_col)
    isnothing(block.coefficients) &&
        return _cartesian_manifest_state_center(centers, block.support_states[local_col])
    total = cx = cy = cz = 0.0
    for (row, state) in pairs(block.support_states)
        x, y, z = _cartesian_manifest_state_center(centers, state)
        weight = abs2(block.coefficients[row, local_col])
        total += weight
        cx += weight * x
        cy += weight * y
        cz += weight * z
    end
    total > 0.0 || return _cartesian_manifest_state_center(centers, first(block.support_states))
    return (cx / total, cy / total, cz / total)
end

function _cartesian_manifest_fill_base_labels!(labels, base)
    basis = base.terminal_basis
    bundles = base.parent.parent_axis_bundle_object
    centers = _cartesian_manifest_axis_centers(bundles)
    source_mode_provenance =
        hasproperty(base, :source_mode_provenance) ? base.source_mode_provenance : nothing
    shell_by_unit = isnothing(source_mode_provenance) ?
        Dict{Symbol,Tuple{Int,Symbol}}() : source_mode_provenance.shell_by_unit
    for block in basis.blocks, (local_col, col) in enumerate(block.column_range)
        direct = isnothing(block.coefficients)
        x, y, z = _cartesian_manifest_block_center(centers, block, local_col)
        labels.unit_label[col] = block.unit_key
        labels.unit_kind[col] = direct ? :direct_parent_support : :lowdin_support_mixture
        labels.source_region_label[col], labels.source_region_label_status[col] = block.unit_key, :available
        labels.center_x[col], labels.center_y[col], labels.center_z[col] = x, y, z
        labels.center_definition[col] =
            direct ? :parent_support_row_center : :coefficient_abs2_support_centroid
        labels.center_status[col], labels.lowdin_correction_applied[col] =
            direct ? :available : :representative, !direct
        if base.input.kind === :h
            labels.owner_nucleus_index[col], labels.owner_label_status[col] = 1, :available
        end
        shell = get(shell_by_unit, block.unit_key, nothing)
        if !isnothing(shell)
            labels.source_box_label[col], labels.source_box_label_status[col] =
                shell[2], :available
            labels.shell_index[col], labels.shell_label_status[col] =
                shell[1], :native
        end
    end
    return labels
end

function _cartesian_manifest_fill_residual_labels!(labels, residual, augmented_products)
    offset = residual.base_dimension
    position = augmented_products.position
    for row in 1:residual.residual_dimension
        col = offset + row
        owner = residual.residual_source_owner_indices[row]
        labels.sector[col], labels.unit_label[col] = :residual, :residual_gaussian
        labels.unit_kind[col] = :owner_local_residual_gaussian
        labels.source_region_label[col], labels.source_region_label_status[col] =
            Symbol("owner_", string(owner)), :available
        labels.owner_nucleus_index[col], labels.owner_label_status[col] = owner, :available
        labels.center_x[col] = position.x[col, col]
        labels.center_y[col] = position.y[col, col]
        labels.center_z[col] = position.z[col, col]
        labels.center_definition[col], labels.center_status[col] =
            :exact_position_expectation, :representative
        labels.lowdin_correction_applied[col], labels.supplement_label[col] =
            true, residual.residual_labels[row]
    end
    return labels
end

function _cartesian_manifest_final_basis_labels(base; residual = nothing, augmented_products = nothing)
    base_dimension = base.terminal_basis.final_dimension
    residual_dimension = isnothing(residual) ? 0 : residual.residual_dimension
    labels = _cartesian_manifest_label_table(base_dimension + residual_dimension)
    _cartesian_manifest_fill_base_labels!(labels, base)
    isnothing(residual) ||
        _cartesian_manifest_fill_residual_labels!(labels, residual, augmented_products)
    return labels
end

function _cartesian_recipe_provenance(input, parent, base_dimension;
    residual_dimension = 0, supplement_input = nothing, producer, route)
    return (;
        provenance_version = 1, producer, nesting = input.nesting, route,
        ns = input.ns, q = input.q, q_rule = input.q_rule, ns_source = input.ns_source,
        core_spacing = input.core_spacing,
        padding = input.kind === :h ? input.radius : input.xmax_transverse,
        s_factor = input.s_factor,
        mapping_s_factor = input.s_factor,
        mapping_s_standard = _cartesian_base_mapping_s_standard(input),
        mapping_s_effective = _cartesian_base_mapping_s_effective(input),
        reference_spacing = input.reference_spacing, tail_spacing = input.tail_spacing,
        angular_resolution_scale = input.angular_resolution_scale,
        parent_axis_family = input.parent_axis_family,
        radius = input.radius, xmax_parallel = input.xmax_parallel,
        xmax_transverse = input.xmax_transverse, outer_by_layer = input.outer_by_layer,
        extent_source = input.kind === :h ? :one_center_radius : :z_axis_diatomic_padding_extents,
        parent_axis_counts = _cartesian_base_axis_counts_tuple(parent.axis_counts),
        atom_symbols = copy(input.symbols), nuclear_charges = copy(input.charges),
        atom_locations = _cartesian_base_atom_location_matrix(input), nup = input.nup, ndn = input.ndn,
        basisname = isnothing(supplement_input) ? nothing : join(unique(supplement_input.basis_by_center), ", "),
        basis_by_center = isnothing(supplement_input) ? nothing : supplement_input.basis_by_center,
        basisfile = isnothing(supplement_input) ? nothing : supplement_input.basisfile,
        lmax = isnothing(supplement_input) ? nothing : supplement_input.lmax,
        uncontracted = isnothing(supplement_input) ? nothing : supplement_input.uncontracted,
        width_filtering = isnothing(supplement_input) ? nothing : supplement_input.width_filtering,
        leave_out = isnothing(supplement_input) ? nothing : supplement_input.leave_out,
        base_dimension, residual_dimension, augmented_dimension = base_dimension + residual_dimension,
    )
end

function _cartesian_write_hamiltonian_manifest(path, base, ham; residual = nothing,
    augmented_products = nothing, supplement_input = nothing, producer, route)
    labels = _cartesian_manifest_final_basis_labels(base; residual, augmented_products)
    size(ham.kinetic, 1) == length(labels.final_basis_col) ||
        throw(DimensionMismatch("Hamiltonian manifest dimension mismatch"))
    recipe = _cartesian_recipe_provenance(base.input, base.parent,
        base.terminal_basis.final_dimension; residual_dimension =
        isnothing(residual) ? 0 : residual.residual_dimension,
        supplement_input, producer, route)
    coulomb_summary = _cartesian_coulomb_expansion_summary(
        base.input.coulomb_accuracy, base.coulomb_expansion)
    jldopen(String(path), "r+") do file
        file["hamiltonian_manifest/manifest_version"] = 1
        _cartesian_write_sidecar_values!(file, "hamiltonian_manifest/final_basis_labels", labels)
        if hasproperty(base, :source_mode_provenance) && !isnothing(base.source_mode_provenance)
            _cartesian_write_sidecar_values!(
                file, "hamiltonian_manifest/source_shells",
                base.source_mode_provenance.source_shells)
            _cartesian_write_sidecar_values!(
                file, "hamiltonian_manifest/source_modes",
                base.source_mode_provenance.source_modes)
            relations = base.source_mode_provenance.final_basis_source_relations
            isempty(relations.final_basis_col) || _cartesian_write_sidecar_values!(
                file, "hamiltonian_manifest/final_basis_source_relations", relations)
        end
        _cartesian_write_sidecar_values!(file, "recipe_provenance", recipe)
        _cartesian_write_coulomb_expansion_summary!(file, coulomb_summary)
    end
    return path
end

function _cartesian_base_route_label(input)
    input.kind === :h && input.nesting === :pqs && return :one_center_pqs_base
    input.kind === :h && input.nesting === :wl && return :one_center_wl_base
    input.kind === :h2 && input.nesting === :pqs && return :z_axis_diatomic_pqs_base
    input.kind === :h2 && input.nesting === :wl && return :z_axis_diatomic_wl_base
    throw(ArgumentError("unsupported base route label for kind=$(input.kind), nesting=$(input.nesting)"))
end

function _cartesian_supplemented_route_label(input)
    input.kind === :h && input.nesting === :pqs && return :one_center_pqs_residual_gto_mwg
    input.kind === :h && input.nesting === :wl && return :one_center_wl_residual_gto_mwg
    input.kind === :h2 && input.nesting === :pqs && return :z_axis_diatomic_pqs_residual_gto_mwg
    input.kind === :h2 && input.nesting === :wl && return :z_axis_diatomic_wl_residual_gto_mwg
    throw(ArgumentError("unsupported supplemented route label for kind=$(input.kind), nesting=$(input.nesting)"))
end

function _cartesian_base_write_hamiltonian(path, ham, base)
    input = base.input
    parent = base.parent
    write_cartesian_ida_hamiltonian(path, ham)
    route = _cartesian_base_route_label(input)
    mapping_kind = input.kind === :h ? :white_lindsey_atomic_mapping : :multicenter_pqs_mapping
    values = (; provenance_version = 1, producer = :cartesian_base_hamiltonian,
        nesting = input.nesting, route, ns = input.ns, q = input.q,
        q_rule = input.q_rule, ns_source = input.ns_source,
        core_spacing = input.core_spacing,
        s_factor = input.s_factor,
        reference_spacing = input.reference_spacing, tail_spacing = input.tail_spacing,
        angular_resolution_scale = input.angular_resolution_scale,
        parent_axis_family = input.parent_axis_family,
        parent_axis_counts = _cartesian_base_axis_counts_tuple(parent.axis_counts),
        mapping_kind, mapping_d = input.d, radius = input.radius,
        mapping_s_factor = input.s_factor,
        mapping_s_standard = _cartesian_base_mapping_s_standard(input),
        mapping_s_effective = _cartesian_base_mapping_s_effective(input),
        xmax_parallel = input.xmax_parallel, xmax_transverse = input.xmax_transverse, outer_by_layer = input.outer_by_layer,
        atom_symbols = copy(input.symbols), nuclear_charges = copy(input.charges),
        atom_locations = _cartesian_base_atom_location_matrix(input),
        nup = input.nup, ndn = input.ndn, final_dimension = size(ham.kinetic, 1))
    jldopen(String(path), "r+") do file
        _cartesian_write_sidecar_values!(file, "producer_provenance", values)
    end
    _cartesian_write_hamiltonian_manifest(path, base, ham; producer = :cartesian_base_hamiltonian,
        route)
    return path
end

"""
    cartesian_base_hamiltonian(system; basis, hamfile=nothing)

The Hamiltonian of an atom, or of two atoms, in gausslets alone. The result is a [`CartesianIDAHamiltonian`](@ref). With added
Gaussians, [`cartesian_residual_gto_mwg_system`](@ref) gives much smaller errors.

`system` has the fields `atom_symbols`, `nuclear_charges` and `atom_locations`, with one entry for each nucleus, and the numbers of
electrons `nup` and `ndn`. An atom sits at (0, 0, 0). Two atoms lie on the z axis, and they can be unlike.

`basis` needs only `q`, the number of functions along each edge of a shell. The other settings have a value that works. All lengths are in
bohr, and the page [Molecules and chains](@ref) says more about them:

- `core_spacing`, the distance between neighbors at a nucleus: a number, or a list with one for each nucleus. If it is not given, it is
  1.2/(Z(q − 1)) for odd q and 1.2/(Zq) for even q. For `nesting = :wl` take `ns` in place of q;
- `padding = 10.0`, how far the lattice reaches beyond the nuclei. The older names are `radius` for an atom, and for two atoms `xmax_transverse`
  and `xmax_parallel`, which counts from the middle of the molecule and includes half the bond length;
- `keep_within`, not given: the gausslets whose mean position is farther from all nuclei than this are left out at the end;
- `tail_spacing = 10.0`, the limit of the distance between neighbors very far from the nuclei;
- `angular_resolution_scale = 1.4`, for two atoms: how far apart the functions may stand along a long shell around both, compared with
  those around a single atom. 1.0 takes more functions along the bond, which helps when p orbitals are occupied;
- `nesting = :pqs`, or `:wl` for the older White–Lindsey shells. For these q is smaller by 2 at the same size. `ns` names the size for both:
  it is q for `:pqs` and q + 2 for `:wl`;
- `s_factor = 1.0`: smaller values make the distances grow more slowly away from the nucleus;
- `coulomb_accuracy = :high`, a sum of 135 Gaussians for 1/r. `:compact` takes the 45 terms that were the default until version 0.2.1. They
  raise the energy of a 1s² pair by 0.16 mHa in Ne and by 5.4 mHa in Cr;
- `parent_axis_family = :G10`, `reference_spacing = 1.0` and `source_span = :ordinary`, which have no other useful value.

A name that the call does not know stops it. `hamfile` is a path under which the result is saved too.

```julia
hydrogen = (; atom_symbols = ["H"], nuclear_charges = [1.0],
            atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
ham = cartesian_base_hamiltonian(hydrogen; basis = (; q = 3))
```
"""
function cartesian_base_hamiltonian(
    system::NamedTuple;
    basis::NamedTuple,
    hamfile::Union{Nothing,AbstractString} = nothing,
)::CartesianIDAHamiltonian{Float64}
    !(!isnothing(hamfile) && isempty(String(hamfile))) ||
        throw(ArgumentError("hamfile must not be empty"))
    base = cartesian_base_working_basis(system; basis)
    return cartesian_base_hamiltonian_assembly(base; hamfile)
end

_cartesian_base_pgdg(base) =
    Tuple(_nested_axis_pgdg(base.parent.parent_axis_bundle_object, axis) for axis in (:x, :y, :z))

"""
    cartesian_base_working_basis(system; basis)

The basis of [`cartesian_base_hamiltonian`](@ref) without its matrices, for one atom or two atoms. You can ask it for the functions
themselves and for your own matrices: [`evaluate_basis`](@ref), [`centers`](@ref), [`integral_weights`](@ref), [`potential_matrix`](@ref),
[`position_matrices`](@ref) and [`gto_overlap_matrix`](@ref).

The fields of the result and the keyword `source_mode_overrides` belong to the inside of the library and can change. The keyword
`supplemented` has no effect. Programs still name it.
"""
function cartesian_base_working_basis(system::NamedTuple; basis::NamedTuple,
    supplemented::Bool = false, source_mode_overrides = ())
    input = _cartesian_base_inputs(system, basis)
    coulomb_expansion =
        _cartesian_base_resolve_coulomb_expansion(input.coulomb_accuracy)
    parent, transforms = _cartesian_base_stages(
        input, coulomb_expansion; source_mode_overrides)
    source_mode_provenance = _cartesian_source_mode_provenance(transforms)
    terminal_basis = transforms.terminal_basis_realization
    terminal_inventory = (; final_dimension = terminal_basis.final_dimension,
        rows = _cartesian_terminal_inventory_rows(transforms, parent.parent_axis_bundle_object))
    terminal_due_diligence = _cartesian_terminal_due_diligence_report(input, parent, transforms)
    kept = _gausslets_within(terminal_basis, parent.parent_axis_bundle_object, input.locations, input.keep_within)
    return (; input, parent, terminal_basis, kept, coulomb_expansion, source_mode_provenance, terminal_inventory,
        terminal_due_diligence)
end

# The numbers of the gausslets whose mean position is not farther than `distance` from the nearest nucleus. The matrices are
# made with all gausslets, and the others are taken out at the end. So the residual Gaussians do not depend on the cut.
_gausslets_within(terminal_basis, bundles, nuclei, ::Nothing) = collect(1:terminal_basis.final_dimension)
function _gausslets_within(terminal_basis, bundles, nuclei, distance)
    positions = _mean_positions(terminal_basis, bundles)
    kept = findall(row -> minimum(norm(row .- nucleus) for nucleus in nuclei) <= distance, eachrow(positions))
    isempty(kept) && throw(ArgumentError("no gausslet lies within basis.keep_within = $distance bohr of a nucleus"))
    return kept
end

_kept_gausslets(base) = get(base, :kept, 1:base.terminal_basis.final_dimension)
_cuts(base) = length(_kept_gausslets(base)) < base.terminal_basis.final_dimension

# A Hamiltonian in some of its functions.
function _in_functions(ham::CartesianIDAHamiltonian, functions)
    functions == 1:size(ham.kinetic, 1) && return ham
    part(matrix) = matrix[functions, functions]
    return CartesianIDAHamiltonian(part(ham.kinetic), part.(ham.nuclear_attraction_unit_by_center),
        part(ham.electron_electron_ida), ham.nup, ham.ndn; ham.nuclear_charges, ham.nuclear_positions)
end

function _cartesian_parent_residual_owner(due, row)
    row.role === :atom_local_shell && !isnothing(row.outer_box) || return :all
    owners = Int[owner for owner in eachindex(due.geometry.atom_locations) if begin
        center = ntuple(axis -> due.parent_axes[axis].nuclei[owner].nearest_index, 3)
        all(center[axis] in row.outer_box[axis] for axis in 1:3)
    end]
    length(owners) == 1 || throw(ArgumentError("atom-local parent residual owner is ambiguous"))
    return only(owners)
end

function _cartesian_parent_residual_fingerprint(row, block)
    facts = (row.region_key, row.role, row.region_kind, row.shell_index,
        row.final_column_range,
        bytes2hex(sha256(reinterpret(UInt8, block.support_indices))),
        bytes2hex(sha256(reinterpret(UInt8, vec(block.coefficients)))))
    return bytes2hex(sha256(codeunits(repr(facts))))
end

_cartesian_parent_residual_region(due, row, block) = CartesianParentResidualRegion(
    row.region_key, row.role, row.region_kind, row.shell_index isa Integer ? Int(row.shell_index) : nothing,
    _cartesian_parent_residual_owner(due, row), copy(block.support_indices),
    block.column_range, _cartesian_parent_residual_fingerprint(row, block))

function cartesian_parent_residual_regions(base)
    base.input.nesting === :pqs || throw(ArgumentError("parent residual regions require a PQS working basis"))
    due = base.terminal_due_diligence
    isnothing(due) && throw(ArgumentError("parent residual regions require terminal due diligence"))
    regions = CartesianParentResidualRegion[]
    for row in due.terminal_rows
        block = only(filter(candidate -> candidate.column_range == row.final_column_range,
            base.terminal_basis.blocks))
        isnothing(block.coefficients) && continue
        length(block.support_indices) > size(block.coefficients, 2) || continue
        push!(regions, _cartesian_parent_residual_region(due, row, block))
    end
    return regions
end

function _cartesian_parent_residual_source(base, region::CartesianParentResidualRegion)
    base.input.nesting === :pqs || throw(ArgumentError("parent residual operations require a PQS working basis"))
    due = base.terminal_due_diligence
    row = only(filter(candidate -> candidate.region_key === region.region_key, due.terminal_rows))
    block = only(filter(candidate -> candidate.column_range == row.final_column_range, base.terminal_basis.blocks))
    current = _cartesian_parent_residual_region(due, row, block)
    (current.role === region.role && current.region_kind === region.region_kind &&
        current.shell_index == region.shell_index && current.owner == region.owner &&
        current.support_indices == region.support_indices &&
        current.terminal_column_range == region.terminal_column_range &&
        current.basis_fingerprint == region.basis_fingerprint) || throw(ArgumentError(
        "parent residual region is stale or belongs to another working basis"))
    return block
end

function cartesian_parent_residual_block(base, region::CartesianParentResidualRegion,
    target_parent_indices, target_columns)
    source = _cartesian_parent_residual_source(base, region)
    return CartesianFinalBasisRealization.build_parent_residual_function_block(
        base.terminal_basis, source, base.parent.parent_axis_bundle_object, target_parent_indices, target_columns)
end

function cartesian_parent_backed_composition(base, requests; inject::Bool = false)
    values = collect(requests)
    !isempty(values) || throw(ArgumentError("parent-backed composition requires at least one request"))
    all(request -> hasproperty(request, :region) && hasproperty(request, :prf), values) ||
        throw(ArgumentError("parent-backed requests require region and prf"))
    sources = [_cartesian_parent_residual_source(base, request.region) for request in values]
    for (source, request) in zip(sources, values)
        (request.prf.source_unit_key === source.unit_key &&
            request.prf.support_indices == source.support_indices &&
            request.prf.support_states == source.support_states) || throw(ArgumentError(
            "parent-backed request PRF must match its exact descriptor source block"))
    end
    if inject
        all(request -> hasproperty(request, :target_coordinates), values) ||
            throw(ArgumentError("injected composition requires target_coordinates"))
        internal = [(; source_block = source, prfs = [request.prf],
            target_coordinates = request.target_coordinates)
            for (source, request) in zip(sources, values)]
        return CartesianFinalBasisRealization.build_parent_backed_injected_composition(
            base.terminal_basis, base.parent.parent_axis_bundle_object, internal)
    end
    any(request -> hasproperty(request, :target_coordinates), values) &&
        throw(ArgumentError("additive composition does not consume target_coordinates"))
    prfs = CartesianFinalBasisRealization.CartesianParentResidualFunctionBlock[
        request.prf for request in values]
    return CartesianFinalBasisRealization.build_parent_backed_composition(
        base.terminal_basis, base.parent.parent_axis_bundle_object, prfs)
end

function cartesian_parent_backed_hamiltonian(base, supplement::NamedTuple,
    composition::CartesianFinalBasisRealization.CartesianParentBackedInjectedComposition)
    C, input = CartesianFinalBasisRealization, base.input
    input.nesting === :pqs || throw(ArgumentError("parent-backed Hamiltonians require a PQS working basis"))
    _cuts(base) && throw(ArgumentError("parent-backed Hamiltonians cannot leave gausslets out, so take basis.keep_within away"))
    any(key -> haskey(supplement, key), (:cutoff, :below_cutoff)) &&
        throw(ArgumentError("parent-backed Hamiltonians have a fixed cutoff, so take supplement.cutoff and supplement.below_cutoff away"))
    bundles = base.parent.parent_axis_bundle_object
    supplement_basis = cartesian_residual_gto_supplement_basis(base, supplement).basis
    augmentation = C.parent_backed_injected_residual_gto_augmentation(
        composition, bundles, supplement_basis, input.locations;
        expansion = base.coulomb_expansion)
    operators = C.parent_backed_injected_residual_gto_augmented_operators(
        composition, bundles, supplement_basis, augmentation, input.locations,
        input.charges; expansion = base.coulomb_expansion)
    interaction = C.parent_backed_injected_residual_gto_interaction(
        composition, bundles, augmentation, operators;
        expansion = base.coulomb_expansion)
    ham = CartesianIDAHamiltonian(operators.kinetic,
        operators.nuclear_attraction_unit_by_center,
        interaction.electron_electron_ida, input.nup, input.ndn;
        nuclear_charges = input.charges, nuclear_positions = input.locations)
    return CartesianParentBackedHamiltonianResult(ham, composition, augmentation.residual, operators.position, operators.x2)
end

cartesian_base_products(base) =
    _pqs_source_box_route_driver_terminal_products(base.terminal_basis, _cartesian_base_pgdg(base))

cartesian_base_unit_nuclear(base) =
    _pqs_source_box_route_driver_terminal_unit_nuclear(base.terminal_basis,
        base.coulomb_expansion, _cartesian_base_pgdg(base), base.input.locations)

cartesian_base_vee(base) =
    _pqs_source_box_route_driver_terminal_vee(base.terminal_basis,
        base.coulomb_expansion, _cartesian_base_pgdg(base))

function cartesian_base_hamiltonian_assembly(base; hamfile::Union{Nothing,AbstractString} = nothing)::CartesianIDAHamiltonian{Float64}
    _refuse_file_with_cut(base, hamfile)
    products = cartesian_base_products(base)
    unit_nuclear = cartesian_base_unit_nuclear(base)
    vee = cartesian_base_vee(base)
    ham = cartesian_base_hamiltonian_assembly(base, products, unit_nuclear, vee; hamfile)
    return _in_functions(ham, _kept_gausslets(base))
end

_refuse_file_with_cut(base, hamfile) = isnothing(hamfile) || !_cuts(base) || throw(ArgumentError(
    "hamfile does not work together with basis.keep_within. Save the result with write_cartesian_ida_hamiltonian"))

function cartesian_base_hamiltonian_assembly(base, products, unit_nuclear, vee; hamfile::Union{Nothing,AbstractString} = nothing)::CartesianIDAHamiltonian{Float64}
    !(!isnothing(hamfile) && isempty(String(hamfile))) ||
        throw(ArgumentError("hamfile must not be empty"))
    input = base.input
    parent = base.parent
    ham = CartesianIDAHamiltonian(products.kinetic, unit_nuclear, vee, input.nup, input.ndn;
        nuclear_charges = input.charges, nuclear_positions = input.locations)
    isnothing(hamfile) ||
        _cartesian_base_write_hamiltonian(String(hamfile), ham, base)
    return ham
end

function _cartesian_r3_supplement_inputs(input, supplement::NamedTuple)
    _cartesian_base_check_keys(supplement, "supplement", (:basis_by_center, :lmax),
        (:uncontracted, :width_filtering, :basisfile, :leave_out, :cutoff, :below_cutoff))
    supplement.basis_by_center isa AbstractVector ||
        throw(ArgumentError("supplement.basis_by_center must be an AbstractVector"))
    all(label -> label isa AbstractString, supplement.basis_by_center) ||
        throw(ArgumentError("supplement basis labels must be strings"))
    basis_by_center = String.(supplement.basis_by_center)
    length(basis_by_center) == length(input.symbols) ||
        throw(ArgumentError("supplement.basis_by_center needs one name for each nucleus"))
    supplement.lmax isa Integer && !(supplement.lmax isa Bool) ||
        throw(ArgumentError("supplement.lmax must be an integer"))
    lmax = Int(supplement.lmax)
    0 <= lmax <= 6 || throw(ArgumentError("supplement.lmax must be between 0 and 6"))
    uncontracted = get(supplement, :uncontracted, false)
    uncontracted isa Bool || throw(ArgumentError("supplement.uncontracted must be Bool"))
    width_filtering = get(supplement, :width_filtering, nothing)
    max_width = nothing
    if !isnothing(width_filtering)
        width_filtering isa NamedTuple &&
            Set(Symbol.(keys(width_filtering))) == Set((:max_width,)) ||
            throw(ArgumentError("supplement.width_filtering must be nothing or (; max_width)"))
        max_width = _cartesian_base_positive(
            width_filtering.max_width, "supplement.width_filtering.max_width")
    end
    basisfile = get(supplement, :basisfile, nothing)
    isnothing(basisfile) || basisfile isa AbstractString ||
        throw(ArgumentError("supplement.basisfile must be nothing or an AbstractString"))
    leave_out = get(supplement, :leave_out, fill(String[], length(input.symbols)))
    leave_out isa AbstractVector && length(leave_out) == length(input.symbols) &&
        all(names -> names isa AbstractVector && all(name -> name isa AbstractString, names), leave_out) ||
        throw(ArgumentError("supplement.leave_out needs a list of names for each nucleus, such as [[\"s5\"], String[]]"))
    cutoff = Float64(get(supplement, :cutoff, 1.0e-8))
    isfinite(cutoff) && cutoff >= 0 || throw(ArgumentError("supplement.cutoff must be finite and not negative"))
    below_cutoff = get(supplement, :below_cutoff, :stop)
    below_cutoff in (:stop, :drop) || throw(ArgumentError("supplement.below_cutoff must be :stop or :drop"))
    return (; basis_by_center, lmax, uncontracted, width_filtering, max_width,
        basisfile = isnothing(basisfile) ? nothing : String(basisfile),
        leave_out = [String.(names) for names in leave_out], cutoff, below_cutoff)
end

struct _CartesianResidualGTOMWGSystem{H,D,S}
    hamiltonian::H
    terminal_basis::CartesianFinalBasisRealization.CartesianTerminalBasisRealization
    parent_axis_bundles::D
    supplement::S
    residual::CartesianResidualGaussians.CartesianResidualGaussianBasis
    kept::Vector{Int}               # the numbers of the gausslets that belong to the final basis
end

function _validate_cartesian_residual_gto_mwg_system(
    hamiltonian, terminal_basis, supplement, residual, kept = 1:terminal_basis.final_dimension)
    nG = terminal_basis.final_dimension
    nA = length(supplement.orbitals)
    nR = residual.residual_dimension
    residual.base_dimension == nG ||
        throw(DimensionMismatch("supplemented-system residual base dimension mismatch"))
    residual.candidate_count == nA ||
        throw(DimensionMismatch("supplemented-system residual candidate count mismatch"))
    size(residual.T_G) == (nG, nR) ||
        throw(DimensionMismatch("supplemented-system T_G shape mismatch"))
    size(residual.T_A) == (nA, nR) ||
        throw(DimensionMismatch("supplemented-system T_A shape mismatch"))
    matrix = if hamiltonian isa CartesianIDAHamiltonian{Float64}
        hamiltonian.kinetic
    elseif hamiltonian isa NamedTuple{(:one_body, :electron_electron_ida, :nuclear_repulsion),
            Tuple{Matrix{Float64},Matrix{Float64},Float64}}
        size(hamiltonian.electron_electron_ida) == (length(kept) + nR, length(kept) + nR) ||
            throw(DimensionMismatch("supplemented-system interaction dimension mismatch"))
        all(isfinite, hamiltonian.one_body) && all(isfinite, hamiltonian.electron_electron_ida) &&
            isfinite(hamiltonian.nuclear_repulsion) ||
            throw(ArgumentError("supplemented-system operators must be finite"))
        hamiltonian.one_body
    else
        throw(ArgumentError("unsupported supplemented-system Hamiltonian representation"))
    end
    size(matrix) == (length(kept) + nR, length(kept) + nR) ||
        throw(DimensionMismatch("supplemented-system Hamiltonian dimension mismatch"))
    all(isfinite, residual.T_G) && all(isfinite, residual.T_A) ||
        throw(ArgumentError("supplemented-system residual transforms must be finite"))
    return nG, nA, nR
end

function _cartesian_residual_gto_mwg_system_result(
    hamiltonian, terminal_basis, parent_axis_bundles, supplement, residual, atom_locations;
    kept = 1:terminal_basis.final_dimension)
    CartesianFinalBasisRealization._r3_validate_residual_contract(
        terminal_basis, supplement, residual, atom_locations)
    _validate_cartesian_residual_gto_mwg_system(
        hamiltonian, terminal_basis, supplement, residual, kept)
    return _CartesianResidualGTOMWGSystem(
        hamiltonian, terminal_basis, parent_axis_bundles, supplement, residual, collect(kept))
end

function _cartesian_residual_gto_mwg_system(
    system::NamedTuple;
    basis::NamedTuple,
    supplement::NamedTuple,
    hamfile::Union{Nothing,AbstractString} = nothing,
    memory_limit_gib::Real = 16.0,
)
    !(!isnothing(hamfile) && isempty(String(hamfile))) ||
        throw(ArgumentError("hamfile must not be empty"))
    base = cartesian_base_working_basis(system; basis)
    _refuse_file_with_cut(base, hamfile)
    # The residual Gaussians need the most memory, so they come first.
    supplement_basis = cartesian_residual_gto_supplement_basis(base, supplement)
    residual = cartesian_residual_gto_augmentation(base, supplement_basis; memory_limit_gib)
    base_products = cartesian_base_products(base)
    base_unit_nuclear = cartesian_base_unit_nuclear(base)
    base_vee = cartesian_base_vee(base)
    base_ham = cartesian_base_hamiltonian_assembly(base, base_products, base_unit_nuclear, base_vee)
    augmented_products = cartesian_residual_gto_augmented_products(
        base, supplement_basis, residual; base_kinetic = base_ham.kinetic)
    augmented_unit_nuclear = cartesian_residual_gto_augmented_unit_nuclear(
        base, residual, augmented_products;
        base_unit_nuclear = base_ham.nuclear_attraction_unit_by_center)
    augmented_vee = cartesian_residual_gto_augmented_vee(base, base_ham, residual, augmented_products, augmented_unit_nuclear)
    hamiltonian = cartesian_residual_gto_mwg_hamiltonian_assembly(base, base_ham, supplement_basis,
        residual, augmented_products, augmented_unit_nuclear, augmented_vee; hamfile)
    kept = _kept_gausslets(base)
    hamiltonian = _in_functions(hamiltonian, [kept; residual.base_dimension .+ (1:residual.residual_dimension)])
    return _cartesian_residual_gto_mwg_system_result(
        hamiltonian, base.terminal_basis, base.parent.parent_axis_bundle_object,
        supplement_basis.basis, residual, base.input.locations; kept)
end


"""
    cartesian_residual_gto_mwg_system(system; basis, supplement, memory_limit_gib = 16)

The Hamiltonian of an atom, or of two atoms, in gausslets and added Gaussians. This is the usual call. `result.hamiltonian` is a
[`CartesianIDAHamiltonian`](@ref). The gausslets come first in its matrices, then what the Gaussians add, nucleus by nucleus.

`system` and `basis` are those of [`cartesian_base_hamiltonian`](@ref). `supplement` says which Gaussians to add:

- `basis_by_center`: the name of a Gaussian basis set for each nucleus;
- `lmax`: the largest angular momentum to take from the set, from 0 to 6;
- `uncontracted = false`: with `true` each Gaussian of the set becomes a function of its own;
- `width_filtering`: `(; max_width)` leaves out the Gaussians whose width 1/√(2ζ) is above `max_width` bohr;
- `basisfile`: a file with basis sets to read in place of the library's own, see [`legacy_atomic_gaussian_supplement`](@ref);
- `leave_out`: for each nucleus a list of functions of its set to leave out, such as `[["s5"], String[]]`. `s5` is the fifth s function in the
  order of the set, and `p2` are the three functions of its second p shell. With `width_filtering` count only the functions that it keeps;
- `cutoff = 1.0e-8` and `below_cutoff = :stop`: see below.

```julia
hydride = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0],
           atom_locations = [(0.0, 0.0, 0.0), (0.0, 0.0, 3.015)], nup = 2, ndn = 2)
result = cartesian_residual_gto_mwg_system(hydride; basis = (; q = 3),
    supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
```

**When the gausslets already describe a Gaussian.** What the Gaussians of a nucleus add to the gausslets is made orthonormal with the inverse
square root of its overlap matrix. With large q and a large set, one combination of them may add almost nothing. If an eigenvalue of
the overlap matrix is not above `cutoff`, the call stops and says which function to leave out. On a curve leave it out at every distance.
`below_cutoff = :drop` leaves out only that combination, as all versions until 0.3.0 did. This changes the other functions, and the energy
can jump by some millihartree between two distances.

You can ask the result for the functions themselves and for your own matrices, as [`cartesian_base_working_basis`](@ref) says, and read
orbitals into it with [`import_external_gto_orbitals`](@ref).

If the added Gaussians of a large molecule need more memory than `memory_limit_gib` allows, the call stops before it takes it and says how
much it needs. If the computer has enough, allow it.
"""
function cartesian_residual_gto_mwg_system(
    system::NamedTuple;
    basis::NamedTuple,
    supplement::NamedTuple,
    memory_limit_gib::Real = 16.0,
)
    return _cartesian_residual_gto_mwg_system(
        system; basis, supplement, hamfile = nothing, memory_limit_gib)
end

function cartesian_residual_gto_mwg_hamiltonian(
    system::NamedTuple;
    basis::NamedTuple,
    supplement::NamedTuple,
    hamfile::Union{Nothing,AbstractString} = nothing,
    memory_limit_gib::Real = 16.0,
)::CartesianIDAHamiltonian{Float64}
    return _cartesian_residual_gto_mwg_system(
        system; basis, supplement, hamfile, memory_limit_gib).hamiltonian
end

function cartesian_residual_gto_supplement_basis(base, supplement::NamedTuple)
    (; symbols, locations) = base.input
    supplement_input = _cartesian_r3_supplement_inputs(base.input, supplement)
    (; lmax, basisfile, uncontracted, max_width) = supplement_input
    sets = supplement_input.basis_by_center
    raw_supplement = if length(symbols) == 1
        legacy_atomic_gaussian_supplement(only(symbols), only(sets); lmax, basisfile, uncontracted, max_width)
    elseif allequal(symbols) && allequal(sets)
        legacy_bond_aligned_diatomic_gaussian_supplement(
            first(symbols), first(sets), locations; lmax, basisfile, uncontracted, max_width)
    else
        legacy_bond_aligned_heteronuclear_gaussian_supplement(
            symbols[1], sets[1], symbols[2], sets[2], locations; lmax, basisfile, uncontracted, max_width)
    end
    return (; input = supplement_input,
        basis = _without_shells(basis_representation(raw_supplement), locations, supplement_input.leave_out))
end

# The Gaussians without the shells that `leave_out` names for each nucleus.
function _without_shells(gaussians, locations, leave_out)
    all(isempty, leave_out) && return gaussians
    shell(orbital) = CartesianResidualGaussians.gaussian_shell(orbital.label)
    for (nucleus, names) in enumerate(leave_out)
        known = unique(shell(orbital) for orbital in gaussians.orbitals if orbital.center == locations[nucleus])
        isempty(setdiff(names, known)) || throw(ArgumentError("supplement.leave_out names " *
            "$(join(setdiff(names, known), ", ")) at nucleus $nucleus, but the set there has $(join(known, ", "))"))
    end
    kept = filter(gaussians.orbitals) do orbital
        !any(orbital.center == location && shell(orbital) in names for (location, names) in zip(locations, leave_out))
    end
    isempty(kept) && throw(ArgumentError("supplement.leave_out leaves nothing. Without Gaussians use cartesian_base_hamiltonian"))
    return CartesianGaussianShellSupplementRepresentation3D(gaussians.supplement_kind, kept, gaussians.metadata)
end

function cartesian_residual_gto_augmentation(base, supplement_basis; memory_limit_gib::Real = 16.0)
    C = CartesianFinalBasisRealization
    (; cutoff, below_cutoff, leave_out) = supplement_basis.input
    return C.pqs_terminal_residual_gto_augmentation(
        base.terminal_basis, base.parent.parent_axis_bundle_object,
        supplement_basis.basis, base.input.locations; residual_occupation_cutoff = cutoff, below_cutoff, already_out = leave_out, memory_limit_gib)
end

function cartesian_residual_gto_augmented_products(base, supplement_basis, residual; base_kinetic = nothing)
    C = CartesianFinalBasisRealization
    input = base.input
    parent = base.parent
    return C.pqs_terminal_residual_gto_augmented_products(
        base.terminal_basis, parent.parent_axis_bundle_object,
        parent.parent_basis_object, supplement_basis.basis, residual,
        input.locations, input.charges;
        expansion = base.coulomb_expansion, base_kinetic)
end

function cartesian_residual_gto_augmented_unit_nuclear(base, residual, augmented_products; base_unit_nuclear = nothing)
    C = CartesianFinalBasisRealization
    input = base.input
    parent = base.parent
    return C.pqs_terminal_residual_gto_augmented_unit_nuclear(
        base.terminal_basis, parent.parent_axis_bundle_object,
        residual, input.locations, input.charges, augmented_products;
        expansion = base.coulomb_expansion, base_unit_nuclear)
end

_cartesian_residual_augmented_operator_pack(products, unit_nuclear) =
    (; kinetic = products.kinetic, nuclear_attraction_unit_by_center = unit_nuclear,
        position = products.position, x2 = products.x2)

function cartesian_residual_gto_augmented_vee(base, base_ham::CartesianIDAHamiltonian{Float64}, residual, augmented_products, augmented_unit_nuclear)
    C = CartesianFinalBasisRealization
    return C.pqs_terminal_residual_gto_augmented_vee(
        base_ham, base.terminal_basis, base.parent.parent_axis_bundle_object,
        residual, _cartesian_residual_augmented_operator_pack(
            augmented_products, augmented_unit_nuclear);
        expansion = base.coulomb_expansion)
end

function cartesian_residual_gto_mwg_hamiltonian_assembly(base, base_ham::CartesianIDAHamiltonian{Float64}, supplement_basis, residual, augmented_products, augmented_unit_nuclear, augmented_vee; hamfile::Union{Nothing,AbstractString} = nothing)::CartesianIDAHamiltonian{Float64}
    !(!isnothing(hamfile) && isempty(String(hamfile))) ||
        throw(ArgumentError("hamfile must not be empty"))
    C = CartesianFinalBasisRealization
    input = base.input
    supplement_input = supplement_basis.input
    operators = _cartesian_residual_augmented_operator_pack(augmented_products, augmented_unit_nuclear)
    ham = CartesianIDAHamiltonian(operators.kinetic,
        operators.nuclear_attraction_unit_by_center, augmented_vee, base_ham.nup,
        base_ham.ndn; nuclear_charges = base_ham.nuclear_charges,
        nuclear_positions = base_ham.nuclear_positions)
    isnothing(hamfile) || C.write_pqs_terminal_residual_gto_augmented_hamiltonian(
        String(hamfile), ham, residual;
        basis_by_center = supplement_input.basis_by_center,
        lmax = supplement_input.lmax,
        uncontracted = supplement_input.uncontracted,
        width_filtering = supplement_input.width_filtering)
    isnothing(hamfile) || _cartesian_write_hamiltonian_manifest(
        String(hamfile), base, ham; residual, augmented_products, supplement_input,
        producer = :cartesian_residual_gto_mwg_hamiltonian,
        route = _cartesian_supplemented_route_label(input))
    return ham
end

struct _CartesianCollinearWorkingBasis{B<:_CartesianNestedAxisBundles3D}
    terminal_basis::CartesianFinalBasisRealization.CartesianTerminalBasisRealization
    parent_axis_bundles::B
end

function _collinear_nuclei(z, Z)
    z isa AbstractVector{<:Real} && Z isa AbstractVector{<:Real} ||
        throw(ArgumentError("z and Z must be real vectors"))
    !isempty(z) && length(z) == length(Z) ||
        throw(ArgumentError("z and Z must have equal nonzero length"))
    positions, charges = Float64.(z), Float64.(Z)
    all(isfinite, positions) && all(diff(positions) .> 0) ||
        throw(ArgumentError("z must be finite and strictly increasing"))
    all(x -> isfinite(x) && x > 0, charges) ||
        throw(ArgumentError("nuclear charges must be finite and positive"))
    return positions, charges
end

# The spacing at a nucleus of charge Z. A core has q functions on each edge, or q + 1 at even q, because the nucleus sits
# on one of them. So its box keeps the edge length 1.2/Z.
_default_core_spacing(Z::Real, q::Integer) = 1.2 / (Z * (isodd(q) ? q - 1 : q))

"""
    cartesian_collinear_working_basis(z, Z; expansion, q)
    cartesian_collinear_working_basis(z, Z; expansion, core_spacing, transverse_spacing, padding_parallel, padding_transverse,
        core_side, angular_reference_count, outer_face_count, tail_spacing, angular_resolution_scale)

A basis for any number of nuclei on the z axis, at the positions `z` (in bohr, in increasing order) with the charges `Z`.
[`cartesian_collinear_operators`](@ref) makes the Hamiltonian in it, and [`cartesian_residual_gto_mwg_system`](@ref) the one with added
Gaussians. `expansion` is [`coulomb_gaussian_expansion()`](@ref coulomb_gaussian_expansion).

**`q` alone is enough.** It is the number of functions along each edge of a shell. The spacing at a nucleus of charge Z is then
1.2/(Z(q − 1)) for odd q and 1.2/(Zq) for even q, and the lattice reaches 10 bohr beyond the outermost nuclei. You can still choose the
two spacings (both or none), the two paddings, `tail_spacing` and `outer_face_count`. The other settings follow from q.

Without `q` all other settings are needed:

- `core_spacing`, `transverse_spacing`: the distance between neighbors at the nuclei, along the axis and across it. Each is one number for
  all nuclei, or a list with one number for each. All nuclei lie on the axis, so the smallest `transverse_spacing` counts for all;
- `padding_parallel`, `padding_transverse`: how far the lattice reaches beyond the outermost nuclei, and across the axis;
- `core_side`: the cube around each nucleus that is kept as it is has this many functions along each edge, an odd number;
- `angular_reference_count` and `outer_face_count`: q for the shells around the nuclei, and for the flat layers at the ends;
- `tail_spacing`: the limit of the distance between neighbors very far from the nuclei. With `q` alone it is 2.8 bohr;
- `angular_resolution_scale`: how far apart the functions may stand in a long shell around several nuclei, compared with those around a
  single nucleus. With `q` it is 1.4. A smaller number gives more functions along the axis and across it. Rows with occupied p orbitals
  need them.

The section [Three and more nuclei on a line](@ref) has an example. The fields of the result belong to the inside of the library and
can change. What you can ask it is said at [`cartesian_base_working_basis`](@ref).
"""
function cartesian_collinear_working_basis(z, Z; q=nothing,
    core_spacing=nothing, transverse_spacing=nothing, padding_parallel=nothing,
    padding_transverse=nothing, core_side=nothing, angular_reference_count=nothing,
    outer_face_count=nothing, tail_spacing=nothing, angular_resolution_scale=nothing,
    expansion::CoulombGaussianExpansion)
    z, Z = _collinear_nuclei(z, Z)
    if !isnothing(q)
        q isa Integer && !(q isa Bool) && 3 <= q <= typemax(Int) ||
            throw(ArgumentError("q must be an integer >= 3, not Bool"))
        q = Int(q)
        isnothing(core_spacing) == isnothing(transverse_spacing) ||
            throw(ArgumentError("with q, give both core_spacing and transverse_spacing, or none of them"))
        for (value, expected) in ((core_side, isodd(q) ? q : q+1), (angular_reference_count, q), (angular_resolution_scale, 1.4))
            isnothing(value) || (value isa Real && value == expected) ||
                throw(ArgumentError("core_side, angular_reference_count and angular_resolution_scale follow from q. To choose them, leave q out " *
                    "and give all the other settings"))
        end
        isnothing(core_spacing) && (core_spacing = transverse_spacing = _default_core_spacing.(Z, q))
        isnothing(core_side) && (core_side = isodd(q) ? q : q+1)
        isnothing(angular_reference_count) && (angular_reference_count = q)
        isnothing(angular_resolution_scale) && (angular_resolution_scale = 1.4)
        isnothing(padding_parallel) && (padding_parallel = 10.0)
        isnothing(padding_transverse) && (padding_transverse = 10.0)
        isnothing(tail_spacing) && (tail_spacing = 2.8)
        isnothing(outer_face_count) && (outer_face_count = q)
    end
    settings = (; core_spacing, transverse_spacing, padding_parallel, padding_transverse, core_side, angular_reference_count,
        outer_face_count, tail_spacing, angular_resolution_scale)
    any(isnothing, settings) &&
        throw(ArgumentError("without q this call also needs $(join([k for (k, v) in pairs(settings) if isnothing(v)], ", "))"))
    for value in (core_spacing..., transverse_spacing..., padding_parallel,
        padding_transverse, tail_spacing, angular_resolution_scale)
        value isa Real && isfinite(Float64(value)) && Float64(value) > 0 ||
            throw(ArgumentError("spacing, padding, tail and angular scale must be finite and positive"))
    end
    for count in (core_side, angular_reference_count, outer_face_count)
        count isa Integer && !(count isa Bool) && 0 < count <= typemax(Int) ||
            throw(ArgumentError("collinear counts must be positive integers, not Bool"))
    end
    isodd(core_side) || throw(ArgumentError("core_side must be odd"))
    core_side, angular_reference_count, outer_face_count =
        Int.((core_side, angular_reference_count, outer_face_count))
    padding_parallel, padding_transverse, tail_spacing, angular_resolution_scale =
        Float64.((padding_parallel, padding_transverse, tail_spacing, angular_resolution_scale))
    atoms = [(location = (0.0, 0.0, p), nuclear_charge = charge) for (p, charge) in zip(z, Z)]
    axes = ntuple(3) do a
        spacing = a == 3 ? core_spacing : transverse_spacing
        padding = a == 3 ? padding_parallel : padding_transverse
        xs, rs, hs = _cartesian_center_list_axis_records(atoms, a, spacing, 1.0)
        mapping = fit_combined_invsqrt_mapping(;
            centers = xs, core_ranges = rs, target_spacings = hs, tail_spacing,
            origin = (first(xs) + last(xs)) / 2)
        count = _qwrg_mapped_odd_count_for_interval(
            mapping, minimum(xs) - padding, maximum(xs) + padding)
        build_basis(MappedUniformBasisSpec(:G10; count, mapping))
    end
    bundle(axis) = _mapped_ordinary_gausslet_1d_bundle(axis;
        exponents = expansion.exponents, center = 0.0, backend = :pgdg_localized_experimental)
    bx, bz = bundle(axes[1]), bundle(axes[3])
    bundles = _CartesianNestedAxisBundles3D(bx, bx, bz)
    terminal = _collinear_terminal_basis(centers.(axes), bundles, z,
        core_side, angular_reference_count, outer_face_count, angular_resolution_scale; q)
    return _CartesianCollinearWorkingBasis(terminal, bundles)
end

"""
    cartesian_collinear_operators(working, z, Z; expansion)

The Hamiltonian for nuclei on the z axis in the gausslets of [`cartesian_collinear_working_basis`](@ref). The result has the fields

- `one_body`: h, with the attraction to all nuclei;
- `electron_electron_ida`: V, [already divided by the integrals](@ref "Is V divided by the integrals?") of the functions;
- `nuclear_repulsion`: a number.

`one_body_hamiltonian(result)` and `nuclear_repulsion(result)` give the first and the last one, as for one atom or two atoms.

`z` and `Z` need not be the nuclei for which the basis was made. So one basis can serve several geometries, or one atom of a molecule.
`expansion` must be the same as for the basis.
"""
function cartesian_collinear_operators(working::_CartesianCollinearWorkingBasis,
    z, Z; expansion::CoulombGaussianExpansion)
    z, Z = _collinear_nuclei(z, Z)
    return _collinear_complete_operators(
        working.terminal_basis, working.parent_axis_bundles, z, Z, expansion)
end

"""
    cartesian_residual_gto_mwg_system(working, z, Z; supplement, expansion, residual_occupation_cutoff=1e-8,
        below_cutoff=:stop, memory_limit_gib=16)

The same for nuclei on the z axis, in the basis `working` of [`cartesian_collinear_working_basis`](@ref) with added Gaussians.
`result.hamiltonian` has the fields `one_body`, `electron_electron_ida` and `nuclear_repulsion`, as [`cartesian_collinear_operators`](@ref)
describes them. [`position_matrices`](@ref), [`potential_matrix`](@ref) and [`centers`](@ref) take this result too.

- `supplement` holds the Gaussians, each centered at one of the nuclei `z`. [`legacy_bond_aligned_heteronuclear_gaussian_supplement`](@ref)
  makes them for two nuclei, and the section [Three and more nuclei on a line](@ref) shows how to make them for any number.
- `z` and `Z` need not be the nuclei for which the basis was made. A charge of 1e-12 removes a nucleus and keeps its Gaussians.
- What the gausslets cannot describe of the Gaussians is added to the basis. If the square of the norm of this rest is below
  `residual_occupation_cutoff` for a combination of the Gaussians of one nucleus, the call stops and names the functions that should be
  left out. `below_cutoff = :drop` leaves out only that combination, as all versions until 0.3.0 did. Then the energy can jump by some
  mHa along a curve.
- `expansion` must be the one with which `working` was made.
- `memory_limit_gib` is explained above.
"""
function cartesian_residual_gto_mwg_system(working::_CartesianCollinearWorkingBasis,
    z, Z; supplement, expansion::CoulombGaussianExpansion,
    residual_occupation_cutoff::Real = 1.0e-8, below_cutoff::Symbol = :stop, memory_limit_gib::Real = 16.0)
    supplement isa LegacyBondAlignedHeteronuclearGaussianSupplement && (supplement = basis_representation(supplement))
    supplement::CartesianGaussianShellSupplementRepresentation3D
    cutoff = Float64(residual_occupation_cutoff)
    isfinite(cutoff) && cutoff >= 0 || throw(ArgumentError(
        "residual_occupation_cutoff must be finite and nonnegative as Float64"))
    z, Z = _collinear_nuclei(z, Z)
    _validate_terminal_supplement_candidates(supplement)
    locations = [(0.0, 0.0, value) for value in z]
    return _terminal_unscreened_residual_gto_mwg_system(
        working.terminal_basis, working.parent_axis_bundles, locations, Z, supplement, expansion, cutoff; below_cutoff, memory_limit_gib,
    ) do
        cartesian_collinear_operators(working, z, Z; expansion)
    end
end

# The Hamiltonian of nuclei on a line has h and the repulsion of the nuclei as fields.
const _CollinearHamiltonian = NamedTuple{(:one_body, :electron_electron_ida, :nuclear_repulsion)}
one_body_hamiltonian(ham::_CollinearHamiltonian) = ham.one_body
nuclear_repulsion(ham::_CollinearHamiltonian) = ham.nuclear_repulsion

function _validate_terminal_supplement_candidates(supplement)
    isempty(supplement.orbitals) && throw(ArgumentError("supplement must not be empty"))
    for orbital in supplement.orbitals
        !isempty(orbital.exponents) && length(orbital.exponents) == length(orbital.coefficients) &&
            all(x -> isfinite(x) && x > 0, orbital.exponents) &&
            all(isfinite, orbital.coefficients) && all(isfinite, orbital.center) &&
            all(>=(0), orbital.angular_powers) &&
            orbital.primitive_normalization === :axiswise_normalized_cartesian_gaussian ||
            throw(ArgumentError("invalid Cartesian Gaussian supplement candidate"))
    end
    return nothing
end

function _terminal_supplement_one_body_blocks(terminal, bundles, supplement, locations, Z, expansion, raw)
    C = CartesianFinalBasisRealization
    H_GA, H_AA = copy(raw.mixed.kinetic), copy(raw.self.kinetic)
    proxy, donor = C._r3a_qw_proxy_layers(bundles), C._r3a_qw_supplement(supplement)
    for (center, charge) in zip(locations, Z)
        unit = @timeg "terminal.nuclear_GA_AA" CartesianGaussianRawBlocks.gaussian_nuclear_raw_blocks_by_center(
            proxy, donor, expansion, [center])
        H_GA .+= charge .* C._r3a_project_parent_ga(terminal, only(unit.ga))
        H_AA .+= charge .* only(unit.aa)
    end
    return H_GA, H_AA
end

function _terminal_unscreened_residual_gto_mwg_system(
    build_bare, terminal, bundles, locations, Z, supplement, expansion, cutoff; below_cutoff::Symbol = :stop, memory_limit_gib::Real = 16.0,
)
    C, R = CartesianFinalBasisRealization, CartesianResidualGaussians
    C._r3_validate_pgdg_expansion(bundles, expansion)
    supplement = CartesianGaussianShellSupplementRepresentation3D(
        supplement.supplement_kind, deepcopy(supplement.orbitals), basis_metadata(supplement),
    )
    residual = @timeg "terminal.residual_selection" C.pqs_terminal_residual_gto_augmentation(
        terminal, bundles, supplement, locations; residual_occupation_cutoff = cutoff, below_cutoff, memory_limit_gib)
    base = build_bare()
    raw = @timeg "terminal.Gaussian_raw_blocks" C._r3a_qw_blocks(
        terminal, bundles, supplement, NTuple{3,Float64}[], expansion)
    products = @timeg "terminal.Gaussian_products" C.pqs_terminal_residual_gto_augmented_products(
        terminal, bundles, nothing, supplement, residual, locations, Z; expansion, supplement_blocks = raw)
    H_GA, H_AA = _terminal_supplement_one_body_blocks(terminal, bundles, supplement, locations, Z, expansion, raw)
    one_body = @timeg "terminal.residual_one_body" R.transform_augmented_operator(base.one_body, H_GA, H_AA, residual)
    electron_electron_ida = @timeg "terminal.residual_MWG" R.assemble_residual_ida_interaction(base.electron_electron_ida,
        terminal, bundles, residual, products; expansion)
    hamiltonian = (; one_body, electron_electron_ida, nuclear_repulsion = base.nuclear_repulsion)
    return _cartesian_residual_gto_mwg_system_result(
        hamiltonian, terminal, bundles, supplement, residual, locations)
end

function _h4_residual_gto_mwg_system(pair, family; supplement, expansion::CoulombGaussianExpansion)
    supplement::CartesianGaussianShellSupplementRepresentation3D
    family in (:pqs, :wl) || throw(ArgumentError("rectangle family must be :pqs or :wl"))
    terminal, bundles = getproperty(pair, family), pair.bundles
    all(getproperty(bundles, (:bundle_x, :bundle_y, :bundle_z)[a]).basis === pair.axes[a] for a in 1:3) ||
        throw(ArgumentError("rectangle axis bundles must belong to the shared parent"))
    maps = mapping.(pair.axes)
    all(m -> m isa CombinedInvsqrtMapping, maps) || throw(ArgumentError("rectangle requires mapped axes"))
    xs, ys, zs = map(m -> m.centers, maps)
    length(xs) == length(ys) == 2 && length(zs) == 1 && iszero(only(zs)) &&
        all(c -> isfinite(last(c)) && first(c) == -last(c) < 0, (xs, ys)) ||
        throw(ArgumentError("rectangle nuclei must be centered with two distinct positions per in-plane axis"))
    locations = [(x, y, 0.0) for x in xs for y in ys]
    _validate_terminal_supplement_candidates(supplement)
    all(o -> o.center in locations, supplement.orbitals) ||
        throw(ArgumentError("rectangle Gaussian candidates must be at physical nuclei"))
    return _terminal_unscreened_residual_gto_mwg_system(
        terminal, bundles, locations, ones(4), supplement, expansion, 1.0e-6; below_cutoff = :drop,
    ) do
        _h4_terminal_operators(terminal, bundles, (xs, ys, zs), locations, expansion)
    end
end

function _collinear_atomic_fit_screening(system::_CartesianResidualGTOMWGSystem,
    z, atomic_supplement, coefficients, occupations; fit_options...)
    D, F, R = CartesianReferenceDensity, CartesianFinalBasisRealization, CartesianGaussianRawBlocks
    propertynames(system.hamiltonian) == (:one_body, :electron_electron_ida, :nuclear_repulsion) ||
        throw(ArgumentError("atomic-fit consumption requires a collinear supplemented system"))
    _validate_cartesian_residual_gto_mwg_system(
        system.hamiltonian, system.terminal_basis, system.supplement, system.residual, system.kept)
    z, _ = _collinear_nuclei(z, ones(length(z)))
    # The energies between the reference densities and the fitted potential use 45 Gaussians for 1/r. Beyond 100 bohr these die out, but
    # V does not. A row of 50 atoms 3.6 bohr apart would get about 4 mHa too little.
    last(z) - first(z) <= 100 || throw(ArgumentError(
        "the row is $(last(z) - first(z)) bohr long. Screening with fitted atoms is right up to 100 bohr only"))
    fit, potential = D._one_electron_h_reference_fits(atomic_supplement, coefficients, occupations; fit_options...)
    compact = D._atomic_reference_coulomb_expansion(:compact)
    expansion = CoulombGaussianExpansion(potential.coefficients, potential.exponents;
        del = compact.del, s = compact.s, c = compact.c, maxu = compact.maxu)
    terminal, bundles = system.terminal_basis, system.parent_axis_bundles
    proxy, donor = F._r3a_qw_proxy_layers(bundles), F._r3a_qw_supplement(system.supplement)
    centers = [(0.0, 0.0, value) for value in z]
    terms = [D._density_fit_cloud_terms(fit, nothing, center) for center in centers]
    energies, fields = zeros(length(z), length(z)), zeros(length(z), length(z))
    density = coefficients * transpose(coefficients)
    for i in eachindex(z), j in i:length(z)
        energies[i, j] = energies[j, i] = D._density_cloud_terms_energy(terms[i], terms[j], compact)
        fields[i, j] = fields[j, i] = sum(density .* D._nuclear_matrix(
            atomic_supplement, -1.0, (0.0, 0.0, z[j] - z[i]), expansion))
    end
    blocks = Matrix{Float64}[]
    pgdg = ntuple(a -> _nested_axis_pgdg(bundles, (:x, :y, :z)[a]), 3)
    factors = @timeg "collinear.fitted_factors_z_sum" begin
        transverse = ntuple(a -> F._r3a_centered_factor_terms(pgdg[a], expansion, 0.0), 2)
        longitudinal = zeros(Float64, length(expansion), size(pgdg[3].overlap)...)
        for position in z
            longitudinal .+= F._terminal_factor_terms(F._r3a_centered_factor_terms(pgdg[3], expansion, position))
        end
        (transverse..., longitudinal)
    end
    GG = @timeg "collinear.fitted_GG" begin
        matrix = zeros(Float64, terminal.final_dimension, terminal.final_dimension)
        F._accumulate_terminal_gaussian_sum!(matrix, terminal, expansion.coefficients, factors...; scale = 1.0)
        R._symmetrize_raw_block(matrix)
    end
    GA = AA = nothing
    for center in centers
        translated = CartesianGaussianShellSupplementRepresentation3D(atomic_supplement.supplement_kind,
            [CartesianGaussianShellOrbitalRepresentation3D(o.label, o.angular_powers, center,
                o.exponents, o.coefficients, o.primitive_normalization) for o in atomic_supplement.orbitals],
            atomic_supplement.metadata)
        push!(blocks, gto_overlap_matrix(system, translated) * coefficients)
        raw = @timeg "collinear.fitted_GA_AA" R.placed_spherical_gaussian_potential_ga_aa_blocks(
            proxy, donor, expansion, center)
        if isnothing(GA)
            GA, AA = raw.GA, raw.AA
        else
            GA .+= raw.GA
            AA .+= raw.AA
        end
    end
    matrix = @timeg "collinear.fitted_residual_transform" CartesianResidualGaussians.transform_augmented_operator(
        GG, F._r3a_project_parent_ga(terminal, GA), AA, system.residual)
    field = D.FittedReferenceHartreeField(matrix, sum(energies);
        provenance = "translated supplied one-electron H s references; separate density/potential fits; occupation one")
    correction = @timeg "collinear.screening_correction" D.build_additive_screened_hartree_correction(system.hamiltonian.electron_electron_ida,
        field, sum(energies), blocks, [copy(occupations) for _ in z];
        component_field_expectations = fields, density_pair_energies = energies)
    return field, correction
end

# `core_spacing` is one number for all nuclei, or one for each.
_spacing_at_each(nuclei, core_spacing::Real) = fill(Float64(core_spacing), length(nuclei))
_spacing_at_each(nuclei, core_spacing) = length(core_spacing) == length(nuclei) ? Float64.(collect(core_spacing)) :
    throw(DimensionMismatch("core_spacing must hold one number for each nucleus"))

# One axis of the lattice of several nuclei at `positions` along it, from `low` to `high`. The map has the chosen spacing at each nucleus.
# Nuclei at the same place on the axis count as one, with the smallest spacing and the narrowest core.
function _axis_for_nuclei(positions, charges, low, high; core_spacing, tail_spacing, s_factor = 1.0, reference_spacing = 1.0)
    centers = sort(unique(positions))
    # The origin lies in the middle of the nuclei, so that the lattice moves with them.
    spacings = _spacing_at_each(positions, core_spacing)
    smallest(values) = [minimum(values[isequal.(positions, center)]) for center in centers]
    mapping = fit_combined_invsqrt_mapping(; centers, core_ranges = smallest(sqrt.(spacings ./ charges) ./ s_factor),
        target_spacings = smallest(spacings), tail_spacing, origin = (first(centers) + last(centers)) / 2)
    count = _qwrg_mapped_odd_count_for_interval(mapping, low, high; reference_spacing)
    return build_basis(MappedUniformBasisSpec(:G10; count, mapping, reference_spacing))
end

# All integrals along one axis.
_parent_axis_bundle(axis, expansion) = _mapped_ordinary_gausslet_1d_bundle(axis;
    exponents = expansion.exponents, center = 0.0, backend = :pgdg_localized_experimental)

# The lattice of one atom, or of two on the z axis. The axes x and y are alike, and for one atom all three.
# Programs outside the library read `standard_setup`.
function cartesian_parent(input, expansion)
    (; ns, core_spacing, tail_spacing, s_factor, reference_spacing) = input
    core_cube_side = isodd(ns) ? ns : ns + 1
    if input.kind === :h
        mapping = white_lindsey_atomic_mapping(; Z = only(input.charges), d = core_spacing, tail_spacing, s_factor)
        count = max(_qwrg_mapped_odd_count_for_extent(mapping, input.radius; reference_spacing), core_cube_side)
        across = along = build_basis(MappedUniformBasisSpec(:G10; count, mapping, reference_spacing))
    else
        z = [location[3] for location in input.locations]
        middle = (z[1] + z[2]) / 2
        settings = (; core_spacing, tail_spacing, s_factor, reference_spacing)
        across = _axis_for_nuclei(zero(z), input.charges, -input.xmax_transverse, input.xmax_transverse; settings...)
        along = _axis_for_nuclei(z, input.charges, middle - input.xmax_parallel, middle + input.xmax_parallel; settings...)
    end
    bundle_across = _parent_axis_bundle(across, expansion)
    bundle_along = along === across ? bundle_across : _parent_axis_bundle(along, expansion)
    return (; parent_basis_object = (; axes = (x = across, y = across, z = along)),
        parent_axis_bundle_object = _CartesianNestedAxisBundles3D(bundle_across, bundle_across, bundle_along),
        axis_counts = (x = length(across), y = length(across), z = length(along)),
        standard_setup = (; n_s = ns, core_cube_side))
end

function _pqs_source_box_route_driver_source_mode_overrides(overrides, q)
    normalized = NamedTuple{(:role, :shell_index, :owner, :source_q),
        Tuple{Symbol,Int,Symbol,Int}}[]
    (overrides isa Tuple || overrides isa AbstractVector) ||
        throw(ArgumentError("source_mode_overrides must be a tuple or vector of records"))
    q isa Integer && q > 0 || throw(ArgumentError("q must be a positive integer"))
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

function _shell_shapes(input, bundles, regions, overrides)
    ns = input.ns
    normalized = _pqs_source_box_route_driver_source_mode_overrides(overrides, input.q)
    if !isempty(normalized)
        input.kind === :h2 ||
            throw(ArgumentError("source_mode_overrides require a bond-aligned diatomic"))
        all(p -> iszero(p[1]) && iszero(p[2]), input.locations) ||
            throw(ArgumentError("source_mode_overrides require the z-axis diatomic path"))
        input.nesting === :wl && throw(ArgumentError("source_mode_overrides require PQS lowering"))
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

    # A light atom next to a heavy one can have a much finer grid across the bond.
    # If a shell is over three times as long as wide, use the angle rule along z.
    function long_and_thin(box)
        x, _, z = map(((low, high),) -> high - low, _box_ends(bundles, box))
        return z > 3 * x
    end

    shapes = Vector{Union{Nothing,NTuple{3,Int}}}(nothing, length(regions))
    for (i, region) in pairs(regions)
        region.region_kind === :complete_shell || continue
        q = orders[i]
        shared = region.role === :shared_molecular_shell
        if shared || (input.kind === :h2 && q == ns && long_and_thin(region.outer_box))
            shape = _shell_source_dimensions(input.locations, bundles,
                region.outer_box, region.inner_box, q, input.angular_resolution_scale)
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
    nref >= 3 || throw(ArgumentError("nested complete-shell retention requires nside >= 3"))
    nuclei = [(0.0, 0.0, position) for position in z]
    function append_block!(kind, indices, states, coefficients)
        isempty(indices) && return
        start = isempty(blocks) ? 1 : last(last(blocks).column_range) + 1
        n = isnothing(coefficients) ? length(indices) : size(coefficients, 2)
        push!(blocks, C.CartesianTerminalBasisBlock(Symbol(kind, "_", length(blocks) + 1),
            indices, states, coefficients, start:start+n-1))
    end
    direct!(box, excluded) = append_block!(:direct, C._box_sites(box, dims, excluded)..., nothing)
    function shell!(outer, inner)
        indices, states = C._box_sites(outer, dims, (inner,))
        shape = _shell_source_dimensions(nuclei, bundles, outer, inner, nref, scale)
        if !isnothing(q)
            shape = (q, q, shape[3])
            all(0 < shape[a] <= length(outer[a]) for a in 1:3) ||
                throw(ArgumentError("prescribed q shell dimensions exceed source intervals"))
        end
        coefficients = C._realize_shell(states, outer, shape, bundles, overlaps, 1e-10, 1e-14)
        append_block!(:shell, indices, states, coefficients)
    end
    function slab!(piece)
        indices, states, coefficients = C._terminal_compact_thin_slab_block(piece.box, piece.axis, outer_count, bundles)
        C._check_orthonormal(states, coefficients, overlaps, 1e-10, piece.role)
        append_block!(:outer, indices, states, coefficients)
    end
    CartesianShellification._collinear_terminal_geometry(
        direct!, shell!, slab!, axes, z, core_side, outer_count)
    return C.CartesianTerminalBasisRealization(blocks, last(last(blocks).column_range), 0.0)
end

function _matched_h4_terminal_bases(a, b; ns, expansion::CoulombGaussianExpansion, padding=10.0)
    ns isa Integer && !(ns isa Bool) && 3 <= ns < typemax(Int) ||
        throw(ArgumentError("rectangle ns must be an integer >= 3, not Bool"))
    ns = Int(ns)
    ax, by = _cartesian_base_positive(a, "a")/2, _cartesian_base_positive(b, "b")/2
    padding = _cartesian_base_positive(padding, "padding")
    min(ax, by) > 0 || throw(ArgumentError("rectangle half sides must be positive"))
    nuclei = [(x, y, 0.0) for x in (-ax, ax) for y in (-by, by)]
    axes, bundles = @timeg "rectangle parent" begin
        parent_axes = ntuple(3) do j
            reach = (ax, by, 0.0)[j] + padding
            _axis_for_nuclei(getindex.(nuclei, j), ones(4), -reach, reach; core_spacing = _default_core_spacing(1.0, ns), tail_spacing = 2.8)
        end
        parent_axes, _CartesianNestedAxisBundles3D(map(axis -> _parent_axis_bundle(axis, expansion), parent_axes)...)
    end
    C = CartesianFinalBasisRealization
    labels = (:x, :y, :z)
    pgdg = map(axis -> _nested_axis_pgdg(bundles, axis), labels)
    overlaps = map(axis -> axis.overlap, pgdg)
    pqs, wl = C.CartesianTerminalBasisBlock[], C.CartesianTerminalBasisBlock[]
    dims = length.(axes)
    nextcol(blocks) = isempty(blocks) ? 1 : last(last(blocks).column_range) + 1
    function direct!(kind, box, excluded)
        indices, states = C._box_sites(box, dims, excluded)
        isempty(indices) && return
        key = Symbol(kind, "_", length(pqs)+1)
        C._append_direct!(pqs, key, indices, states, bundles, overlaps, nextcol(pqs), 1e-10)
        push!(wl, last(pqs))
    end
    function shell!(outer, inner, merged)
        shape = @timeg "rectangle selector" begin
            limits = any(merged) ? _angle_limits(nuclei, bundles, outer, ns, 1.4) : nothing
            ntuple(j -> merged[j] ? 2 + _functions_along_edge(nuclei, bundles, j, inner[j], outer, limits, ns - 2) : ns, 3)
        end
        all(shape .<= length.(outer)) || throw(ArgumentError("rectangle shell counts exceed source"))
        indices, states = C._box_sites(outer, dims, (inner,))
        key = Symbol("shell_", length(pqs)+1)
        n = prod(shape) - prod(shape .- 2)
        @timeg "rectangle PQS realization" begin
            coefficients = C._realize_shell(states, outer, shape, bundles, overlaps, 1e-10, 1e-14)
            C._push_block!(pqs, key, indices, states, coefficients, nextcol(pqs))
        end
        @timeg "rectangle WL realization" begin
            coefficients = zeros(length(indices), n)
            col = 0
            for piece in C._wl_shell_boxes(outer, inner)
                rows, _, c = C._wl_piece(piece, shape, bundles)
                coefficients[searchsortedfirst.(Ref(indices), rows), col .+ Base.axes(c, 2)] .= c
                col += size(c, 2)
            end
            col == n || throw(ArgumentError("rectangle WL shell rank mismatch"))
            C._canonicalize!(coefficients, states, bundles, 1e-14)
            C._check_orthonormal(states, coefficients, overlaps, 1e-10, "a White–Lindsey shell")
            C._push_block!(wl, key, indices, states, coefficients, nextcol(wl))
        end
        @debug "Rectangle shell" outer shape n
    end
    function exterior!(box, middle)
        @timeg "rectangle exterior realization" begin
            all(!middle[j] || length(box[j]) >= ns for j in 1:3) ||
                throw(ArgumentError("rectangle exterior counts exceed source"))
            factors = ntuple(j -> middle[j] ? C._axis_functions(bundles, j, box[j], ns) :
                Matrix{Float64}(I, length(box[j]), length(box[j])), 3)
            indices, states = C._box_sites(box, dims)
            c = C._canonicalize!(kron(factors...), states, bundles, 1e-14)
            C._check_orthonormal(states, c, overlaps, 1e-10, "the outer part of a rectangle")
            C._push_block!(pqs, Symbol("outer_", length(pqs)+1), indices, states, c, nextcol(pqs))
            push!(wl, last(pqs))
        end
    end
    @timeg "rectangle partition and realization" CartesianShellification._h4_rectangle_geometry(
        direct!, shell!, exterior!, centers.(axes), (ax, by), isodd(ns) ? ns : ns+1)
    return (; axes, bundles, pqs=C.CartesianTerminalBasisRealization(pqs, nextcol(pqs)-1, 0.0),
        wl=C.CartesianTerminalBasisRealization(wl, nextcol(wl)-1, 0.0))
end

# What a Cartesian basis can tell about its functions, and its matrix for any potential.
#
# Every call that makes a basis stores it in its own way. Here each gets the same form: products X_i(x) Y_j(y) Z_k(z) of
# lattice functions, combinations of such products in blocks (one for each box or shell), and Gaussians. A residual Gaussian
# is a combination of all of these.
struct _CartesianFunctions
    axes::Vector{NamedTuple}        # for x, y and z: (; primitives, coefficients, mapping, centers, step) of the lattice functions
    blocks::Vector{NamedTuple}      # (; states, coefficients, count), with `I` for the products themselves
    orbitals::Vector{CartesianGaussianShellOrbitalRepresentation3D}
    residual::Matrix{Float64}       # a column for each residual Gaussian: first the blocks, then the Gaussians
    kept::AbstractVector{Int}       # which functions of the blocks belong to the basis
end

# What the functions of this file take. A Hamiltonian is refused with a hint.
const _CartesianBasis = Union{_CartesianResidualGTOMWGSystem,_CartesianCollinearWorkingBasis,CartesianBasisRepresentation3D,
    OrdinaryCartesianOperators3D,CartesianIDAHamiltonian,NamedTuple}

# The mapping makes the lattice even. This is the distance between its functions there.
_lattice_step(mapping, centers) = (uofx(mapping, last(centers)) - uofx(mapping, first(centers))) / (length(centers) - 1)

_function_block(states, ::Nothing) = (; states, coefficients = LinearAlgebra.I, count = length(states))
_function_block(states, coefficients) = (; states, coefficients, count = size(coefficients, 2))

function _cartesian_functions(basis::_CartesianCollinearWorkingBasis;
        orbitals = CartesianGaussianShellOrbitalRepresentation3D[], residual = zeros(basis.terminal_basis.final_dimension, 0),
        kept = 1:basis.terminal_basis.final_dimension)
    axes = map([:x, :y, :z]) do axis
        lattice = _nested_axis_pgdg(basis.parent_axis_bundles, axis)
        layer = lattice.auxiliary_layer
        (; primitives = primitive_set(layer), coefficients = Matrix(stencil_matrix(layer)),
            mapping = mapping(lattice.basis), lattice.centers, step = _lattice_step(mapping(lattice.basis), lattice.centers))
    end
    blocks = [_function_block(block.support_states, block.coefficients) for block in basis.terminal_basis.blocks]
    return _CartesianFunctions(axes, blocks, orbitals, residual, kept)
end

_cartesian_functions(system::_CartesianResidualGTOMWGSystem) = _cartesian_functions(
    _CartesianCollinearWorkingBasis(system.terminal_basis, system.parent_axis_bundles);
    system.supplement.orbitals, residual = [system.residual.T_G; system.residual.T_A], system.kept)

_cartesian_functions(base::NamedTuple) = _cartesian_functions(_working_basis(base); kept = _kept_gausslets(base))

function _working_basis(base::NamedTuple)
    haskey(base, :terminal_basis) && haskey(base, :parent) ||
        throw(ArgumentError("this named tuple does not come from cartesian_base_working_basis"))
    return _CartesianCollinearWorkingBasis(base.terminal_basis, base.parent.parent_axis_bundle_object)
end

_cartesian_functions(::CartesianIDAHamiltonian) = throw(ArgumentError("a Hamiltonian does not know its functions. Pass the " *
    "basis, the result of cartesian_base_working_basis, cartesian_residual_gto_mwg_system or cartesian_collinear_working_basis"))

# A representation that was put together or changed by hand can contradict itself. Each part is used once, so the rest would be ignored in silence.
function _check_representation(representation)
    lattice, (; orbitals), map_all = _cartesian_raw_components(representation)
    (; coefficient_matrix, support_indices, support_states, metadata) = lattice
    n, rows = metadata.final_dimension, prod(metadata.parent_axis_counts)
    fits = if lattice.contraction_kind == :identity
        n == rows && (isnothing(support_indices) || support_indices == 1:rows) &&
            (isnothing(support_states) || support_states == _cartesian_product_states(metadata.parent_axis_counts)) &&
            (isnothing(coefficient_matrix) || size(coefficient_matrix) == (n, n) && isdiag(coefficient_matrix) && all(isone, diag(coefficient_matrix)))
    else
        size(coefficient_matrix) == (rows, n) && isnothing(support_indices) == isnothing(support_states) && (isnothing(support_indices) || allunique(support_indices) &&
            support_states == _cartesian_product_states(metadata.parent_axis_counts)[support_indices] && iszero(coefficient_matrix[setdiff(1:rows, support_indices), :]))
    end
    fits && (map_all === LinearAlgebra.I || size(map_all) == (n + length(orbitals), representation.metadata.final_dimension)) || throw(ArgumentError("the coefficients of this basis do not fit its lattice, its number of functions, or the list of rows that are not zero"))
    map_all === LinearAlgebra.I || size(map_all, 2) >= n && view(map_all, :, 1:n) == view(1.0LinearAlgebra.I(size(map_all, 1)), :, 1:n) || throw(ArgumentError(
        "the first $n functions of this basis must be those of its lattice, without a change of sign"))
    numbers = Any[axis.coefficient_matrix for axis in values(lattice.axis_representations)]
    isnothing(coefficient_matrix) || push!(numbers, coefficient_matrix)
    map_all === LinearAlgebra.I || push!(numbers, map_all)
    all(values -> all(isfinite, values), numbers) && all(g -> all(isfinite, g.coefficients) && all(isfinite, g.exponents) && all(isfinite, g.center), orbitals) ||
        throw(ArgumentError("the coefficients of this basis and its Gaussians must be finite numbers"))
end

function _cartesian_functions(basis)
    representation = _gto_working_representation(basis)
    _check_representation(representation)
    raw = _cartesian_raw_components(representation)
    axes = map([:x, :y, :z]) do axis
        lattice = raw.gausslets.axis_representations[axis]
        (; mapping_value, center_data) = lattice.metadata
        (; primitives = lattice.primitive_set, coefficients = lattice.coefficient_matrix,
            mapping = mapping_value, centers = center_data, step = _lattice_step(mapping_value, center_data))
    end
    parent = _cartesian_parent_state_basis(raw.gausslets)
    # A full lattice in small blocks, one for each row along z, because each block gets a full table of its products.
    blocks = isnothing(parent.coefficients) ? [_function_block(row, nothing) for row in Iterators.partition(parent.states, length(axes[3].centers))] :
        [_function_block(parent.states, parent.coefficients)]
    n, map_all = raw.gausslets.metadata.final_dimension, raw.raw_to_final
    map_all === LinearAlgebra.I && return _CartesianFunctions(axes, blocks, raw.gaussians.orbitals, zeros(n, 0), 1:n)
    return _CartesianFunctions(axes, blocks, raw.gaussians.orbitals, map_all[:, (n + 1):end], 1:n)
end

# The factors of all functions along axis a at some points: of the lattice functions, and of the primitives of each Gaussian.
function _factors(functions, a, points)
    axis = functions.axes[a]
    gaussians = [[_qwrg_atomic_shell_prefactor(exponent, g.angular_powers[a]) * (x - g.center[a])^g.angular_powers[a] *
        exp(-exponent * (x - g.center[a])^2) for x in points, exponent in g.exponents] for g in functions.orbitals]
    return (; lattice = _primitive_sample_matrix(axis.primitives, points) * axis.coefficients, gaussians)
end

"""
    evaluate_basis(basis, points)

Values of the functions of a Cartesian basis at any `points`, a matrix with x, y and z in each row, in bohr. The result has one row
for each point and one column for each function. The functions are orthonormal and stand in the same order as in the Hamiltonian.

`basis` comes from `cartesian_base_working_basis`, `cartesian_residual_gto_mwg_system` or `cartesian_collinear_working_basis`,
or from an older call that `basis_representation` accepts. The same holds for [`position_matrices`](@ref),
[`potential_matrix`](@ref), [`gausslet_range`](@ref), `centers` and `integral_weights`. (A one-dimensional `MappedUniformBasis` stands
here for all products of three of its functions, but `centers` and `integral_weights` give the numbers of its own functions.)

```julia
hydrogen = (; atom_symbols = ["H"], nuclear_charges = [1.0],
            atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
atom = cartesian_residual_gto_mwg_system(hydrogen; basis = (; q = 5, core_spacing = 0.3, radius = 6.0),
                                         supplement = (; basis_by_center = ["cc-pVTZ"], lmax = 1))
values = evaluate_basis(atom, [0.0 0.0 0.0; 0.0 0.0 1.0])      # at the nucleus, and 1 bohr from it
gausslets = gausslet_range(atom)                               # the functions after these are residual Gaussians
places, integrals = centers(atom)[gausslets, :], integral_weights(atom)[gausslets]
# Each gausslet acts like a point of a grid. This is the integral of exp(-r²): 5.571, and exactly it is π^1.5 = 5.568.
sum(integrals[i]^2 * exp(-sum(abs2, places[i, :])) for i in gausslets)
```
"""
evaluate_basis(basis::_CartesianBasis, point::AbstractVector{<:Real}) =
    throw(ArgumentError("points is a matrix with x, y and z in each row. For one point write [x y z], without commas"))

function evaluate_basis(basis, points::AbstractMatrix{<:Real})
    size(points, 2) == 3 || throw(ArgumentError("points needs three columns, x, y and z"))
    functions = _cartesian_functions(basis)
    parts = map(Iterators.partition(axes(points, 1), 500)) do rows
        x, y, z = [_factors(functions, a, Float64.(points[rows, a])) for a in 1:3]
        blocks = [[x.lattice[p, i] * y.lattice[p, j] * z.lattice[p, k] for p in eachindex(rows), (i, j, k) in block.states] *
            block.coefficients for block in functions.blocks]
        gaussians = [(gx .* gy .* gz) * g.coefficients
            for (gx, gy, gz, g) in zip(x.gaussians, y.gaussians, z.gaussians, functions.orbitals)]
        raw = reduce(hcat, [blocks; gaussians])
        [raw[:, functions.kept] raw * functions.residual]
    end
    return reduce(vcat, parts; init = zeros(0, length(functions.kept) + size(functions.residual, 2)))
end

"""
    gausslet_range(basis)

The numbers of those functions of a Cartesian basis that are gausslets or combinations of gausslets. The functions after them
are residual Gaussians.
"""
gausslet_range(basis) = 1:length(_cartesian_functions(basis).kept)

# A set of functions as arrays: the coefficients of the products at [k, j, i, function], cut to the lattice functions that
# occur (`ranges`), and those of the Gaussians at [Gaussian, function]. `parts` holds pairs of states and coefficients.
function _function_set(parts, gaussians)
    ranges = [UnitRange(extrema(state[a] for (states, _) in parts for state in states)...) for a in (3, 2, 1)]
    products = zeros(length.(ranges)..., size(gaussians, 2))
    for (states, coefficients) in parts, (row, (i, j, k)) in enumerate(states)
        products[k - first(ranges[1]) + 1, j - first(ranges[2]) + 1, i - first(ranges[3]) + 1, :] .+= view(coefficients, row, :)
    end
    return (; ranges, products, gaussians)
end

# The set of those combinations of all blocks and Gaussians that the columns of `raw` give.
function _combined_set(functions, raw)
    stops = cumsum(block.count for block in functions.blocks)
    parts = [(block.states, block.coefficients * raw[(stop - block.count + 1):stop, :]) for (block, stop) in zip(functions.blocks, stops)]
    return _function_set(parts, raw[(last(stops) + 1):end, :])
end

# All final functions: a set for each block that keeps any, and a last one for the residual Gaussians.
function _final_sets(functions)
    stops = cumsum(block.count for block in functions.blocks)
    sets = map(functions.blocks, stops) do block, stop
        columns = [i - stop + block.count for i in functions.kept if stop - block.count < i <= stop]
        unit = Matrix(1.0LinearAlgebra.I, block.count, block.count)[:, columns]
        _function_set([(block.states, block.coefficients * unit)], zeros(length(functions.orbitals), length(columns)))
    end
    filter!(set -> size(set.products, 4) > 0, sets)
    return isempty(functions.residual) ? sets : [sets; _combined_set(functions, functions.residual)]
end

# The mean position of each function of a terminal basis, with x, y and z in each row.
function _mean_positions(terminal_basis, bundles)
    columns = map(terminal_basis.blocks) do block
        (; states, coefficients, count) = _function_block(block.support_states, block.coefficients)
        set = _function_set([(states, coefficients * Matrix(1.0LinearAlgebra.I, count, count))], zeros(0, count))
        map(((3, :x), (2, :y), (1, :z))) do (axis, name)
            position = _nested_axis_pgdg(bundles, name).position[set.ranges[axis], set.ranges[axis]]
            vec(sum(set.products .* _along_axis(set.products, axis, position); dims = (1, 2, 3)))
        end
    end
    return reduce(vcat, [reduce(hcat, column) for column in columns])
end

# An array in the memory of the last one with this name. The integrals over many boxes use it, because new memory for each box
# would take longer than the sums. It is not set to zero, and it is lost when the next array with the same name is made. Without such
# memory the array is new.
_work(memory, name) = (sizes...) -> reshape(view(resize!(get!(() -> Float64[], memory, name), prod(sizes)), :), sizes)
_work(::Nothing, name) = zeros

# Multiplies an array by a matrix along one of its axes. The second form writes the result into `product` or adds it to what is there.
_along_axis(array, axis, matrix, new = zeros) =
    _along_axis!(new(size(array)[1:(axis - 1)]..., size(matrix, 1), size(array)[(axis + 1):end]...), array, axis, matrix, false)
function _along_axis!(product, array, axis, matrix, add = true)
    before, after = prod(size(array)[1:(axis - 1)]), prod(size(array)[(axis + 1):end])
    if axis == 1
        mul!(reshape(product, size(product, 1), after), matrix, reshape(array, size(array, 1), after), true, add)
    else
        source, target = reshape(array, before, size(array, axis), after), reshape(product, before, size(product, axis), after)
        for s in 1:after
            mul!(view(target, :, :, s), view(source, :, :, s), transpose(matrix), true, add)
        end
    end
    return product
end

# The Gaussians on a grid, with a column for each. The number of the point runs fastest along z, then along y.
function _gaussians_on_grid(functions, factors, memory = nothing)
    nx, ny, nz = [size(factor.lattice, 1) for factor in factors]
    columns = _work(memory, :gaussians)(nz * ny, nx, length(functions.orbitals))
    for (g, orbital) in enumerate(functions.orbitals)
        x, y, z = [factor.gaussians[g] for factor in factors]
        zy = reshape(reshape(z, nz, 1, :) .* reshape(y, 1, ny, :), nz * ny, :)
        mul!(view(columns, :, :, g), zy, orbital.coefficients .* transpose(x))
    end
    return reshape(columns, nz * ny * nx, :)
end

# A set of functions on a grid, as an array [z, y, x, function].
function _on_grid(set, factors, gaussians, memory = nothing)
    x, y, z = [factors[a].lattice[:, range] for (a, range) in zip(1:3, reverse(set.ranges))]
    over_y = _along_axis(_along_axis(set.products, 3, x, _work(memory, :over_x)), 2, y, _work(memory, :over_y))
    values = _along_axis(over_y, 1, z, _work(memory, :values))
    iszero(set.gaussians) || mul!(reshape(values, :, size(values, 4)), gaussians, set.gaussians, 1.0, 1.0)
    return values
end

# Where the functions of each set stand in the basis.
function _set_ranges(sets)
    stops = cumsum(size(set.products, 4) for set in sets)
    return [(stop - size(set.products, 4) + 1):stop for (set, stop) in zip(sets, stops)]
end

# The matrix between two bases, or between all functions of one if both are the same object. For each set on the right, `integrals`
# gives the integrals of its functions with all products of the left basis, at [k, j, i, function], and with its Gaussians, at
# [Gaussian, function]. The latter count only for the residual Gaussians.
function _matrix_from_integrals(left, right, integrals)
    rows, columns = _set_ranges(left), _set_ranges(right)
    matrix = zeros(last(last(rows)), last(last(columns)))
    for (s, sums) in enumerate(integrals), (l, set) in enumerate(left)
        left === right && l > s && continue
        part = transpose(reshape(set.products, :, length(rows[l]))) *
            reshape(sums.products[set.ranges..., :], :, length(columns[s]))
        iszero(set.gaussians) || mul!(part, transpose(set.gaussians), sums.gaussians, 1.0, 1.0)
        matrix[rows[l], columns[s]] = part
    end
    return left === right ? Matrix(Symmetric(matrix)) : matrix
end

function _axis_extents(functions, a)
    gaussians = [_gaussian_extent(exponent, g.center[a]) for g in functions.orbitals for exponent in g.exponents]
    return [_primitive_extents(functions.axes[a].primitives); gaussians]
end

# All factors along axis a at some points. The lattice functions come first, then the primitives of all Gaussians.
function _all_factors(functions, a, points)
    factors = _factors(functions, a, points)
    return reduce(hcat, [[factors.lattice]; factors.gaussians])
end

# Integrals over one axis of all factors with 1, and of all their products with 1 and with x.
function _axis_integrals(functions, a)
    integrals, overlap, position = _converged_integrals(_axis_extents(functions, a), "integral along one axis") do points, weights
        values = _all_factors(functions, a, points)
        (transpose(values) * weights, transpose(values) * (weights .* values), transpose(values) * (weights .* points .* values))
    end
    return (; integrals, overlap, position)
end

# The overlaps along one axis between the factors of two bases.
function _axis_overlap(left, right, a)
    extents = [_axis_extents(left, a); _axis_extents(right, a)]
    return only(_converged_integrals(extents, "overlap along one axis") do points, weights
        (transpose(_all_factors(left, a, points)) * (weights .* _all_factors(right, a, points)),)
    end)
end

# The columns of such a table in the form that `_factors` gives, and where the primitives of each Gaussian stand in it.
function _primitive_columns(functions, a)
    stops = size(functions.axes[a].coefficients, 2) .+ cumsum(length(g.exponents) for g in functions.orbitals)
    return [(stop - length(g.exponents) + 1):stop for (g, stop) in zip(functions.orbitals, stops)]
end
_table_factors(functions, a, table) = (; lattice = table[:, 1:size(functions.axes[a].coefficients, 2)],
    gaussians = [table[:, columns] for columns in _primitive_columns(functions, a)])

# The matrix of a product of three operators, one for each axis, from their tables: between the sets of two bases, or of one.
function _product_matrix(left, left_sets, right, right_sets, tables)
    left_counts, right_counts = [[size(axis.coefficients, 2) for axis in functions.axes] for functions in (left, right)]
    factors = [_table_factors(right, a, tables[a][1:left_counts[a], :]) for a in 1:3]
    right_gaussians = _gaussians_on_grid(right, factors)
    left_gaussians = left === right ? right_gaussians :
        _gaussians_on_grid(left, [_table_factors(left, a, transpose(tables[a][:, 1:right_counts[a]])) for a in 1:3])
    rows, columns = [[_primitive_columns(functions, a) for a in 1:3] for functions in (left, right)]
    between = Float64[dot(g.coefficients, .*([tables[a][rows[a][m], columns[a][n]] for a in 1:3]...), h.coefficients)
        for (m, g) in enumerate(left.orbitals), (n, h) in enumerate(right.orbitals)]
    integrals = (begin
        near = reshape(left_gaussians, reverse(right_counts)..., :)[set.ranges..., :]
        products = reshape(set.products, :, size(set.products, 4))
        gaussians = transpose(reshape(near, size(products, 1), :)) * products + between * set.gaussians
        (; products = _on_grid(set, factors, right_gaussians), gaussians)
    end for set in right_sets)
    return _matrix_from_integrals(left_sets, right_sets, integrals)
end

"""
    position_matrices(basis)

The matrices of x, y and z between the functions of a Cartesian basis, as `(; x, y, z)`.
"""
function position_matrices(basis)
    functions = _cartesian_functions(basis)
    sets, axes = _final_sets(functions), [_axis_integrals(functions, a) for a in 1:3]
    return map((; x = 1, y = 2, z = 3)) do direction
        _product_matrix(functions, sets, functions, sets, [a == direction ? axes[a].position : axes[a].overlap for a in 1:3])
    end
end

"""
    cross_overlap(left, right)

The overlaps `<left|right>` between the functions of two Cartesian bases, with a row for each function of `left` and a column for each of `right`.
The two may differ in everything: the lattice, the shells, the places of the nuclei and the added Gaussians. [`evaluate_basis`](@ref) says what a
basis is here, but a one-dimensional one is not taken. [`transfer_orbitals`](@ref) uses these overlaps to carry orbitals from one basis to the other.
"""
function cross_overlap(left::_CartesianBasis, right::_CartesianBasis)
    a, b = _cartesian_functions(left), _cartesian_functions(right)
    return _product_matrix(a, _final_sets(a), b, _final_sets(b), [_axis_overlap(a, b, axis) for axis in 1:3])
end

# A function that takes orbitals from the basis `right` to `left`, without the matrix between the two bases.
function _orbital_transfer(left, right)
    a, b = _cartesian_functions(left), _cartesian_functions(right)
    sets, tables = _final_sets(a), [_axis_overlap(a, b, axis) for axis in 1:3]
    gausslets = length(b.kept)
    return function (orbitals)
        size(orbitals, 1) == gausslets + size(b.residual, 2) || throw(DimensionMismatch(
            "the orbitals have $(size(orbitals, 1)) coefficients, the basis has $(gausslets + size(b.residual, 2)) functions"))
        isempty(orbitals) && return zeros(sum(size(set.products, 4) for set in sets), 0)
        raw = b.residual * orbitals[(gausslets + 1):end, :]
        raw[b.kept, :] += orbitals[1:gausslets, :]
        return _product_matrix(a, sets, b, [_combined_set(b, raw)], tables)
    end
end

"""
    centers(basis)

For a Cartesian basis: the mean position `⟨φ_f|r|φ_f⟩` of each function, with x, y and z in each row.
"""
centers(basis::_CartesianBasis) = reduce(hcat, [diag(matrix) for matrix in position_matrices(basis)])

"""
    integral_weights(basis)

For a Cartesian basis: the integral `∫ φ_f d³r` of each function. The interaction between gausslets is divided by two such
integrals. A residual Gaussian enters it as another Gaussian, and the integral of that one takes this place. The squares of the two have the
same center and the same widths. So the integral is the product of (8πσ²)^(1/4) over x, y and z, where σ² is the variance of the residual
Gaussian in that direction.
"""
function integral_weights(basis::_CartesianBasis)
    functions = _cartesian_functions(basis)
    factors = [_table_factors(functions, a, transpose(_axis_integrals(functions, a).integrals)) for a in 1:3]
    gaussians = _gaussians_on_grid(functions, factors)
    return reduce(vcat, [vec(_on_grid(set, factors, gaussians)) for set in _final_sets(functions)])
end

# Places on an axis are counted in lattice steps.
_place(axis, x) = uofx(axis.mapping, x) / axis.step
_coordinate(axis, place) = xofu(axis.mapping, axis.step * place)

# Points and weights along axis a between two places: Gauss-Legendre points, mapped so that they lie more evenly. This many
# integrate the product of two lattice functions to about 1e-9.
_point_count(steps) = 2ceil(Int, 8 + 2.35steps)
function _box_points(functions, a, (lower, upper), extra)
    count, axis = _point_count(upper - lower) + extra, functions.axes[a]
    nodes, weights = _radial_gauss_legendre(count)
    c = 1 / cosh(11.5 / count)
    points = [_coordinate(axis, (lower + upper) / 2 + (upper - lower) / 2 * asin(c * node) / asin(c)) for node in nodes]
    lengths = (upper - lower) / 2 * c / asin(c) .* weights ./ sqrt.(1 .- (c .* nodes) .^ 2)
    return points, axis.step .* lengths ./ [dudx(axis.mapping, x) for x in points]
end

# `grids` holds the functions, the potential, work arrays, and what is used more than once: the grids along the axes and averaged potentials.

# A grid along axis a between two places: points, weights, and the factors of all functions times the roots of the weights. Many boxes
# share such a grid, so it is made once.
_axis_grid(grids, a, ends, extra = 0) = get!(grids.saved, (a, ends, extra)) do
    points, weights = _box_points(grids.functions, a, ends, extra)
    factors = _factors(grids.functions, a, points)
    (; points, weights, lattice = sqrt.(weights) .* factors.lattice, gaussians = [sqrt.(weights) .* table for table in factors.gaussians])
end

# The grids of a box along x, y and z, and the potential at [z, y, x].
function _box_grid(grids, box, extra = 0)
    axes = [_axis_grid(grids, a, box.places[a], extra) for a in 1:3]
    points = [axis.points for axis in axes]
    box.averaged || return axes, _potential_values!(_work(grids.memory, :potential)(reverse(length.(points))...), grids.potential, points)
    ends = Tuple(_coordinate.(Ref(grids.functions.axes[a]), box.places[a]) for a in 1:3)
    return axes, get!(() -> _averaged_potential(grids.potential, axes, ends), grids.saved, (ends, extra))
end

# The functions of a set on the grid of a box, as an array [z, y, x, function], and the same times the potential.
function _on_box(grids, set, box, extra = 0)
    factors, potential = _box_grid(grids, box, extra)
    values = _on_grid(set, factors, _gaussians_on_grid(grids.functions, factors, grids.memory), grids.memory)
    weighted = _work(grids.memory, :weighted)(size(values)...)
    weighted .= potential .* values
    return values, weighted
end

function _potential_value(potential, x, y, z)
    value = Float64(potential(x, y, z))
    isfinite(value) || throw(ArgumentError("the potential is $value at ($x, $y, $z)"))
    return value
end
_potential_values!(values, potential, (x, y, z)) =
    (values .= _potential_value.(Ref(potential), reshape(x, 1, 1, :), transpose(y), z))

# The potential in a box, averaged around each point so that the sum over the points gives the integral of the potential times
# any product of the functions, as far as that product is a polynomial there. So only the potential needs smaller boxes.
function _averaged_potential(potential, grids, ends)
    nodes, node_weights = _radial_gauss_legendre(14)
    # The integrals over a smaller box of the potential times the polynomials that are 1 at one point and 0 at the others.
    function integrals(ends)
        points = [(lower + upper) / 2 .+ (upper - lower) / 2 .* nodes for (lower, upper) in ends]
        sums = _potential_values!(zeros(14, 14, 14), potential, points)
        for (axis, a) in ((1, 3), (2, 2), (3, 1))
            known, (lower, upper) = grids[a].points, ends[a]
            polynomials = [prod((x - other) / (point - other) for other in known if other != point) for point in known, x in points[a]]
            sums = _along_axis(sums, axis, polynomials .* transpose((upper - lower) / 2 .* node_weights))
        end
        return sums
    end
    waiting = [(ends, integrals(ends))]
    limit, total, halvings = 1.0e-11 * norm(waiting[1][2], 1), zero(waiting[1][2]), 0
    while !isempty(waiting)
        ends, coarse = pop!(waiting)
        parts = [(half, integrals(half)) for half in _halves(ends)]
        fine = sum(last, parts)
        # −1/r needs about 150 halvings, and 1/r² about 300.
        (halvings += 1) <= 2_000 || throw(ArgumentError("the potential changes too fast near $(sum.(ends) ./ 2). Use a " *
            "smoother one. For a kink a larger tolerance helps too"))
        norm(fine - coarse, 1) <= limit ? (total += fine) : append!(waiting, parts)
    end
    x, y, z = [grid.weights for grid in grids]
    return total ./ (z .* reshape(y, 1, :) .* reshape(x, 1, 1, :))
end

# How many lattice steps the boxes must go beyond the last centers. Eight are enough for most potentials, since only about 3e-11
# of the square of a lattice function lies farther out. A potential that grows outward, like x², needs more. What the boxes leave
# out is at most the sum of |U| times the squares of all lattice functions, taken here over cells that are one step long.
function _steps_beyond(functions, potential, tolerance)
    cells = map(1:3, functions.axes) do a, axis
        low, high = _place.(Ref(axis), extrema(axis.centers))
        map(range(low - 16, high + 15; length = round(Int, high - low) + 32)) do lower
            points, weights = _box_points(functions, a, (lower, lower + 1), 0)
            squares = dot(weights, sum(abs2, _factors(functions, a, points).lattice; dims = 2))
            # A place that is not quite the middle, where a potential can be singular by symmetry.
            (; steps = round(Int, max(low - lower - 1, lower - high)), place = _coordinate(axis, lower + 0.47), squares)
        end
    end
    left_out = _left_out(potential, cells...)
    beyond = findfirst(steps -> sum(left_out[steps:end]) <= tolerance / 10, 8:15)
    beyond === nothing && throw(ArgumentError("the potential grows too fast: 15 lattice steps beyond the last centers it is " *
        "still felt by the functions. If the potential is large everywhere, a larger tolerance helps"))
    return beyond + 7
end

# The sum over the cells that begin 1, 2, ... 15 steps beyond the last centers. Only those from 8 on are needed.
function _left_out(potential, cells_x, cells_y, cells_z)
    sums = zeros(15)
    for x in cells_x, y in cells_y, z in cells_z
        steps = max(x.steps, y.steps, z.steps)
        steps < 8 && continue
        sums[steps] += abs(_potential_value(potential, x.place, y.place, z.place)) * x.squares * y.squares * z.squares
    end
    return sums
end

# Boxes that hold all functions, at most 14 lattice steps long, and shorter where a Gaussian is narrow.
function _first_boxes(functions, beyond)
    pieces = map(1:3, functions.axes) do a, axis
        reach = [(g.center[a], sqrt(23 / minimum(g.exponents))) for g in functions.orbitals]
        lower = minimum([_place(axis, first(axis.centers)) - beyond; [_place(axis, c - r) for (c, r) in reach]])
        upper = maximum([_place(axis, last(axis.centers)) + beyond; [_place(axis, c + r) for (c, r) in reach]])
        ends = range(lower, upper; length = 1 + ceil(Int, (upper - lower) / 14))
        collect(zip(ends[1:(end - 1)], ends[2:end]))
    end
    boxes = vec(collect(Iterators.product(pieces...)))
    while true
        coarse = [_misses_gaussian(functions, places) for places in boxes]
        any(coarse) || return [(; places, averaged = false) for places in boxes]
        boxes = [boxes[.!coarse]; reduce(vcat, _halves.(boxes[coarse]))]
    end
end

function _halves(box)
    halves = [(lower, (lower + upper) / 2, upper) for (lower, upper) in box]
    return vec([Tuple((halves[a][part[a]], halves[a][part[a] + 1]) for a in 1:3) for part in Iterators.product(1:2, 1:2, 1:2)])
end

# What to do where the error is too large. In a box of half a lattice step the functions are smooth, so averaging the potential
# may be enough there.
_is_short(box) = all(upper - lower <= 0.5 for (lower, upper) in box.places)
_refined(box) = _is_short(box) && !box.averaged ? [(; box.places, averaged = true)] :
    [(; places, averaged = false) for places in _halves(box.places)]

# Is there a primitive Gaussian in the box that is too narrow for the points around it?
function _misses_gaussian(functions, places)
    ends = [_coordinate.(Ref(functions.axes[a]), places[a]) for a in 1:3]
    return any(functions.orbitals) do g
        nearest = clamp.(g.center, first.(ends), last.(ends))
        spacing = maximum(1:3) do a
            lower, upper = places[a]
            (upper - lower) / _point_count(upper - lower) * functions.axes[a].step / dudx(functions.axes[a].mapping, nearest[a])
        end
        distance2 = sum(abs2, nearest .- g.center)
        any(exponent -> exponent * distance2 < 14 && spacing * sqrt(exponent) > 0.6, g.exponents)
    end
end

"""
    potential_matrix(basis, potential; tolerance = 1.0e-7)

The matrix `∫ φ_f(r) U(r) φ_g(r) d³r` of a potential U between the functions of a Cartesian basis, where `potential(x, y, z)`
returns U in hartree at a point in bohr. The functions stand in the same order as in the Hamiltonian, so you can add the two matrices.

The integrals are done numerically in boxes. A box is halved until the estimated error of the whole matrix (the root of the sum
of its squares) is below `tolerance`, or below 1e-11 of what the boxes give, added without their signs, if that is more. So U can be singular at a point, like −1/r at
a nucleus. If U changes too fast, the call stops and says where. The estimate is not a bound. For a weak point charge the true error came out five times as large as `tolerance`.

Two things can go wrong without a message. Where U jumps, the error can be ten times `tolerance` or more, so make the jump smooth.
And a feature that is ten times narrower than the distance between the lattice functions around it can be missed.

The functions reach beyond the box in which their centers lie. So U must have a value there too, up to 16 lattice steps beyond
the last centers, which can be 150 bohr or more from the nuclei.

With 1,500 functions the call takes 7 to 20 seconds. U is evaluated at tens of millions of points. So write it as a function that uses
only its arguments and constants. With global variables that can change it takes many times longer. Each point where U is singular needs boxes of its own. For many point charges make
one matrix for every ten or twenty of them, and add these matrices.

```julia
hydrogen = (; atom_symbols = ["H"], nuclear_charges = [1.0],
            atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
basis = (; q = 3, core_spacing = 0.4, radius = 6.0)
base = cartesian_base_working_basis(hydrogen; basis)
trap = potential_matrix(base, (x, y, z) -> (x^2 + y^2 + z^2) / 2)
```
"""
function potential_matrix(basis, potential; tolerance::Real = 1.0e-7)
    tolerance > 0 || throw(ArgumentError("tolerance must be positive"))
    functions = _cartesian_functions(basis)
    all(axis -> length(axis.centers) > 1, functions.axes) ||
        throw(ArgumentError("the lattice of the basis needs at least two functions along each axis"))
    # Eight combinations of all functions with random signs. The errors of the integrals between them are as large as that of the
    # whole matrix, at a small part of the work.
    n = length(functions.kept)
    signs = [mod(i^2 * sqrt(p), 1) < 0.5 ? 1.0 : -1.0 for i in 1:(n + size(functions.residual, 2)), p in (2, 3, 5, 7, 11, 13, 17, 19)]
    combinations = functions.residual * signs[(n + 1):end, :]
    combinations[functions.kept, :] .+= signs[1:n, :]
    trial = _combined_set(functions, combinations)
    grids = (; functions, potential, saved = Dict{Any,Any}(), memory = Dict{Symbol,Vector{Float64}}())
    function trial_integrals(box, extra)
        values, weighted = _on_box(grids, trial, box, extra)
        products = transpose(reshape(values, :, 8)) * reshape(weighted, :, 8)
        return [products[a, b] for a in 1:8 for b in 1:(a - 1)]
    end
    # The error and the size of what a box gives.
    function estimate(box)
        coarse, fine = trial_integrals(box, 0), trial_integrals(box, 6)
        return (norm(fine - coarse), norm(fine)) ./ sqrt(28)
    end

    boxes = _first_boxes(functions, _steps_beyond(functions, potential, tolerance))
    estimates = estimate.(boxes)
    boxes_before, total_before = 1, Inf
    # Rounding alone gives errors of about 3e-12 of the integrals.
    while (total = sum(first, estimates)) > (limit = max(tolerance, 1.0e-11 * sum(last, estimates)))
        errors = first.(estimates)
        # How many boxes it takes if the error goes on falling as in the last step. With a jump of U that would be billions.
        power = max(log(total_before / total) / log(length(boxes) / boxes_before), 0.0)
        if length(boxes) > 5_000 && length(boxes) * (total / limit)^(1 / power) > 20_000 + 20n
            x, y, z = [_coordinate(functions.axes[a], sum(boxes[argmax(errors)].places[a]) / 2) for a in 1:3]
            throw(ArgumentError("the potential changes too fast near ($x, $y, $z): with $(length(boxes)) boxes the estimated " *
                "error of the matrix is still $total. Use a smoother potential. For a kink a larger tolerance helps too"))
        end
        boxes_before, total_before = length(boxes), total
        order = sortperm(errors)
        kept = searchsortedlast(cumsum(errors[order]), limit / 2)
        refined = reduce(vcat, _refined.(boxes[order[(kept + 1):end]]))
        boxes, estimates = [boxes[order[1:kept]]; refined], [estimates[order[1:kept]]; estimate.(refined)]
    end

    return _matrix_on_grids(grids, boxes)
end

# The number of the pair of two functions on an axis. Pairs that differ in the order only have one number.
_pair(i, j) = i <= j ? j * (j - 1) ÷ 2 + i : _pair(j, i)
_pair_products(factor, pairs) = reduce(hcat, [factor[:, i] .* factor[:, j] for (i, j) in pairs])

# The matrix of a potential between the final functions, from the grids of all boxes.
#
# First come the integrals between products of lattice functions, in a table with a number for each pair along z, y and x. It is
# made for some pairs along x at a time, so that it takes at most 2 GB. Boxes with the same grids along y and z, and then those with
# the same one along z, are added before the sum over the next axis. The matrix is M + Mᵀ, where M has the pairs i ≤ i2 along x, and
# those with i = i2 by half.
function _matrix_on_grids(grids, boxes)
    (; functions) = grids
    sets = _final_sets(functions)
    columns = _set_ranges(sets)
    n = last(last(columns))
    matrix = zeros(n, n)
    nz, ny, nx = [size(axis.coefficients, 2) for axis in reverse(functions.axes)]
    z_pairs, y_pairs = [[(i, j) for j in 1:n for i in 1:j] for n in (nz, ny)]
    places = reshape([_pair(k, k2) + _pair(nz, nz) * (_pair(j, j2) - 1) for k in 1:nz, j in 1:ny, k2 in 1:nz, j2 in 1:ny], nz * ny, :)
    # The residual Gaussians, the last set, come separately.
    planes = [[_on_plane(set, LinearIndices((nz, ny)), i) for i in 1:nx] for set in sets[1:(end - !isempty(functions.residual))]]
    between = zeros(nz * ny, nz * ny)
    x_pairs = [(i, i2) for i in 1:nx for i2 in i:nx]
    for some in Iterators.partition(x_pairs, max(1, 250_000_000 ÷ (length(z_pairs) * length(y_pairs))))
        table = zeros(length(z_pairs), length(y_pairs), length(some))
        for (z, same_z) in _by_grid(grids, boxes, 3)
            over_y = fill!(_work(grids.memory, :over_y)(size(z, 1), length(y_pairs), length(some)), 0.0)
            for (y, same_yz) in _by_grid(grids, same_z, 2)
                over_x = fill!(_work(grids.memory, :over_x)(size(z, 1), size(y, 1), length(some)), 0.0)
                for box in same_yz
                    (x, _, _), potential = _box_grid(grids, box)
                    _along_axis!(over_x, potential, 3, transpose(_pair_products(x.lattice, some)))
                end
                _along_axis!(over_y, over_x, 2, transpose(_pair_products(y, y_pairs)))
            end
            _along_axis!(table, over_y, 1, transpose(_pair_products(z, z_pairs)))
        end
        for i in unique(first.(some))
            sums = zeros(nz * ny, n)
            for (p, (_, i2)) in enumerate(some)
                some[p][1] == i || continue
                slice = view(table, :, :, p)
                between .= (i == i2 ? 0.5 : 1.0) .* getindex.(Ref(slice), places)
                for (plane, column) in zip(planes, columns)
                    rows, coefficients = plane[i2]
                    mul!(view(sums, :, column), between[:, rows], coefficients, 1.0, 1.0)
                end
            end
            for (plane, column) in zip(planes, columns)
                rows, coefficients = plane[i]
                mul!(view(matrix, column, :), transpose(coefficients), sums[rows, :], 1.0, 1.0)
            end
        end
    end
    isempty(functions.residual) || _add_residual!(matrix, grids, sets, columns, boxes)
    return matrix + transpose(matrix)
end

# The boxes in groups with the same grid along axis a, and the lattice functions there.
_by_grid(grids, boxes, a) = [(_axis_grid(grids, a, ends).lattice, filter(box -> box.places[a] == ends, boxes))
    for ends in unique(box.places[a] for box in boxes)]

# The products that a set has in the plane i, as their numbers among all products there, and their coefficients.
function _on_plane(set, numbers, i)
    i in set.ranges[3] || return Int[], zeros(0, size(set.products, 4))
    coefficients = reshape(set.products[:, :, i - first(set.ranges[3]) + 1, :], :, size(set.products, 4))
    rows = findall(!iszero, vec(maximum(abs, coefficients; dims = 2)))
    return vec(numbers[set.ranges[1:2]...])[rows], coefficients[rows, :]
end

# Adds to M the columns of the last set, the residual Gaussians. Their values on the grid hold their lattice part too, because a residual
# Gaussian is a small difference of two large parts, and integrals of each part alone would lose digits.
function _add_residual!(matrix, grids, sets, columns, boxes)
    count = length(last(columns))
    near = zeros(reverse([size(axis.coefficients, 2) for axis in grids.functions.axes])..., count)
    between = zeros(count, count)
    for box in boxes
        values, weighted = _on_box(grids, last(sets), box)
        mul!(between, transpose(reshape(values, :, count)), reshape(weighted, :, count), 1.0, 1.0)
        x, y, z = [transpose(_axis_grid(grids, a, box.places[a]).lattice) for a in 1:3]
        over_y = _along_axis(_along_axis(weighted, 3, x, _work(grids.memory, :over_x)), 2, y, _work(grids.memory, :over_y))
        _along_axis!(near, over_y, 1, z)
    end
    for (set, rows) in zip(sets[1:(end - 1)], columns)
        matrix[rows, last(columns)] = transpose(reshape(set.products, :, length(rows))) * reshape(near[set.ranges..., :], :, count)
    end
    matrix[last(columns), last(columns)] = between / 2
    return matrix
end

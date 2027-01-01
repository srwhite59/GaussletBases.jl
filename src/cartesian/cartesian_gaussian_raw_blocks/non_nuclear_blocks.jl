# Matrices of the operators 1, -∇²/2, r and r² with the added Gaussians A: with the functions G of the lattice (GA) and among themselves (AA).
# Each matrix element is a product of a table for each axis, or the sum of three for the kinetic energy.
const _NON_NUCLEAR_TERMS = (:overlap, :kinetic, :position, :x2)

_for_each_term(f) = NamedTuple{_NON_NUCLEAR_TERMS}(map(f, _NON_NUCLEAR_TERMS))

_empty_non_nuclear_matrices(dims...) = _for_each_term(
    term -> term in (:overlap, :kinetic) ? zeros(Float64, dims...) : (; x = zeros(Float64, dims...), y = zeros(Float64, dims...), z = zeros(Float64, dims...)))

# Calls add!(matrix, terms) for each product of tables that belongs to a matrix. `terms` names the table of each axis.
function _each_non_nuclear_product(add!, matrices)
    add!(matrices.overlap, (:overlap, :overlap, :overlap))
    for axis in 1:3
        on_axis(term) = ntuple(a -> a == axis ? term : :overlap, 3)
        add!(matrices.kinetic, on_axis(:kinetic))
        add!(matrices.position[axis], on_axis(:position))
        add!(matrices.x2[axis], on_axis(:x2))
    end
    return matrices
end

_axis_table(left, right, term) = _GB_PARENT._cartesian_gaussian_axis_integral_table(
    left.exponents, left.centers, left.powers, left.prefactors,
    right.exponents, right.centers, right.powers, right.prefactors, term)

# The tables of one term between the lattice and each family of Gaussians on an axis.
function _non_nuclear_ga_tables(proxy, inventory, axis::Int, term)
    layer = _axis_layer(proxy, axis)
    lattice = _proxy_axis_factor_inputs(layer)
    return [_GB_PARENT._qwrg_left_contract_cross_matrix(layer, _axis_table(lattice, family, term))
        for family in inventory.families[axis]]
end

function _non_nuclear_ga_block_matrices(proxy, supplement, inventory)
    matrices = _empty_non_nuclear_matrices(proxy.ncart, length(supplement.orbitals))
    tables = [_for_each_term(term -> _non_nuclear_ga_tables(proxy, inventory, axis, term)) for axis in 1:3]
    scratch = zeros(Float64, proxy.ncart)
    for (index, orbital) in pairs(supplement.orbitals), (primitive, coefficient) in pairs(orbital.coefficients)
        _each_non_nuclear_product(matrices) do matrix, terms
            _GB_PARENT._qwrg_fill_product_column!(scratch,
                ntuple(axis -> view(tables[axis][terms[axis]][inventory.maps[axis][index]], :, primitive), 3)...)
            view(matrix, :, index) .+= coefficient .* scratch
        end
    end
    return matrices
end

function gaussian_non_nuclear_overlap_blocks(proxy, supplement)
    inventory = _axis_family_inventory(supplement)
    tables = [_non_nuclear_ga_tables(proxy, inventory, axis, :overlap) for axis in 1:3]
    overlap = zeros(Float64, proxy.ncart, length(supplement.orbitals))
    scratch = zeros(Float64, proxy.ncart)
    for (index, orbital) in pairs(supplement.orbitals), (primitive, coefficient) in pairs(orbital.coefficients)
        _GB_PARENT._qwrg_fill_product_column!(scratch,
            ntuple(axis -> view(tables[axis][inventory.maps[axis][index]], :, primitive), 3)...)
        view(overlap, :, index) .+= coefficient .* scratch
    end
    return (; ga = (; overlap))
end

# The tables of one term between all families of Gaussians on an axis. The table of a pair in the other order is the transposed one.
function _non_nuclear_aa_tables(families, term)
    tables = Matrix{Matrix{Float64}}(undef, length(families), length(families))
    for right in eachindex(families), left in 1:right
        tables[left, right] = _axis_table(families[left], families[right], term)
        left == right || (tables[right, left] = permutedims(tables[left, right]))
    end
    return tables
end

function _non_nuclear_aa_block_matrices(supplement, inventory = _axis_family_inventory(supplement))
    orbitals = supplement.orbitals
    matrices = _empty_non_nuclear_matrices(length(orbitals), length(orbitals))
    tables = [_for_each_term(term -> _non_nuclear_aa_tables(inventory.families[axis], term)) for axis in 1:3]
    for (r, right) in pairs(orbitals), (l, left) in pairs(orbitals)
        _each_non_nuclear_product(matrices) do matrix, terms
            x, y, z = ntuple(axis -> tables[axis][terms[axis]][inventory.maps[axis][l], inventory.maps[axis][r]], 3)
            matrix[l, r] += _GB_PARENT._cartesian_weighted_hadamard3(left.coefficients, right.coefficients, x, y, z)
        end
    end
    return map(block -> block isa NamedTuple ? map(_symmetrize_raw_block, block) : _symmetrize_raw_block(block), matrices)
end

function gaussian_non_nuclear_raw_blocks(proxy, supplement, expansion)
    inventory = _axis_family_inventory(supplement)
    return (; ga = _non_nuclear_ga_block_matrices(proxy, supplement, inventory),
        aa = _non_nuclear_aa_block_matrices(supplement, inventory))
end

function _check_terminal_axis_factor(axis, n, name)
    size(axis, 1) >= n && size(axis, 2) >= n ||
        throw(DimensionMismatch("terminal one-body $name factor is too small"))
    all(isfinite, axis) || throw(ArgumentError("terminal one-body $name factor is not finite"))
    norm(axis - transpose(axis), Inf) <= 1.0e-10 ||
        throw(ArgumentError("terminal one-body $name factor is not symmetric"))
    return axis
end

function _terminal_factor_terms(factors)
    factors isa AbstractArray{<:Real,3} && return factors
    isempty(factors) && throw(ArgumentError("terminal Gaussian factor packet is empty"))
    n = length(factors)
    dims = size(first(factors))
    terms = Array{Float64}(undef, n, dims...)
    for term in 1:n
        size(factors[term]) == dims ||
            throw(DimensionMismatch("terminal Gaussian factor matrices must match"))
        terms[term, :, :] .= factors[term]
    end
    return terms
end

function _check_terminal_factor_terms(terms, nterms, n, name)
    size(terms, 1) == nterms ||
        throw(DimensionMismatch("terminal Gaussian $name term count mismatch"))
    size(terms, 2) >= n && size(terms, 3) >= n ||
        throw(DimensionMismatch("terminal Gaussian $name factor is too small"))
    all(isfinite, terms) ||
        throw(ArgumentError("terminal Gaussian $name factor is not finite"))
    for term in 1:nterms
        matrix = @view terms[term, :, :]
        norm(matrix - transpose(matrix), Inf) <= 1.0e-10 ||
            throw(ArgumentError("terminal Gaussian $name factor term is not symmetric"))
    end
    return terms
end

# The largest index of a site on each axis.
function _largest_site(blocks)
    largest = (0, 0, 0)
    for block in blocks, state in block.support_states
        largest = max.(largest, state)
    end
    return largest
end

_check_terminal_axis_factors(factors, largest) =
    ntuple(a -> _check_terminal_axis_factor(factors[a], largest[a], ("x", "y", "z")[a]), 3)

_check_terminal_gaussian_factors(factors, nterms, largest, name = "") =
    ntuple(a -> _check_terminal_factor_terms(_terminal_factor_terms(factors[a]), nterms, largest[a], name * ("x", "y", "z")[a]), 3)

# The matrices of the three axes for an operator that acts on one axis: `field` (:kinetic, :position or :x2) there, the overlap on the two others.
_on_axis(pgdg, field, axis) = ntuple(a -> getproperty(pgdg[a], a == axis ? field : :overlap), 3)

_xyz(f) = (; x = f(1), y = f(2), z = f(3))

# action = K C for the coefficients C of `right`, with K_ij = sum over the Gaussians of f(x_i, x_j) f(y_i, y_j) f(z_i, z_j). For columns i and j the sum is a
# matrix product: one factor holds the products of the parts in x and y, the other the part in z.
function _fill_terminal_gaussian_sum_action!(
    action, left, right, weighted_fx, factor_terms, tile_buffer)
    _, fy, fz = factor_terms
    nterms, nleft = size(weighted_fx, 1), length(left.support_states)
    fill!(action, 0.0)
    left_groups = _support_columns(left.support_states)
    longest = maximum(max(nleft, nterms * length(group.xy)) for group in left_groups)
    for to in _support_columns(right.support_states)
        nz = length(to.z)
        batch = max(1, _TERMINAL_WORKSPACE_BYTES ÷ (8 * longest * nz))
        for first_column in 1:batch:length(to.xy)
            columns = first_column:min(first_column + batch - 1, length(to.xy))
            tile = _buffer_view!(tile_buffer, nleft, nz * length(columns))
            for from in left_groups
                xy = Array{Float64}(undef, nterms, length(from.xy), length(columns))
                @inbounds for (b, column) in enumerate(columns), (a, (ix, iy)) in enumerate(from.xy)
                    jx, jy = to.xy[column]
                    @simd for term in 1:nterms
                        xy[term, a, b] = weighted_fx[term, ix, jx] * fy[term, iy, jy]
                    end
                end
                z = reshape(fz[:, from.z, to.z], nterms, :)
                sums = reshape(transpose(z) * reshape(xy, nterms, :), length(from.z), nz, length(from.xy), length(columns))
                @inbounds for b in eachindex(columns), d in 1:nz, a in eachindex(from.xy), c in eachindex(from.z)
                    tile[from.positions[c, a], d + (b - 1) * nz] = sums[c, d, a, b]
                end
            end
            points = vec(to.positions[:, columns])
            if isnothing(right.coefficients)
                action[:, points] .= tile
            else
                mul!(action, tile, right.coefficients[points, :], 1.0, 1.0)
            end
        end
    end
    return action
end

function _terminal_gaussian_sum_action(left, right, coefficients, factor_terms)
    ncols = isnothing(right.coefficients) ?
        length(right.support_states) :
        size(right.coefficients, 2)
    action = zeros(Float64, length(left.support_states), ncols)
    tile_buffer = Ref(Matrix{Float64}(undef, 0, 0))
    _fill_terminal_gaussian_sum_action!(
        action, left, right, coefficients .* first(factor_terms), factor_terms, tile_buffer)
    if isnothing(left.coefficients)
        return action
    end
    block = Matrix{Float64}(undef, size(left.coefficients, 2), ncols)
    mul!(block, transpose(left.coefficients), action)
    return block
end

function _terminal_operator_buffers(basis::CartesianTerminalBasisRealization)
    action = tile = block = (0, 0)
    for right in eachindex(basis.blocks), left in 1:right
        left_block, right_block = basis.blocks[left], basis.blocks[right]
        nleft, nright = length(left_block.support_states), length(right_block.support_states)
        ncols = isnothing(right_block.coefficients) ? nright : size(right_block.coefficients, 2)
        maxcols = max(1, _TERMINAL_WORKSPACE_BYTES ÷ (8 * max(nleft, 1)))
        action = max.(action, (nleft, ncols))
        tile = max.(tile, (nleft, min(nright, maxcols)))
        if !isnothing(left_block.coefficients)
            block = max.(block, (size(left_block.coefficients, 2), ncols))
        end
    end
    buffer(shape) = Ref(Matrix{Float64}(undef, shape...))
    return buffer(action), buffer(tile), buffer(block)
end

function _add_terminal_block!(destination, left, right, action, factor, mirror, block_buffer)
    rows, cols = left.column_range, right.column_range
    block = action
    if !isnothing(left.coefficients)
        block = _buffer_view!(block_buffer, size(left.coefficients, 2), size(action, 2))
        mul!(block, transpose(left.coefficients), action)
    end
    @views destination[rows, cols] .+= factor .* block
    mirror && @views destination[cols, rows] .+= factor .* transpose(block)
    return destination
end

# The work arrays of `_terminal_operator_buffers` can be passed at the end, to use them again for the next operator.
function _accumulate_terminal_gaussian_sum!(
    destination,
    basis::CartesianTerminalBasisRealization,
    coefficients,
    factors_x,
    factors_y,
    factors_z,
    buffers...;
    scale = -1.0,
)
    size(destination) == (basis.final_dimension, basis.final_dimension) ||
        throw(DimensionMismatch("terminal Gaussian-sum destination size is wrong"))
    coeffs = Float64.(coefficients)
    all(isfinite, coeffs) ||
        throw(ArgumentError("terminal Gaussian-sum coefficients must be finite"))
    factor_terms = _check_terminal_gaussian_factors(
        (factors_x, factors_y, factors_z), length(coeffs), _largest_site(basis.blocks))
    weighted_fx = coeffs .* first(factor_terms)
    action_buffer, tile_buffer, block_buffer = isempty(buffers) ? _terminal_operator_buffers(basis) : buffers
    for (r, right) in enumerate(basis.blocks), (l, left) in enumerate(basis.blocks[1:r])
        ncols = isnothing(right.coefficients) ? length(right.support_states) : size(right.coefficients, 2)
        action = _buffer_view!(action_buffer, length(left.support_states), ncols)
        _fill_terminal_gaussian_sum_action!(action, left, right, weighted_fx, factor_terms, tile_buffer)
        _add_terminal_block!(destination, left, right, action, Float64(scale), l != r, block_buffer)
    end
    return destination
end

# The attraction to one nucleus of charge 1.
function _terminal_unit_nuclear(basis, pgdg, expansion, center, buffers...)
    factors = ntuple(a -> _r3a_centered_factor_terms(pgdg[a], expansion, center[a]), 3)
    return _accumulate_terminal_gaussian_sum!(zeros(Float64, basis.final_dimension, basis.final_dimension),
        basis, expansion.coefficients, factors..., buffers...)
end

function assemble_terminal_product_operator!(
    destination,
    basis::CartesianTerminalBasisRealization,
    axis_x,
    axis_y,
    axis_z;
    scale = 1.0,
)
    size(destination) == (basis.final_dimension, basis.final_dimension) ||
        throw(DimensionMismatch("terminal product destination size is wrong"))
    axes = _check_terminal_axis_factors((axis_x, axis_y, axis_z), _largest_site(basis.blocks))
    columns = [_support_columns(block.support_states) for block in basis.blocks]
    block_buffer = Ref(Matrix{Float64}(undef, 0, 0))
    for (r, right) in enumerate(basis.blocks)
        for (l, left) in enumerate(basis.blocks[1:r])
            nleft, nright = length(left.support_states), length(right.support_states)
            action = isnothing(right.coefficients) ?
                _support_cross!(Matrix{Float64}(undef, nleft, nright), left.support_states, right.support_states, axes) :
                _column_action(columns[l], columns[r], nleft, right.coefficients, axes)
            _add_terminal_block!(destination, left, right, action, Float64(scale), l != r, block_buffer)
        end
    end
    return destination
end

function _terminal_kinetic(basis, pgdg)
    K = zeros(Float64, basis.final_dimension, basis.final_dimension)
    for axis in 1:3
        assemble_terminal_product_operator!(K, basis, _on_axis(pgdg, :kinetic, axis)...)
    end
    return K
end

# The blocks of an operator for the parent residual functions R: with the functions G of the basis, and among themselves. `operator(left, right)`
# gives the block for two sets of functions.
function _parent_residual_blocks(operator, basis, prfs, ranges; symmetry_atol = 1.0e-10)
    G_R = zeros(Float64, basis.final_dimension, last(ranges[end]))
    for (range, right) in zip(ranges, prfs), left in basis.blocks
        G_R[left.column_range, range] .= operator(left, right)
    end
    R_R = zeros(Float64, size(G_R, 2), size(G_R, 2))
    for r in eachindex(prfs), l in 1:r
        block = operator(prfs[l], prfs[r])
        if l == r
            norm(block - transpose(block), Inf) <= symmetry_atol ||
                throw(ArgumentError("a diagonal block of the parent residual functions is not symmetric"))
            block = (block + transpose(block)) ./ 2
        end
        R_R[ranges[l], ranges[r]] .= block
        l != r && (R_R[ranges[r], ranges[l]] .= transpose(block))
    end
    return (; G_R, R_R)
end

function _parent_residual_product_blocks(basis, prfs, ranges, factors)
    axes = _check_terminal_axis_factors(factors, max.(_largest_site(basis.blocks), _largest_site(prfs)))
    return _parent_residual_blocks(basis, prfs, ranges) do left, right
        action = _support_action(left.support_states, right.support_states, right.coefficients, axes)
        isnothing(left.coefficients) ? action : transpose(left.coefficients) * action
    end
end

function _parent_residual_gaussian_sum_blocks(basis, prfs, ranges, coefficients, factors; scale = -1.0)
    coeffs = Float64.(coefficients)
    !isempty(coeffs) && all(isfinite, coeffs) || throw(ArgumentError(
        "parent residual Gaussian-sum coefficients must be finite"))
    factor_terms = _check_terminal_gaussian_factors(factors, length(coeffs), max.(_largest_site(basis.blocks), _largest_site(prfs)), "PRF ")
    blocks = _parent_residual_blocks((left, right) -> _terminal_gaussian_sum_action(left, right, coeffs, factor_terms), basis, prfs, ranges)
    return map(block -> scale .* block, blocks)
end

function parent_residual_one_body_blocks(
    basis::CartesianTerminalBasisRealization,
    bundles,
    prfs::AbstractVector{<:CartesianParentResidualFunctionBlock},
    atom_locations,
    nuclear_charges;
    expansion,
    orthogonality_atol::Real = 1.0e-10,
    identity_atol::Real = 1.0e-8,
)
    length(atom_locations) == length(nuclear_charges) || throw(DimensionMismatch(
        "parent residual atom locations and nuclear charges must match"))
    locations = NTuple{3,Float64}[Tuple(Float64.(location)) for location in atom_locations]
    charges = Float64.(nuclear_charges)
    all(location -> all(isfinite, location), locations) || throw(ArgumentError(
        "parent residual nuclear locations must be finite"))
    all(isfinite, charges) || throw(ArgumentError(
        "parent residual nuclear charges must be finite"))
    pgdg = _r3_validate_pgdg_expansion(bundles, expansion)
    ranges, geometry = _validate_parent_residual_collection(
        basis, bundles, prfs, orthogonality_atol, identity_atol)
    on_axis(field, axis) = _parent_residual_product_blocks(basis, prfs, ranges, _on_axis(pgdg, field, axis))
    total(parts) = map(+, parts...)      # the sum for G_R and for R_R
    kinetic = total([on_axis(:kinetic, axis) for axis in 1:3])
    unit_nuclear = [_parent_residual_gaussian_sum_blocks(basis, prfs, ranges, expansion.coefficients,
        ntuple(axis -> _r3a_centered_factor_terms(pgdg[axis], expansion, location[axis]), 3)) for location in locations]
    H1 = total([[kinetic]; [map(block -> charge .* block, unit) for (charge, unit) in zip(charges, unit_nuclear)]])
    position, x2 = _xyz(axis -> on_axis(:position, axis)), _xyz(axis -> on_axis(:x2, axis))
    blocks = Any[kinetic, H1, unit_nuclear...,
        position.x, position.y, position.z, x2.x, x2.y, x2.z]
    all(block -> all(isfinite, block.G_R) && all(isfinite, block.R_R), blocks) ||
        throw(ArgumentError("parent residual one-body blocks must be finite"))
    return (; kinetic, nuclear_attraction_unit_by_center = unit_nuclear, H1,
        position, x2, prf_column_ranges = ranges,
        diagnostics = (; terminal_dimension = basis.final_dimension,
            prf_dimension = last(ranges[end]), center_count = length(locations), geometry))
end

function _parent_backed_operator_matrix(GG, blocks, composition)
    nG = composition.terminal_basis.final_dimension
    nB = composition.parent_backed_dimension
    size(GG) == (nG, nG) || throw(DimensionMismatch(
        "parent-backed terminal operator dimension mismatch"))
    size(blocks.G_R) == (nG, nB - nG) &&
        size(blocks.R_R) == (nB - nG, nB - nG) || throw(DimensionMismatch(
        "parent-backed residual operator dimensions mismatch"))
    matrix = zeros(Float64, nB, nB)
    residual_range = (nG + 1):nB
    matrix[1:nG, 1:nG] .= GG
    matrix[1:nG, residual_range] .= blocks.G_R
    matrix[residual_range, 1:nG] .= transpose(blocks.G_R)
    matrix[residual_range, residual_range] .= blocks.R_R
    all(isfinite, matrix) || throw(ArgumentError(
        "parent-backed operator matrix must be finite"))
    norm(matrix - transpose(matrix), Inf) <= 1.0e-10 || throw(ArgumentError(
        "parent-backed operator matrix must be symmetric"))
    return Matrix{Float64}((matrix + transpose(matrix)) ./ 2)
end

function parent_backed_injected_one_body_operators(
    composition::CartesianParentBackedInjectedComposition,
    bundles,
    atom_locations,
    nuclear_charges;
    expansion,
)
    _validate_parent_backed_injected_composition(composition, bundles)
    basis = composition.terminal_basis
    charges = Float64.(nuclear_charges)
    length(atom_locations) == length(charges) || throw(DimensionMismatch(
        "parent-backed atom location and nuclear charge counts differ"))
    all(isfinite, charges) || throw(ArgumentError(
        "parent-backed nuclear charges must be finite"))
    pgdg = _r3_validate_pgdg_expansion(bundles, expansion)
    locations = NTuple{3,Float64}[Tuple(Float64.(location)) for location in atom_locations]
    all(location -> all(isfinite, location), locations) || throw(ArgumentError(
        "parent-backed nuclear locations must be finite"))
    residual = parent_residual_one_body_blocks(basis, bundles,
        composition.parent_residual_blocks, locations, charges; expansion)
    together(GG, blocks) = _parent_backed_operator_matrix(GG, blocks, composition)
    kinetic = together(_terminal_kinetic(basis, pgdg), residual.kinetic)
    unit_nuclear = Matrix{Float64}[together(_terminal_unit_nuclear(basis, pgdg, expansion, location), blocks)
        for (location, blocks) in zip(locations, residual.nuclear_attraction_unit_by_center)]
    moments(field) = _xyz() do axis
        GG = zeros(Float64, basis.final_dimension, basis.final_dimension)
        together(assemble_terminal_product_operator!(GG, basis, _on_axis(pgdg, field, axis)...), residual[field][axis])
    end
    position, x2 = moments(:position), moments(:x2)
    H1 = copy(kinetic)
    for index in eachindex(charges)
        H1 .+= charges[index] .* unit_nuclear[index]
    end
    all(isfinite, H1) && norm(H1 - transpose(H1), Inf) <= 1.0e-10 ||
        throw(ArgumentError("parent-backed physical H1 must be finite and symmetric"))
    return (; kinetic, nuclear_attraction_unit_by_center = unit_nuclear,
        one_body_hamiltonian = H1, position, x2,
        diagnostics = (; terminal_dimension = basis.final_dimension,
            parent_residual_dimension = composition.parent_backed_dimension -
                basis.final_dimension,
            parent_backed_dimension = composition.parent_backed_dimension,
            center_count = length(locations)))
end

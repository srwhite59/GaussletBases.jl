struct _AtomicReferencePairDensityTerm
    coefficient::Float64
    exponent::Float64
    center::NTuple{3,Float64}
    powers::NTuple{3,Int}
end

struct _AtomicReferenceHartreePotentialTerm
    coefficient::Float64
    exponent::Float64
    center::NTuple{3,Float64}
    powers::NTuple{3,Int}
end

struct _AtomicReferenceHartreeGGDiagnostics
    reference_orbital_count::Int
    reference_pair_count::Int
    primitive_pair_term_count::Int
    compressed_pair_term_count::Int
    coulomb_expansion_term_count::Int
    one_body_packet_term_count::Int
    reference_electron_count::Float64
    reference_density_trace::Float64
    density_symmetry_error::Float64
    density_finite::Bool
    gg_dimension::Int
    gg_trace::Float64
    gg_symmetry_error::Float64
    gg_finite::Bool
end

struct _AtomicReferenceHartreeGAAADiagnostics
    reference_orbital_count::Int
    supplement_orbital_count::Int
    reference_pair_count::Int
    primitive_pair_term_count::Int
    compressed_pair_term_count::Int
    coulomb_expansion_term_count::Int
    one_body_packet_term_count::Int
    reference_electron_count::Float64
    reference_density_trace::Float64
    density_symmetry_error::Float64
    density_finite::Bool
    ga_dimension::Tuple{Int,Int}
    aa_dimension::Int
    ga_finite::Bool
    aa_trace::Float64
    aa_symmetry_error::Float64
    aa_finite::Bool
end

function _atomic_reference_center(supplement)
    isempty(supplement.orbitals) &&
        throw(ArgumentError("atomic reference Hartree GG requires at least one reference orbital"))
    center = _float_center(first(supplement.orbitals).center)
    for orbital in supplement.orbitals
        other = _float_center(orbital.center)
        maximum(abs.(Tuple(other[axis] - center[axis] for axis in 1:3))) <= 1.0e-12 ||
            throw(ArgumentError("atomic reference Hartree GG currently requires one same-center atomic reference"))
        orbital.primitive_normalization == :axiswise_normalized_cartesian_gaussian ||
            throw(ArgumentError("reference orbitals must use :axiswise_normalized_cartesian_gaussian primitives"))
    end
    return center
end

function _validate_atomic_reference_density(supplement, density)
    n = length(supplement.orbitals)
    size(density) == (n, n) ||
        throw(DimensionMismatch("atomic reference density matrix size must match reference orbital count"))
    all(isfinite, density) ||
        throw(ArgumentError("atomic reference density matrix must be finite"))
    symmetry_error = norm(Matrix{Float64}(density) - transpose(Matrix{Float64}(density)), Inf)
    symmetry_error <= 1.0e-10 ||
        throw(ArgumentError("atomic reference density matrix must be symmetric"))
    overlap = Matrix{Float64}(
        getfield(_GB_PARENT, :_cartesian_supplement_cross_overlap)(supplement, supplement))
    electron_count = tr(Matrix{Float64}(density) * overlap)
    return (; density = Matrix{Float64}(density), overlap, symmetry_error, electron_count)
end

function _reference_orbital_axis_prefactor(orbital, primitive, axis)
    exponent = Float64(orbital.exponents[primitive])
    power = orbital.angular_powers[axis]
    return getfield(_GB_PARENT.GaussianAnalyticIntegrals,
        :polynomial_gaussian_shell_prefactor)(exponent, power)
end

function _atomic_reference_pair_density_terms(supplement, density)
    center = _atomic_reference_center(supplement)
    raw_count = 0
    compressed = Dict{Tuple{Float64,NTuple{3,Int},NTuple{3,Float64}},Float64}()
    for b in eachindex(supplement.orbitals), a in eachindex(supplement.orbitals)
        scale = Float64(density[a, b])
        scale == 0.0 && continue
        left = supplement.orbitals[a]
        right = supplement.orbitals[b]
        for rb in eachindex(right.exponents), la in eachindex(left.exponents)
            raw_count += 1
            exponent = Float64(left.exponents[la]) + Float64(right.exponents[rb])
            powers = ntuple(axis -> left.angular_powers[axis] + right.angular_powers[axis], 3)
            coefficient = scale * Float64(left.coefficients[la]) *
                Float64(right.coefficients[rb])
            for axis in 1:3
                coefficient *= _reference_orbital_axis_prefactor(left, la, axis) *
                    _reference_orbital_axis_prefactor(right, rb, axis)
            end
            key = (exponent, powers, center)
            compressed[key] = get(compressed, key, 0.0) + coefficient
        end
    end
    terms = _AtomicReferencePairDensityTerm[]
    for ((exponent, powers, term_center), coefficient) in compressed
        coefficient == 0.0 && continue
        push!(terms, _AtomicReferencePairDensityTerm(
            Float64(coefficient), Float64(exponent), term_center, powers))
    end
    sort!(terms; by = term -> (term.exponent, term.powers, term.center))
    return terms, raw_count
end

function _mixed_hartree_even_moment(gamma::Float64, power::Int)
    isodd(power) && return 0.0
    value = sqrt(pi / gamma)
    for k in 1:div(power, 2)
        value *= (2k - 1) / (2gamma)
    end
    return value
end

function _mixed_hartree_axis_convolution_components(power::Int, density_exponent::Float64,
    coupling_exponent::Float64)
    total = density_exponent + coupling_exponent
    ratio = coupling_exponent / total
    components = Pair{Int,Float64}[]
    for moment_power in 0:power
        isodd(moment_power) && continue
        factor_power = power - moment_power
        coefficient = binomial(power, moment_power) * ratio^factor_power *
            _mixed_hartree_even_moment(total, moment_power)
        push!(components, factor_power => coefficient)
    end
    return components
end

function _mixed_hartree_primitive_polynomial_factor(a, b, exponent::Float64,
    center::Float64, power::Int)
    gaussian_exponent = getfield(_GB_PARENT.GaussianAnalyticIntegrals, :gaussian_exponent)
    alpha_a = gaussian_exponent(a)
    alpha_b = gaussian_exponent(b)
    gamma = alpha_a + alpha_b + exponent
    # From the distances, because a difference of large numbers loses digits far from the origin.
    constant = (alpha_a * alpha_b * (a.center_value - b.center_value)^2 +
        alpha_a * exponent * (a.center_value - center)^2 + alpha_b * exponent * (b.center_value - center)^2) / gamma
    shift = (alpha_a * (a.center_value - center) + alpha_b * (b.center_value - center)) / gamma
    value = 0.0
    for moment_power in 0:power
        value += binomial(power, moment_power) * shift^(power - moment_power) *
            _mixed_hartree_even_moment(gamma, moment_power)
    end
    return exp(-constant) * value
end

function _mixed_hartree_axis_factor_matrix(layer, exponent::Float64, center::Float64,
    power::Int)
    primitive_layer = getfield(_GB_PARENT, :primitive_set)(layer)
    primitives = getfield(_GB_PARENT, :primitives)(primitive_layer)
    matrix = zeros(Float64, length(primitive_layer), length(primitive_layer))
    for column in axes(matrix, 2), row in 1:column
        value = _mixed_hartree_primitive_polynomial_factor(
            primitives[row], primitives[column], exponent, center, power)
        matrix[row, column] = value
        matrix[column, row] = value
    end
    return Matrix{Float64}(getfield(_GB_PARENT, :contract_primitive_matrix)(layer, matrix))
end

function _mixed_hartree_cached_axis_factor!(cache, axis, exponent, center, power)
    key = (objectid(axis.base_layer), Float64(exponent), Float64(center), Int(power))
    return get!(cache, key) do
        _mixed_hartree_axis_factor_matrix(
            axis.base_layer, Float64(exponent), Float64(center), Int(power))
    end
end

function _atomic_reference_hartree_potential_terms(terms, expansion)
    potential_terms = _AtomicReferenceHartreePotentialTerm[]
    for term in terms, expansion_index in eachindex(expansion.coefficients)
        coupling = Float64(expansion.exponents[expansion_index])
        factor_exponent = term.exponent * coupling / (term.exponent + coupling)
        axis_components = ntuple(axis -> _mixed_hartree_axis_convolution_components(
            term.powers[axis], term.exponent, coupling), 3)
        for xcomp in axis_components[1], ycomp in axis_components[2], zcomp in axis_components[3]
            coefficient = term.coefficient * Float64(expansion.coefficients[expansion_index]) *
                xcomp.second * ycomp.second * zcomp.second
            coefficient == 0.0 && continue
            push!(potential_terms, _AtomicReferenceHartreePotentialTerm(
                coefficient,
                factor_exponent,
                term.center,
                (xcomp.first, ycomp.first, zcomp.first),
            ))
        end
    end
    return potential_terms
end

function _atomic_reference_hartree_factor_packets(bundles, terms, expansion)
    axes = Tuple(getfield(_GB_PARENT, :_nested_axis_pgdg)(bundles, axis) for axis in (:x, :y, :z))
    coefficients = Float64[]
    factors = (Matrix{Float64}[], Matrix{Float64}[], Matrix{Float64}[])
    cache = Dict{Tuple{UInt,Float64,Float64,Int},Matrix{Float64}}()
    for term in terms, expansion_index in eachindex(expansion.coefficients)
        coupling = Float64(expansion.exponents[expansion_index])
        factor_exponent = term.exponent * coupling / (term.exponent + coupling)
        axis_components = ntuple(axis -> _mixed_hartree_axis_convolution_components(
            term.powers[axis], term.exponent, coupling), 3)
        for xcomp in axis_components[1], ycomp in axis_components[2], zcomp in axis_components[3]
            coefficient = term.coefficient * Float64(expansion.coefficients[expansion_index]) *
                xcomp.second * ycomp.second * zcomp.second
            coefficient == 0.0 && continue
            push!(coefficients, coefficient)
            push!(factors[1], _mixed_hartree_cached_axis_factor!(
                cache, axes[1], factor_exponent, term.center[1], xcomp.first))
            push!(factors[2], _mixed_hartree_cached_axis_factor!(
                cache, axes[2], factor_exponent, term.center[2], ycomp.first))
            push!(factors[3], _mixed_hartree_cached_axis_factor!(
                cache, axes[3], factor_exponent, term.center[3], zcomp.first))
        end
    end
    return (; coefficients, x = factors[1], y = factors[2], z = factors[3])
end

function _mixed_hartree_polynomial_factor_integral(
    left_exponent, left_center, left_power, left_prefactor,
    right_exponent, right_center, right_power, right_prefactor,
    factor_exponent, factor_center, factor_power)
    gamma = left_exponent + right_exponent + factor_exponent
    constant = (left_exponent * right_exponent * (left_center - right_center)^2 +
        left_exponent * factor_exponent * (left_center - factor_center)^2 +
        right_exponent * factor_exponent * (right_center - factor_center)^2) / gamma
    left_shift = (right_exponent * (right_center - left_center) + factor_exponent * (factor_center - left_center)) / gamma
    right_shift = (left_exponent * (left_center - right_center) + factor_exponent * (factor_center - right_center)) / gamma
    factor_shift = (left_exponent * (left_center - factor_center) + right_exponent * (right_center - factor_center)) / gamma
    value = 0.0
    for i in 0:left_power, j in 0:right_power, k in 0:factor_power
        moment_power = i + j + k
        isodd(moment_power) && continue
        value += binomial(left_power, i) * binomial(right_power, j) *
            binomial(factor_power, k) *
            left_shift^(left_power - i) * right_shift^(right_power - j) *
            factor_shift^(factor_power - k) *
            _mixed_hartree_even_moment(gamma, moment_power)
    end
    return left_prefactor * right_prefactor * exp(-constant) * value
end

function _fill_mixed_hartree_axis_factor_table!(destination, left, right,
    factor_exponent::Float64, factor_center::Float64, factor_power::Int)
    @inbounds for column in axes(destination, 2), row in axes(destination, 1)
        destination[row, column] = _mixed_hartree_polynomial_factor_integral(
            left.exponents[row],
            left.centers[row],
            left.powers[row],
            left.prefactors[row],
            right.exponents[column],
            right.centers[column],
            right.powers[column],
            right.prefactors[column],
            factor_exponent,
            factor_center,
            factor_power,
        )
    end
    return destination
end

function _mixed_hartree_contracted_pair_table(
    left, left_coefficients, right, right_coefficients,
    source_left, source_right, coupling_exponent::Float64)
    kernel = getfield(_GB_PARENT.GaussianAnalyticIntegrals,
        :polynomial_gaussian_pair_factor_integral)
    primitive = zeros(Float64, length(left.exponents), length(right.exponents))
    @inbounds for column in axes(primitive, 2), row in axes(primitive, 1)
        value = 0.0
        for source_column in eachindex(source_right.coefficients),
                source_row in eachindex(source_left.coefficients)
            value += source_left.coefficients[source_row] *
                source_right.coefficients[source_column] * kernel(
                    left.exponents[row], left.centers[row], left.powers[row],
                    left.prefactors[row], right.exponents[column],
                    right.centers[column], right.powers[column],
                    right.prefactors[column], source_left.exponents[source_row],
                    source_left.centers[source_row], source_left.powers[source_row],
                    source_left.prefactors[source_row],
                    source_right.exponents[source_column],
                    source_right.centers[source_column],
                    source_right.powers[source_column],
                    source_right.prefactors[source_column], coupling_exponent)
        end
        primitive[row, column] = value
    end
    isnothing(left_coefficients) || (primitive = transpose(left_coefficients) * primitive)
    isnothing(right_coefficients) || (primitive = primitive * right_coefficients)
    return Matrix{Float64}(primitive)
end
function _mixed_hartree_pair_target_axis_tables(
    proxy_layer, families, source_left, source_right, coupling_exponent::Float64)
    proxy_inputs = _proxy_axis_factor_inputs(proxy_layer)
    stencil = Matrix{Float64}(_GB_PARENT.stencil_matrix(proxy_layer))
    gg = _mixed_hartree_contracted_pair_table(proxy_inputs, stencil,
        proxy_inputs, stencil, source_left, source_right, coupling_exponent)
    ga = Matrix{Float64}[
        _mixed_hartree_contracted_pair_table(proxy_inputs, stencil, family, nothing,
            source_left, source_right, coupling_exponent)
        for family in families]
    aa = Matrix{Float64}[
        _mixed_hartree_contracted_pair_table(left, nothing, right, nothing,
            source_left, source_right, coupling_exponent)
        for left in families, right in families]
    return (; gg, ga, aa)
end
function _accumulate_mixed_hartree_pair_targets!(GA, AA, supplement, inventory,
    axis_tables, scale::Float64, scratch)
    fill_product! = getfield(_GB_PARENT, :_qwrg_fill_product_column!)
    for (orbital_index, orbital) in pairs(supplement.orbitals)
        ids = ntuple(axis -> inventory.maps[axis][orbital_index], 3)
        column = view(GA, :, orbital_index)
        for primitive in eachindex(orbital.coefficients)
            fill_product!(scratch,
                view(axis_tables[1].ga[ids[1]], :, primitive),
                view(axis_tables[2].ga[ids[2]], :, primitive),
                view(axis_tables[3].ga[ids[3]], :, primitive))
            column .+= scale * Float64(orbital.coefficients[primitive]) .* scratch
        end
    end
    for left_index in axes(AA, 1), right_index in left_index:size(AA, 2)
        left, right = supplement.orbitals[left_index], supplement.orbitals[right_index]
        left_ids = ntuple(axis -> inventory.maps[axis][left_index], 3)
        right_ids = ntuple(axis -> inventory.maps[axis][right_index], 3)
        value = scale * _weighted_hadamard3(left.coefficients,
            axis_tables[1].aa[left_ids[1], right_ids[1]], false,
            axis_tables[2].aa[left_ids[2], right_ids[2]], false,
            axis_tables[3].aa[left_ids[3], right_ids[3]], false,
            right.coefficients)
        AA[left_index, right_index] += value
        left_index == right_index || (AA[right_index, left_index] += value)
    end
    return nothing
end
function _mixed_hartree_ga_block(proxy, supplement, inventory, potential_terms)
    ncart, norbital = proxy.ncart, length(supplement.orbitals)
    GA = zeros(Float64, ncart, norbital)
    fill_product! = getfield(_GB_PARENT, :_qwrg_fill_product_column!)
    left_contract! = getfield(_GB_PARENT, :mul!)
    stencils = [Matrix{Float64}(_GB_PARENT.stencil_matrix(_axis_layer(proxy, axis)))
        for axis in 1:3]
    proxy_inputs = [_proxy_axis_factor_inputs(_axis_layer(proxy, axis)) for axis in 1:3]
    scratch = zeros(Float64, ncart)
    primitive_tables = [Dict{Tuple{Int,Int},Matrix{Float64}}() for _ in 1:3]
    contracted_tables = [Dict{Tuple{Int,Int},Matrix{Float64}}() for _ in 1:3]

    for (term_index, term) in pairs(potential_terms)
        for axis in 1:3, family_index in eachindex(inventory.families[axis])
            family = inventory.families[axis][family_index]
            primitive = get!(primitive_tables[axis], (term_index, family_index)) do
                zeros(Float64, length(proxy_inputs[axis].exponents), length(family.exponents))
            end
            _fill_mixed_hartree_axis_factor_table!(primitive,
                proxy_inputs[axis], family, term.exponent, term.center[axis],
                term.powers[axis])
            contracted = get!(contracted_tables[axis], (term_index, family_index)) do
                zeros(Float64, size(stencils[axis], 2), length(family.exponents))
            end
            left_contract!(contracted, transpose(stencils[axis]), primitive)
        end
        for (orbital_index, orbital) in pairs(supplement.orbitals)
            ids = ntuple(axis -> inventory.maps[axis][orbital_index], 3)
            factors = ntuple(axis -> contracted_tables[axis][(term_index, ids[axis])], 3)
            column = view(GA, :, orbital_index)
            for primitive in eachindex(orbital.coefficients)
                fill_product!(scratch, view(factors[1], :, primitive),
                    view(factors[2], :, primitive), view(factors[3], :, primitive))
                scale = term.coefficient * Float64(orbital.coefficients[primitive])
                @inbounds for row in eachindex(scratch)
                    column[row] += scale * scratch[row]
                end
            end
        end
    end
    return GA
end

function _mixed_hartree_aa_block(supplement, inventory, potential_terms)
    norbital = length(supplement.orbitals)
    AA = zeros(Float64, norbital, norbital)
    table_cache = [Dict{Tuple{Int,Int,Int},Matrix{Float64}}() for _ in 1:3]

    for left_index in 1:norbital, right_index in left_index:norbital
        left = supplement.orbitals[left_index]
        right = supplement.orbitals[right_index]
        left_ids = ntuple(axis -> inventory.maps[axis][left_index], 3)
        right_ids = ntuple(axis -> inventory.maps[axis][right_index], 3)
        value = 0.0
        for (term_index, term) in pairs(potential_terms)
            tables = ntuple(3) do axis
                key = (term_index, left_ids[axis], right_ids[axis])
                get!(table_cache[axis], key) do
                    family_left = inventory.families[axis][left_ids[axis]]
                    family_right = inventory.families[axis][right_ids[axis]]
                    table = zeros(Float64, length(family_left.exponents),
                        length(family_right.exponents))
                    _fill_mixed_hartree_axis_factor_table!(table,
                        family_left, family_right, term.exponent, term.center[axis],
                        term.powers[axis])
                end
            end
            value += term.coefficient * _weighted_hadamard3(left.coefficients,
                tables[1], false, tables[2], false, tables[3], false,
                right.coefficients)
        end
        AA[left_index, right_index] = value
        AA[right_index, left_index] = value
    end
    return _symmetrize_raw_block(AA)
end

function atomic_reference_hartree_gg_block(basis, bundles, reference_supplement,
    reference_density; expansion = getfield(_GB_PARENT, :coulomb_gaussian_expansion)())
    density = _validate_atomic_reference_density(reference_supplement, reference_density)
    terms, primitive_count = _atomic_reference_pair_density_terms(
        reference_supplement, density.density)
    packets = _atomic_reference_hartree_factor_packets(bundles, terms, expansion)
    GG = zeros(Float64, basis.final_dimension, basis.final_dimension)
    getfield(_GB_PARENT.CartesianFinalBasisRealization, :_accumulate_terminal_gaussian_sum!)(
        GG, basis, packets.coefficients, packets.x, packets.y, packets.z; scale = 1.0)
    GG = _symmetrize_raw_block(GG)
    diagnostics = _AtomicReferenceHartreeGGDiagnostics(
        length(reference_supplement.orbitals),
        length(reference_supplement.orbitals)^2,
        primitive_count,
        length(terms),
        length(expansion.coefficients),
        length(packets.coefficients),
        density.electron_count,
        tr(density.density * density.overlap),
        density.symmetry_error,
        all(isfinite, density.density),
        size(GG, 1),
        tr(GG),
        norm(GG - transpose(GG), Inf),
        all(isfinite, GG),
    )
    return (; GG, diagnostics)
end

function atomic_reference_hartree_ga_aa_blocks(proxy, supplement, reference_supplement,
    reference_density; expansion = getfield(_GB_PARENT, :coulomb_gaussian_expansion)())
    density = _validate_atomic_reference_density(reference_supplement, reference_density)
    terms, primitive_count = _atomic_reference_pair_density_terms(
        reference_supplement, density.density)
    potential_terms = _atomic_reference_hartree_potential_terms(terms, expansion)
    inventory = _axis_family_inventory(supplement)
    GA = _mixed_hartree_ga_block(proxy, supplement, inventory, potential_terms)
    AA = _mixed_hartree_aa_block(supplement, inventory, potential_terms)
    diagnostics = _AtomicReferenceHartreeGAAADiagnostics(
        length(reference_supplement.orbitals),
        length(supplement.orbitals),
        length(reference_supplement.orbitals)^2,
        primitive_count,
        length(terms),
        length(expansion.coefficients),
        length(potential_terms),
        density.electron_count,
        tr(density.density * density.overlap),
        density.symmetry_error,
        all(isfinite, density.density),
        size(GA),
        size(AA, 1),
        all(isfinite, GA),
        tr(AA),
        norm(AA - transpose(AA), Inf),
        all(isfinite, AA),
    )
    return (; GA, AA, diagnostics)
end

function placed_spherical_gaussian_potential_gg_block(basis, bundles, expansion, center)
    placement = _float_center(center)
    pgdg = Tuple(getfield(_GB_PARENT, :_nested_axis_pgdg)(bundles, axis)
        for axis in (:x, :y, :z))
    realizer = _GB_PARENT.CartesianFinalBasisRealization
    factors = ntuple(axis -> getfield(realizer, :_r3a_centered_factor_terms)(
        pgdg[axis], expansion, placement[axis]), 3)
    GG = zeros(Float64, basis.final_dimension, basis.final_dimension)
    getfield(realizer, :_accumulate_terminal_gaussian_sum!)(GG, basis, expansion.coefficients,
        factors[1], factors[2], factors[3]; scale = 1.0)
    return _symmetrize_raw_block(GG)
end
function placed_spherical_gaussian_potential_ga_aa_blocks(proxy, supplement, expansion, center)
    placement = _float_center(center)
    terms = _AtomicReferenceHartreePotentialTerm[_AtomicReferenceHartreePotentialTerm(
        Float64(coefficient), Float64(exponent), placement, (0, 0, 0))
        for (coefficient, exponent) in zip(expansion.coefficients, expansion.exponents)]
    inventory = _axis_family_inventory(supplement)
    GA = _mixed_hartree_ga_block(proxy, supplement, inventory, terms)
    AA = _mixed_hartree_aa_block(supplement, inventory, terms)
    return (; GA, AA)
end
function placed_spherical_gaussian_potential_raw_blocks(
    basis, bundles, proxy, supplement, expansion, center)
    placement = _float_center(center)
    GG = placed_spherical_gaussian_potential_gg_block(basis, bundles, expansion, placement)
    GA, AA = placed_spherical_gaussian_potential_ga_aa_blocks(proxy, supplement, expansion, placement)
    return (; GG, GA, AA)
end

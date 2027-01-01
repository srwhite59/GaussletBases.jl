Base.@kwdef struct AtomicHFReferencePacketSpec
    atom::String
    nuclear_charge::Float64
    electron_count::Int
    basis_name::String
    lmax::Int
    center::NTuple{3,Float64} = (0.0, 0.0, 0.0)
    ns::Int = 5
    core_spacing::Float64
    radius::Float64 = 5.0
    reference_spacing::Float64 = 1.0
    s_factor::Float64 = 1.0
    basisfile::Union{Nothing,String} = nothing
    fill_shell_convention::String
    reference_energy::Union{Nothing,Float64} = nothing
end

Base.@kwdef struct AtomicDensityFitOptions
    base_width_min::Float64 = 0.002
    base_width_max::Float64 = 6.0
    base_ratio::Float64 = 1.14
    drop_low::Int = 0
    drop_high::Int = 7
    radial_grid_min::Float64 = 1.0e-6
    radial_grid_max::Float64 = 30.0
    radial_grid_count::Int = 4000
    svd_rtol::Float64 = 1.0e-12
    charge_weight::Float64 = 5.0e4
end

Base.@kwdef struct AtomicPotentialFitOptions
    fixed_broad_terms::Int = 5
    drop_tight_terms::Int = 12
    refit_after_trim::Bool = false
    radial_grid_core_min::Float64 = 1.0e-8
    radial_grid_core_max::Float64 = 0.2
    radial_grid_tail_max::Float64 = 100.0
    radial_grid_core_count::Int = 900
    radial_grid_mid_count::Int = 900
    radial_grid_tail_count::Int = 500
    svd_rtol::Float64 = 1.0e-12
end

struct AtomicReferenceDensityFit
    betas::Vector{Float64}
    widths::Vector{Float64}
    weights::Vector{Float64}
    radial_grid::Vector{Float64}
    radial_target::Vector{Float64}
    radial_fit::Vector{Float64}
    row::NamedTuple
end

struct AtomicReferencePotentialFit
    coefficients::Vector{Float64}
    exponents::Vector{Float64}
    radial_grid::Vector{Float64}
    radial_exact::Vector{Float64}
    radial_fit::Vector{Float64}
    radial_error::Vector{Float64}
    row::NamedTuple
end

struct AtomicHFReferencePacket
    spec::AtomicHFReferencePacketSpec
    supplement::Any
    overlap::Matrix{Float64}
    overlap_fingerprint::String
    occupied_coefficients::Matrix{Float64}
    occupations::Vector{Float64}
    orbital_energies::Vector{Float64}
    density_matrix::Matrix{Float64}
    rhf_diagnostics::NamedTuple
    density_fit::AtomicReferenceDensityFit
    potential_fit::AtomicReferencePotentialFit
    validation::NamedTuple
    provenance::NamedTuple
end

# The place of an atom from any list of three numbers.
function _atom_center(center)
    length(center) == 3 && all(x -> x isa Number, center) || throw(ArgumentError("the center of an atom needs three numbers, not $(repr(center))"))
    return ntuple(axis -> Float64(center[axis]), 3)
end

function atomic_hf_reference_packet_spec(; nuclear_charge::Real, electron_count::Integer, basis_name = "cc-pV5Z", lmax::Integer = 1,
    center = (0.0, 0.0, 0.0), ns::Integer = 5, core_spacing::Real, radius::Real = 5.0, reference_spacing::Real = 1.0, s_factor::Real = 1.0,
    basisfile = nothing, options...)
    spec = AtomicHFReferencePacketSpec(; nuclear_charge, electron_count, basis_name, lmax, center = _atom_center(center), ns, core_spacing,
        radius, reference_spacing, s_factor, basisfile = isnothing(basisfile) ? nothing : String(basisfile), options...)
    electrons = spec.electron_count
    electrons > 0 || throw(ArgumentError("electron_count must be positive"))
    iseven(electrons) || throw(ArgumentError("initial atomic reference packets are closed-shell RHF only"))
    # Closed shells: He and Be have s electrons only, atoms up to Ca also p, up to Ba also d. Without its shells an atom would
    # fill others, C with lmax = 0 for example 1s, 2s and 3s.
    needed_lmax = electrons <= 4 ? 0 : electrons <= 20 ? 1 : electrons <= 56 ? 2 : 3
    lmax >= needed_lmax || throw(ArgumentError("$electrons electrons need lmax = $needed_lmax or more, not $lmax"))
    spec.ns > 0 || throw(ArgumentError("ns must be positive"))
    spec.core_spacing > 0 || throw(ArgumentError("core_spacing must be positive"))
    spec.s_factor > 0 || throw(ArgumentError("s_factor must be positive"))
    return spec
end

be_core_reference_packet_spec(; ns::Integer = 5,
    core_spacing::Real = _GB_PARENT._default_core_spacing(4.0, ns),
    kwargs...) = atomic_hf_reference_packet_spec(;
        atom = "Be", nuclear_charge = 4.0, electron_count = 2,
        basis_name = "cc-pV5Z", lmax = 1, ns, core_spacing,
        fill_shell_convention = "Be Z=4 closed-shell 1s^2 core-screening reference",
        kwargs...)

ne_all_electron_reference_packet_spec(; ns::Integer = 5,
    core_spacing::Real = _GB_PARENT._default_core_spacing(10.0, ns),
    kwargs...) = atomic_hf_reference_packet_spec(;
        atom = "Ne", nuclear_charge = 10.0, electron_count = 10,
        basis_name = "cc-pV5Z", lmax = 1, ns, core_spacing,
        fill_shell_convention = "Ne closed-shell all-electron 1s^2 2s^2 2p^6 reference",
        reference_energy = -128.547098109,
        kwargs...)

_sym(A) = Matrix{Float64}(0.5 .* (Matrix{Float64}(A) .+ transpose(Matrix{Float64}(A))))

_matrix_fingerprint(A) = _GB_PARENT.external_gto_overlap_fingerprint(A)

# The Gaussians of the atom, as a system with residual Gaussians takes them.
function build_atomic_reference_supplement(spec::AtomicHFReferencePacketSpec)
    charge = round(Int, spec.nuclear_charge)
    isapprox(spec.nuclear_charge, charge; atol = 1.0e-12, rtol = 0.0) ||
        throw(ArgumentError("one-center basis construction requires integer explicit nuclear charge"))
    system = (; atom_symbols = [spec.atom], nuclear_charges = [spec.nuclear_charge], atom_locations = [spec.center],
        nup = cld(charge, 2), ndn = fld(charge, 2))
    basis = (; q = spec.ns, spec.core_spacing, spec.radius, spec.reference_spacing, d = spec.core_spacing, spec.s_factor)
    gaussians = (; basis_by_center = [spec.basis_name], spec.lmax, uncontracted = false, width_filtering = nothing, spec.basisfile)
    return _GB_PARENT.cartesian_residual_gto_supplement_basis(_GB_PARENT.cartesian_base_working_basis(system; basis), gaussians).basis
end

function _orbital_arrays(supplement)
    orbitals = supplement.orbitals
    columns(T, values) = reduce(hcat, [collect(T, value) for value in values]; init = Matrix{T}(undef, 3, 0))
    return (; labels = String[orbital.label for orbital in orbitals],
        powers = columns(Int, [orbital.angular_powers for orbital in orbitals]),
        centers = columns(Float64, [orbital.center for orbital in orbitals]),
        exponents = [Float64.(orbital.exponents) for orbital in orbitals],
        coefficients = [Float64.(orbital.coefficients) for orbital in orbitals],
        primitive_counts = [length(orbital.exponents) for orbital in orbitals])
end

_axis_prefactor(orbital, primitive, axis) = _GB_PARENT.GaussianAnalyticIntegrals.polynomial_gaussian_shell_prefactor(
    Float64(orbital.exponents[primitive]), orbital.angular_powers[axis])

# An integral along one axis between Gaussian li of `left` and Gaussian ri of `right`.
function _axis_integral(integral, left, li, right, ri, axis; factor...)
    return integral(Float64(left.exponents[li]), Float64(left.center[axis]), left.angular_powers[axis], _axis_prefactor(left, li, axis),
        Float64(right.exponents[ri]), Float64(right.center[axis]), right.angular_powers[axis], _axis_prefactor(right, ri, axis); factor...)
end
_axis_basic(pair...; factor...) = _axis_integral(_GB_PARENT.GaussianAnalyticIntegrals.polynomial_gaussian_basic_integral, pair...; factor...)
_axis_kinetic(pair...) = _axis_integral(_GB_PARENT.GaussianAnalyticIntegrals.polynomial_gaussian_kinetic_integral, pair...)

function _contracted_pair_value(f, left, right)
    value = 0.0
    for ri in eachindex(right.exponents), li in eachindex(left.exponents)
        value += Float64(left.coefficients[li]) *
            Float64(right.coefficients[ri]) * f(left, li, right, ri)
    end
    return value
end

function _nuclear_matrix(supplement, charge, center, expansion)
    n = length(supplement.orbitals)
    V = zeros(Float64, n, n)
    for (coefficient, exponent) in zip(expansion.coefficients, expansion.exponents), j in 1:n, i in 1:j
        value = _contracted_pair_value(supplement.orbitals[i], supplement.orbitals[j]) do pair...
            prod(axis -> _axis_basic(pair..., axis; extra_exponent = Float64(exponent), extra_center = Float64(center[axis])), 1:3)
        end
        V[i, j] -= Float64(charge) * Float64(coefficient) * value
        V[j, i] = V[i, j]
    end
    return _sym(V)
end

function _supplement_overlap_kinetic(supplement)
    n = length(supplement.orbitals)
    S = Matrix{Float64}(_GB_PARENT._cartesian_supplement_cross_overlap(supplement, supplement))
    K = zeros(Float64, n, n)
    for j in 1:n, i in 1:j
        K[i, j] = K[j, i] = _contracted_pair_value(supplement.orbitals[i], supplement.orbitals[j]) do pair...
            sum(k -> prod(axis -> axis == k ? _axis_kinetic(pair..., axis) : _axis_basic(pair..., axis), 1:3), 1:3)
        end
    end
    return S, _sym(K)
end

_pair_index(i, j, n) = _GB_PARENT.gaussian_coulomb_pair_index(i, j, n)

function _coulomb_exchange_matrices(eri, density)
    n = size(density, 1)
    J = zeros(Float64, n, n)
    K = zeros(Float64, n, n)
    for j in 1:n, i in 1:n
        ij = _pair_index(i, j, n)
        value_j = 0.0
        value_k = 0.0
        for l in 1:n, k in 1:n
            value_j += density[k, l] * eri[ij, _pair_index(k, l, n)]
            value_k += density[k, l] *
                eri[_pair_index(i, k, n), _pair_index(j, l, n)]
        end
        J[i, j] = value_j
        K[i, j] = value_k
    end
    return J, K
end

function _orthogonalizer(S; cutoff = 1.0e-12)
    eig = eigen(Symmetric(_sym(S)))
    minimum(eig.values) > cutoff ||
        throw(ArgumentError("atomic reference supplement overlap is rank deficient"))
    X = eig.vectors * Diagonal(1 ./ sqrt.(eig.values)) * transpose(eig.vectors)
    sqrtS = eig.vectors * Diagonal(sqrt.(eig.values)) * transpose(eig.vectors)
    return X, sqrtS, eig.values
end

function _generalized_lowest_orbitals(F, S)
    X, _, _ = _orthogonalizer(S)
    eig = eigen(Symmetric(transpose(X) * F * X))
    C = X * eig.vectors
    return eig.values, C
end

function _atomic_reference_coulomb_expansion(policy::Symbol)
    policy in (:compact, :high) ||
        throw(ArgumentError("atomic reference Coulomb policy must be :compact or :high"))
    return _GB_PARENT.coulomb_gaussian_expansion(doacc = policy === :high)
end

# A packet comes from `build_atomic_hf_reference_packet` or from a file. The two name their parts differently.
_packet_spec(packet) = hasproperty(packet, :spec) ? packet.spec : packet
_packet_orbitals(packet) = hasproperty(packet, :C_occ) ? packet.C_occ : packet.occupied_coefficients
_packet_center(packet) = _atom_center(_packet_spec(packet).center)

# The specification for a packet at `center`. A packet that is moved is checked again, as is one from a file, which holds only a part of it.
function _packet_spec_at(packet, center)
    spec, built = _packet_spec(packet), hasproperty(packet, :spec)
    built && spec.center == center && return spec
    names = built ? propertynames(spec) : (:atom, :nuclear_charge, :electron_count, :basis_name, :lmax, :fill_shell_convention)
    return atomic_hf_reference_packet_spec(; core_spacing = 1.0, (name => getproperty(spec, name) for name in names)..., center)
end

_atomic_reference_converged(value) = (hasproperty(value, :rhf_diagnostics) ? value.rhf_diagnostics.converged :
    hasproperty(value, :rhf_converged) ? value.rhf_converged : value.converged) === true

_require_atomic_reference_converged(value, context::AbstractString) = _atomic_reference_converged(value) ||
    throw(ArgumentError("$(context) requires explicitly converged atomic RHF reference data"))

# An earlier version changed the fitted potential once more, and such a packet is not read.
function _require_usable_packet(packet, context::AbstractString)
    _require_atomic_reference_converged(packet, context)
    hasproperty(packet, :potential_fit) && hasproperty(packet.potential_fit.row, :moment_polish) && throw(ArgumentError(
        "$(context) rejects retired potential_fit/moment_polish provenance; regenerate the packet"))
    return nothing
end

function _packet_potential_fit_consistency_error(packet, context::AbstractString)
    row = packet.potential_fit.row
    error = hasproperty(row, :consistency_error) ? Float64(row.consistency_error) : NaN
    isfinite(error) || throw(ArgumentError(
        "$(context) requires a finite ordinary potential-fit consistency error; regenerate the packet"))
    return error
end

# What a file says about the two fits besides their arrays, in the order of `read_atomic_hf_reference_packet`, with the types.
const _DENSITY_FIT_ENTRIES = (; charge = Float64, charge_error = Float64, exact_self_energy = Float64, fit_self_energy = Float64,
    self_energy_relative_error = Float64, radial_relative_l2 = Float64, radial_relative_max = Float64, enclosed_charge_relative_max = Float64,
    potential_relative_l2 = Float64, potential_relative_max = Float64, term_count = Int, retained_rank = Int, negative_weight_count = Int)
const _POTENTIAL_FIT_COUNTS = (:source_coulomb_terms, :total_terms, :fixed_broad_terms, :retained_rank, :drop_tight_terms)
const _POTENTIAL_FIT_ERRORS = (:absmax, :relmax, :relrms, :core_relmax, :mid_relmax, :tail_relmax, :tail_charge_error)
const _POTENTIAL_FIT_ENERGIES = (:determinant_field_expectation, :density_fit_self_energy, :consistency_error)
const _POTENTIAL_FIT_ENTRIES = (; charge = Float64, (name => Int for name in _POTENTIAL_FIT_COUNTS)..., refit_after_trim = Bool,
    (name => Float64 for name in (_POTENTIAL_FIT_ERRORS..., _POTENTIAL_FIT_ENERGIES...))...)

# Checks the numbers of the fitted potential against each other, before a packet is written or its potential is used.
function _validate_atomic_reference_ordinary_potential_fit(packet, context::AbstractString)
    check(ok, what) = ok || throw(ArgumentError("$(context): $(what); regenerate the packet"))
    fit, density = packet.potential_fit, packet.density_fit.row
    row = fit.row
    check(!hasproperty(row, :moment_polish), "the packet has retired potential_fit/moment_polish provenance")
    missing = filter(name -> !hasproperty(row, name), keys(_POTENTIAL_FIT_ENTRIES))
    check(isempty(missing), "the potential fit lacks $(join(missing, ", "))")
    terms, total, fixed, rank, drop = (getproperty(row, name) for name in _POTENTIAL_FIT_COUNTS)
    check(all(n -> n isa Integer && !(n isa Bool), (terms, total, fixed, rank, drop)) && row.refit_after_trim isa Bool,
        "the numbers of terms of the potential fit must be integers and refit_after_trim true or false")
    check(terms == length(_atomic_reference_coulomb_expansion(:compact)), "the potential fit does not start from the short sum for 1/r")
    check(0 < fixed < terms && 0 <= drop < terms - fixed && total == terms - drop, "the numbers of terms of the potential fit disagree")
    check(0 < rank <= (row.refit_after_trim ? total : terms) - fixed, "the rank of the potential fit does not fit its number of terms")
    check(all(list -> list isa AbstractVector && length(list) == total, (fit.coefficients, fit.exponents)),
        "the potential fit does not have $(total) coefficients and exponents")
    finite(x) = x isa Real && isfinite(Float64(x))
    check(all(finite, fit.coefficients) && all(x -> finite(x) && x > 0, fit.exponents),
        "the potential fit needs finite coefficients and finite positive exponents")
    check(all(name -> finite(getproperty(row, name)) && getproperty(row, name) >= 0, _POTENTIAL_FIT_ERRORS),
        "the errors of the potential fit must be finite and not negative")
    expectation, self_energy, consistency = (Float64(getproperty(row, name)) for name in _POTENTIAL_FIT_ENERGIES)
    check(all(finite, (row.charge, expectation, self_energy, consistency)), "the charge and the energies of the potential fit must be finite")
    same(a, b) = isapprox(Float64(a), Float64(b); atol = 1.0e-12, rtol = 1.0e-12)
    check(same(expectation - self_energy, consistency), "the energies of the potential fit disagree")
    check(same(row.charge, density.charge) && same(self_energy, density.fit_self_energy),
        "the fits of the density and of the potential have different charges or self energies")
    return consistency
end

function _atomic_reference_coulomb_summaries()
    summary(policy) = _GB_PARENT._cartesian_coulomb_expansion_summary(policy, _atomic_reference_coulomb_expansion(policy))
    return (; rhf = summary(:high), density_self_energy = summary(:compact), potential_tail_scaffold = summary(:compact))
end

function solve_atomic_supplement_rhf(
    supplement,
    spec::AtomicHFReferencePacketSpec;
    maxiter::Int = 100,
    energy_tol::Float64 = 1.0e-11,
    density_tol::Float64 = 1.0e-10,
)
    S, T = _supplement_overlap_kinetic(supplement)
    expansion = _atomic_reference_coulomb_expansion(:high)
    V = _nuclear_matrix(supplement, spec.nuclear_charge, spec.center, expansion)
    hcore = T + V
    eri = _GB_PARENT.gaussian_coulomb_pair_matrix(supplement; expansion, max_orbitals = nothing)
    occ = div(spec.electron_count, 2)
    closed_shells(C) = 2.0 .* (C[:, 1:occ] * transpose(C[:, 1:occ]))
    function fock(density)
        J, K = _coulomb_exchange_matrices(eri, density)
        return hcore + J - 0.5 .* K
    end
    values, C = _generalized_lowest_orbitals(hcore, S)
    density = closed_shells(C)
    F = fock(density)
    energy, converged, iterations = Inf, false, 0
    while !converged && iterations < maxiter
        iterations += 1
        values, C = _generalized_lowest_orbitals(F, S)
        new_density = closed_shells(C)
        F = fock(new_density)
        new_energy = 0.5 * sum(new_density .* (hcore + F))
        converged = abs(new_energy - energy) < energy_tol && norm(new_density - density, Inf) < density_tol
        density, energy = new_density, new_energy
    end
    _, sqrtS, overlap_values = _orthogonalizer(S)
    density = _sym(density)
    density_eigs = eigvals(Symmetric(sqrtS * density * sqrtS))
    return (; method = :closed_shell_supplement_rhf,
        spin_convention = :closed_shell_spin_averaged,
        overlap = S,
        kinetic = T,
        nuclear = V,
        hcore,
        orbital_energies = values,
        coulomb_expansion_doacc = true,
        coulomb_expansion_terms = length(expansion),
        coulomb_expansion_maxu = expansion.maxu,
        occupied_orbitals = Matrix{Float64}(C[:, 1:occ]),
        occupations = fill(2.0, occ),
        occupied_count = occ,
        density_total = density,
        energy,
        converged,
        iterations,
        overlap_eig_min = minimum(overlap_values),
        overlap_eig_max = maximum(overlap_values),
        density_eig_min = minimum(density_eigs),
        density_eig_max = maximum(density_eigs),
        density_trace = tr(density * S),
        density_symmetry_error = norm(density - transpose(density), Inf))
end

function _supplement_self_energy(supplement, density, expansion)
    pair = _GB_PARENT.gaussian_coulomb_pair_matrix(supplement; expansion, max_orbitals = nothing)
    n = size(density, 1)
    value = 0.0
    for a in 1:n, b in 1:n, c in 1:n, d in 1:n
        value += density[a, b] * density[c, d] *
            pair[_pair_index(a, b, n), _pair_index(c, d, n)]
    end
    return Float64(value)
end

# The exponents of a fitted density, and its weights, one for each.
function _density_fit_gaussians(fit)
    betas, weights = Vector{Float64}(fit.betas), Vector{Float64}(fit.weights)
    length(betas) == length(weights) || throw(DimensionMismatch(
        "the fit of the density of an atom has $(length(betas)) exponents and $(length(weights)) weights"))
    return betas, weights
end

# The fitted density as s functions whose squares are its Gaussians. `spec` is `nothing` for the one electron of H.
function _cloud_supplement(betas, spec; center = isnothing(spec) ? (0.0, 0.0, 0.0) : spec.center)
    orbitals = [_GB_PARENT.CartesianGaussianShellOrbitalRepresentation3D("fit_s$(i)", (0, 0, 0), center,
        [0.5 * Float64(beta)], [1.0], :axiswise_normalized_cartesian_gaussian) for (i, beta) in pairs(betas)]
    metadata = (; source_kind = :atomic_hf_reference_density_fit_cloud,
        atom = isnothing(spec) ? "H" : spec.atom,
        basis_name = isnothing(spec) ? "one_electron_H_density_fit" : "$(spec.basis_name)_density_fit",
        lmax = 0, nuclei = NTuple{3,Float64}[center])
    return _GB_PARENT.CartesianGaussianShellSupplementRepresentation3D(
        :atomic_hf_reference_density_fit_cloud, orbitals, metadata)
end

function _density_fit_cloud_terms(fit, spec, center)
    betas, weights = _density_fit_gaussians(fit)
    return [(weight, _GB_PARENT._gaussian_coulomb_pair_terms(orbital, orbital))
        for (weight, orbital) in zip(weights, _cloud_supplement(betas, spec; center).orbitals)]
end

_density_cloud_terms_energy(left, right, expansion) = Float64(sum(
    lw * rw * _GB_PARENT._gaussian_coulomb_pair_integral(lt, rt, expansion)
    for (lw, lt) in left, (rw, rt) in right))

function _cloud_self_energy(betas, weights, spec, expansion)
    terms = _density_fit_cloud_terms((; betas, weights), spec, isnothing(spec) ? (0.0, 0.0, 0.0) : spec.center)
    return _density_cloud_terms_energy(terms, terms, expansion)
end

function _width_grid(width_min, width_max, ratio)
    widths = Float64[]
    value = Float64(width_min)
    while value < width_max * (1.0 - 1.0e-12)
        push!(widths, value)
        value *= ratio
    end
    if isempty(widths) || abs(last(widths) - width_max) / width_max > 1.0e-10
        push!(widths, Float64(width_max))
    end
    return widths
end

function _fit_widths(options::AtomicDensityFitOptions)
    widths = _width_grid(options.base_width_min, options.base_width_max,
        options.base_ratio)
    first_index = options.drop_low + 1
    last_index = length(widths) - options.drop_high
    1 <= first_index <= last_index <= length(widths) ||
        throw(ArgumentError("density fit drop range removed all widths"))
    return widths[first_index:last_index]
end

function _radial_grid(options::AtomicDensityFitOptions)
    return vcat(0.0, exp.(range(log(options.radial_grid_min),
        log(options.radial_grid_max), length = options.radial_grid_count)))
end

function _trapz_weights(r)
    w = zeros(Float64, length(r))
    length(r) <= 1 && return w
    w[1] = 0.5 * (r[2] - r[1])
    for i in 2:(length(r) - 1)
        w[i] = 0.5 * (r[i + 1] - r[i - 1])
    end
    w[end] = 0.5 * (r[end] - r[end - 1])
    return w
end

function _orbital_value(orbital, point::NTuple{3,Float64})
    dx, dy, dz = point .- orbital.center
    powers = orbital.angular_powers
    value = 0.0
    for primitive in eachindex(orbital.exponents)
        alpha = Float64(orbital.exponents[primitive])
        pref = _axis_prefactor(orbital, primitive, 1) *
            _axis_prefactor(orbital, primitive, 2) *
            _axis_prefactor(orbital, primitive, 3)
        value += Float64(orbital.coefficients[primitive]) * pref *
            dx^powers[1] * dy^powers[2] * dz^powers[3] *
            exp(-alpha * (dx^2 + dy^2 + dz^2))
    end
    return value
end

function _reference_radial_density(supplement, C_occ, occupations, r::Float64, direction = (1.0, 0.0, 0.0))
    vals = [_orbital_value(orbital, r .* direction) for orbital in supplement.orbitals]
    density = 0.0
    for col in axes(C_occ, 2)
        amplitude = dot(vals, view(C_occ, :, col))
        density += occupations[col] * amplitude^2
    end
    return density
end

# The fit reads the density along the x axis, so the density must be spherical. These 86 directions see every
# harmonic up to degree 7, that is, any partly filled shell up to f.
function _require_spherical_density(supplement, C_occ, occupations, radii)
    points = _GB_PARENT.cubature_sphere_point_set("Oh_86_Leb").point_set.coordinates
    along_x = Float64[_reference_radial_density(supplement, C_occ, occupations, r) for r in radii]
    change = maximum(eachrow(points)) do direction
        maximum(eachindex(radii)) do i
            r = radii[i]
            r^2 * abs(_reference_radial_density(supplement, C_occ, occupations, r, Tuple(direction)) - along_x[i])
        end
    end
    change <= 1.0e-6 * maximum(radii .^ 2 .* along_x) || throw(ArgumentError(
        "a reference density must be spherical around the origin, but this one depends on the direction. Either the atom is not " *
        "at the origin, or a shell is only partly filled. Then take the closed shells alone, for example 2 electrons for C, or " *
        "give all orbitals of that shell the same fractional occupation."))
    return nothing
end

_normalized_s_density(beta, r) = (beta / pi)^1.5 * exp(-beta * r^2)

function _cumulative_charge(r, rho)
    q = zeros(Float64, length(r))
    for i in 2:length(r)
        f0 = 4pi * r[i - 1]^2 * rho[i - 1]
        f1 = 4pi * r[i]^2 * rho[i]
        q[i] = q[i - 1] + 0.5 * (f0 + f1) * (r[i] - r[i - 1])
    end
    return q
end

function _radial_potential_from_density(r, rho)
    dr = _trapz_weights(r)
    shell = 4pi .* r.^2 .* rho
    # Half of the charge at a point counts as inside it, and half as outside.
    inside = cumsum(shell .* dr) .- shell .* dr ./ 2
    tail_integrand = 4pi .* r .* rho .* dr
    outside = reverse(cumsum(reverse(tail_integrand))) .- tail_integrand ./ 2
    return [r[i] == 0.0 ? outside[i] : inside[i] / r[i] + outside[i] for i in eachindex(r)]
end

_gaussian_density_potential(beta, r) =
    r == 0.0 ? 2.0 * sqrt(beta / pi) : erf(sqrt(beta) * r) / r

# The least-squares solution of A x = b with columns of norm 1, the singular values, and how many of them it uses.
function _solve_scaled_svd(A, b; rtol)
    colnorms = [max(norm(view(A, :, j)), eps(Float64)) for j in axes(A, 2)]
    F = svd(A ./ reshape(colnorms, 1, :); full = false)
    cutoff = max(rtol * maximum(F.S), eps(Float64))
    keep = findall(>=(cutoff), F.S)
    scaled = F.V[:, keep] * ((transpose(F.U[:, keep]) * b) ./ F.S[keep])
    return scaled ./ colnorms, F.S, length(keep)
end

function fit_atomic_reference_density(
    supplement,
    rhf,
    spec::AtomicHFReferencePacketSpec;
    options::AtomicDensityFitOptions = AtomicDensityFitOptions(),
)
    return _fit_atomic_reference_density(supplement, rhf.occupied_orbitals,
        rhf.occupations, rhf.density_total, spec; options)
end

function _fit_atomic_reference_density(supplement, coefficients, occupations, density,
    spec; options::AtomicDensityFitOptions = AtomicDensityFitOptions())
    widths = _fit_widths(options)
    betas = 1.0 ./ (widths .^ 2)
    r = _radial_grid(options)
    _require_spherical_density(supplement, coefficients, occupations, r[1:50:end])
    target = Float64[_reference_radial_density(
        supplement, coefficients, occupations, radius) for radius in r]
    target_charge = sum(occupations)
    expansion = _atomic_reference_coulomb_expansion(:compact)
    exact_self = _supplement_self_energy(supplement, density, expansion)
    A0 = Matrix{Float64}(undef, length(r), length(betas))
    for (j, beta) in pairs(betas)
        A0[:, j] .= _normalized_s_density.(beta, r)
    end
    dr = _trapz_weights(r)
    radial_weights = sqrt.(4pi .* r.^2 .* dr)
    A = [A0 .* radial_weights; options.charge_weight .* ones(1, length(betas))]
    b = [target .* radial_weights; options.charge_weight * target_charge]
    weights, singulars, rank = _solve_scaled_svd(A, b; rtol = options.svd_rtol)
    fit = A0 * weights
    residual = fit .- target
    enclosed_target = _cumulative_charge(r, target)
    enclosed_fit = _cumulative_charge(r, fit)
    potential_target = _radial_potential_from_density(r, target)
    potential_fit = zeros(Float64, length(r))
    for (beta, weight) in zip(betas, weights)
        potential_fit .+= weight .* _gaussian_density_potential.(beta, r)
    end
    potential_residual = potential_fit .- potential_target
    fit_self = _cloud_self_energy(betas, weights, spec, expansion)
    row = (; fit_kind = :signed_svd_log_width_grid,
        base_width_min = options.base_width_min,
        base_width_max = options.base_width_max,
        base_ratio = options.base_ratio,
        drop_low = options.drop_low,
        drop_high = options.drop_high,
        term_count = length(betas),
        retained_rank = rank,
        svd_rtol = options.svd_rtol,
        singular_max = singulars[1],
        singular_min = singulars[end],
        retained_singular_min = singulars[rank],
        condition_full = singulars[1] / singulars[end],
        condition_retained = singulars[1] / singulars[rank],
        charge = sum(weights),
        charge_error = sum(weights) - target_charge,
        exact_self_energy = exact_self,
        fit_self_energy = fit_self,
        self_energy_relative_error = abs(fit_self - exact_self) /
            max(abs(exact_self), eps(Float64)),
        radial_relative_l2 = norm(residual .* radial_weights) /
            max(norm(target .* radial_weights), eps(Float64)),
        radial_relative_max = maximum(abs.(residual)) /
            max(maximum(abs.(target)), eps(Float64)),
        enclosed_charge_relative_max = maximum(abs.(enclosed_fit .- enclosed_target)) /
            max(abs(enclosed_target[end]), eps(Float64)),
        potential_relative_l2 = norm(potential_residual .* radial_weights) /
            max(norm(potential_target .* radial_weights), eps(Float64)),
        potential_relative_max = maximum(abs.(potential_residual)) /
            max(maximum(abs.(potential_target)), eps(Float64)),
        weight_min = minimum(weights),
        weight_max = maximum(weights),
        weight_abs_sum = sum(abs, weights),
        abs_sum_over_charge = sum(abs, weights) /
            max(abs(sum(weights)), eps(Float64)),
        negative_weight_count = count(<(-1.0e-12), weights))
    return AtomicReferenceDensityFit(betas, widths, weights, r, target, fit, row)
end

function _one_electron_h_reference_fits(supplement, coefficients, occupations;
    density_options::AtomicDensityFitOptions = AtomicDensityFitOptions(),
    potential_options::AtomicPotentialFitOptions = AtomicPotentialFitOptions())
    supplement::_GB_PARENT.CartesianGaussianShellSupplementRepresentation3D
    length(supplement.orbitals) == 6 && size(coefficients) == (6, 1) ||
        throw(DimensionMismatch("H reference requires six s contractions and one column"))
    occupations == [1.0] && all(isfinite, coefficients) ||
        throw(ArgumentError("H reference requires finite coefficients and occupation one"))
    for orbital in supplement.orbitals
        orbital.center == (0.0, 0.0, 0.0) && orbital.angular_powers == (0, 0, 0) &&
            orbital.primitive_normalization === :axiswise_normalized_cartesian_gaussian &&
            !isempty(orbital.exponents) && length(orbital.exponents) == length(orbital.coefficients) &&
            all(x -> isfinite(x) && x > 0, orbital.exponents) &&
            all(isfinite, orbital.coefficients) || throw(ArgumentError("invalid origin-centered H s contraction"))
    end
    S, _ = _supplement_overlap_kinetic(supplement)
    abs(only(transpose(coefficients) * S * coefficients) - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("H reference orbital must be normalized"))
    density = coefficients * transpose(coefficients)
    fit = _fit_atomic_reference_density(supplement, coefficients, occupations, density,
        nothing; options = density_options)
    abs(fit.row.charge_error) <= 1.0e-10 || throw(ArgumentError("H density fit charge mismatch"))
    potential = fit_atomic_reference_potential(fit; options = potential_options)
    return fit, _with_consistency(potential, _ordinary_potential_fit_consistency(supplement, density, fit, potential, (0.0, 0.0, 0.0)))
end

_with_consistency(fit::AtomicReferencePotentialFit, consistency) = AtomicReferencePotentialFit(fit.coefficients, fit.exponents,
    fit.radial_grid, fit.radial_exact, fit.radial_fit, fit.radial_error, merge(fit.row, consistency))

function _potential_fit_grid(options::AtomicPotentialFitOptions)
    core = exp.(range(log(options.radial_grid_core_min),
        log(options.radial_grid_core_max), length = options.radial_grid_core_count))
    mid = exp.(range(log(options.radial_grid_core_max), log(10.0),
        length = options.radial_grid_mid_count))
    tail = exp.(range(log(10.0), log(options.radial_grid_tail_max),
        length = options.radial_grid_tail_count))
    return unique!(sort!(vcat(0.0, core, mid, tail)))
end

function _density_fit_potential_value(fit::AtomicReferenceDensityFit, r::Float64)
    if r == 0.0
        return sum(fit.weights .* (2.0 .* sqrt.(fit.betas ./ pi)))
    end
    return sum(fit.weights .* erf.(sqrt.(fit.betas) .* r)) / r
end

function _radial_fit_weights(grid, exact)
    weights = 1.0 ./ max.(abs.(exact), 1.0e-10)
    weights[grid .<= 0.05] .*= 20.0
    weights[grid .<= 0.005] .*= 20.0
    weights[grid .>= 20.0] .*= 8.0
    return weights
end

function _potential_fit_errors(grid, exact, fit_values, charge)
    err = fit_values .- exact
    rel = abs.(err) ./ max.(abs.(exact), 1.0e-12)
    core = grid .<= 0.05
    mid = (grid .> 0.05) .& (grid .<= 5.0)
    tail = grid .>= 30.0
    return (; absmax = maximum(abs.(err)),
        relmax = maximum(rel),
        relrms = sqrt(sum(abs2, rel) / length(rel)),
        core_relmax = maximum(rel[core]),
        mid_relmax = maximum(rel[mid]),
        tail_relmax = maximum(rel[tail]),
        tail_charge_error = maximum(abs.(grid[tail] .* fit_values[tail] .- charge)))
end

function fit_atomic_reference_potential(
    density_fit::AtomicReferenceDensityFit;
    options::AtomicPotentialFitOptions = AtomicPotentialFitOptions(),
)
    expansion = _atomic_reference_coulomb_expansion(:compact)
    term_count = length(expansion.coefficients)
    fixed = options.fixed_broad_terms
    drop = options.drop_tight_terms
    0 < fixed < term_count || throw(ArgumentError("fixed_broad_terms must be in 1:$(term_count - 1)"))
    0 <= drop < term_count - fixed ||
        throw(ArgumentError("drop_tight_terms removes all optimized terms"))
    charge = density_fit.row.charge
    grid = _potential_fit_grid(options)
    exact = Float64[_density_fit_potential_value(density_fit, r) for r in grid]
    exponents = expansion.exponents[1:(term_count - drop)]
    gaussian(exponent) = exp.(-exponent .* grid .^ 2)
    function add_gaussians(coefficients)
        values = zeros(length(grid))
        for (coefficient, exponent) in zip(coefficients, exponents)
            values .+= coefficient .* gaussian(exponent)
        end
        return values
    end
    # The broadest Gaussians keep the coefficients of the sum for 1/r, the others are fitted. Then the sharpest are left out.
    tail = charge .* expansion.coefficients[1:fixed]
    fixed_values = add_gaussians(tail)
    weights = _radial_fit_weights(grid, exact)
    fitted_exponents = expansion.exponents[(fixed + 1):(options.refit_after_trim ? term_count - drop : term_count)]
    A = reduce(hcat, gaussian.(fitted_exponents))
    sharp, singulars, rank = _solve_scaled_svd(A .* weights, (exact .- fixed_values) .* weights; rtol = options.svd_rtol)
    coefficients = [tail; sharp][1:(term_count - drop)]
    fit_values = options.refit_after_trim ? fixed_values .+ A * sharp : add_gaussians(coefficients)
    errors = _potential_fit_errors(grid, exact, fit_values, charge)
    kept_widths = inv.(sqrt.(exponents))
    row = (; fit_kind = :fixed_broad_tail_refit_tight_then_trim,
        source_coulomb_terms = term_count,
        fixed_broad_terms = fixed,
        optimized_terms_before_trim = term_count - fixed,
        drop_tight_terms = drop,
        refit_after_trim = options.refit_after_trim,
        total_terms = length(coefficients),
        retained_rank = rank,
        singular_min = minimum(singulars),
        singular_max = maximum(singulars),
        charge,
        width_min = minimum(kept_widths),
        width_max = maximum(kept_widths),
        dropped_source_indices = drop == 0 ? "" :
            join(((term_count + 1 - drop):term_count), ","),
        coefficient_min = minimum(coefficients),
        coefficient_max = maximum(coefficients),
        negative_coefficient_count = count(<(0.0), coefficients),
        errors...)
    return AtomicReferencePotentialFit(coefficients, exponents, grid, exact, fit_values, fit_values .- exact, row)
end

function _ordinary_potential_fit_consistency(
    supplement, density, density_fit, potential_fit, center)
    raw = _GB_PARENT.CartesianGaussianRawBlocks
    donor = _GB_PARENT.CartesianFinalBasisRealization._r3a_qw_supplement(supplement)
    terms = [raw._AtomicReferenceHartreePotentialTerm(coefficient, exponent, center, (0, 0, 0))
        for (coefficient, exponent) in zip(potential_fit.coefficients, potential_fit.exponents)]
    AA = raw._mixed_hartree_aa_block(donor, raw._axis_family_inventory(donor), terms)
    expectation = Float64(sum(density .* AA))
    E0 = Float64(density_fit.row.fit_self_energy)
    return (; determinant_field_expectation = expectation,
        density_fit_self_energy = E0,
        consistency_error = expectation - E0)
end

# What `validate_atomic_hf_reference_packet` returns: the orbitals against the overlaps, the density and the number of electrons, and the
# errors of the two fits.
function _packet_checks(converged, S, C, occupations, density, electron_count, density_row, potential_row)
    P = C * Diagonal(occupations) * transpose(C)
    return (;
        rhf_converged = converged,
        occupied_orthogonality_error = norm(transpose(C) * S * C - I, Inf),
        density_trace = tr(P * S),
        density_trace_error = tr(P * S) - electron_count,
        density_matrix_error = norm(P - density, Inf),
        density_fit_charge_error = density_row.charge_error,
        density_fit_self_energy_relative_error = density_row.self_energy_relative_error,
        potential_fit_tail_charge_error = potential_row.tail_charge_error,
        potential_fit_radial_relmax = potential_row.relmax,
        potential_fit_consistency_error = potential_row.consistency_error)
end

# What a file says about the Hartree-Fock calculation besides its arrays.
const _HF_ENTRIES = (:method, :spin_convention, :rhf_energy, :converged, :iterations, :coulomb_expansion_doacc, :coulomb_expansion_terms,
    :coulomb_expansion_maxu, :occupied_count, :overlap_eig_min, :overlap_eig_max, :density_eig_min, :density_eig_max, :density_trace,
    :density_symmetry_error)

function build_atomic_hf_reference_packet(
    spec::AtomicHFReferencePacketSpec;
    density_options::AtomicDensityFitOptions = AtomicDensityFitOptions(),
    potential_options::AtomicPotentialFitOptions = AtomicPotentialFitOptions(),
)
    supplement = build_atomic_reference_supplement(spec)
    rhf = solve_atomic_supplement_rhf(supplement, spec)
    _require_atomic_reference_converged(rhf, "atomic reference packet construction")
    density_fit = fit_atomic_reference_density(
        supplement, rhf, spec; options = density_options)
    potential_fit = fit_atomic_reference_potential(density_fit; options = potential_options)
    potential_fit = _with_consistency(potential_fit,
        _ordinary_potential_fit_consistency(supplement, rhf.density_total, density_fit, potential_fit, spec.center))
    checks = _packet_checks(rhf.converged, rhf.overlap, rhf.occupied_orbitals, rhf.occupations, rhf.density_total, spec.electron_count,
        density_fit.row, potential_fit.row)
    # The file keeps entries for a comparison of matrices that is not made here.
    validation = (; Base.structdiff(checks, (; density_matrix_error = 0))..., density_from_coefficients_error = checks.density_matrix_error,
        exact_self_energy_nohalf = density_fit.row.exact_self_energy, potential_fit_matrix_check_status = :not_run,
        potential_fit_matrix_relative_fro = NaN, potential_fit_matrix_max_abs = NaN)
    provenance = (; git_commit = _GB_PARENT._library_commit(),
        construction_timestamp = string(time()),
        code_version = :HP_PQS_ATOMREF_PACKET_FN_01,
        density_fit_tolerances = density_options,
        potential_fit_tolerances = potential_options)
    rhf_diagnostics = (; rhf..., rhf_energy = rhf.energy)[_HF_ENTRIES]
    return AtomicHFReferencePacket(spec, supplement, rhf.overlap, _matrix_fingerprint(rhf.overlap), rhf.occupied_orbitals,
        rhf.occupations, rhf.orbital_energies, rhf.density_total, rhf_diagnostics, density_fit, potential_fit, validation, provenance)
end

function write_atomic_hf_reference_packet(path::AbstractString,
    packet::AtomicHFReferencePacket)
    _require_atomic_reference_converged(packet, "atomic reference packet write")
    _validate_atomic_reference_ordinary_potential_fit(packet, "atomic reference packet write")
    summaries = _atomic_reference_coulomb_summaries()
    spec, hf = packet.spec, packet.rhf_diagnostics
    (hf.coulomb_expansion_doacc, hf.coulomb_expansion_terms, hf.coulomb_expansion_maxu) ==
        (summaries.rhf.doacc, summaries.rhf.term_count, summaries.rhf.maxu) ||
        throw(ArgumentError("atomic packet RHF Coulomb provenance mismatch"))
    arrays = _orbital_arrays(packet.supplement)
    basis = (; name = spec.basis_name, basisfile = something(spec.basisfile, ""), spec.lmax, supplement_count = length(packet.supplement.orbitals),
        orbital_labels = arrays.labels, angular_powers = arrays.powers, arrays.centers, arrays.exponents, arrays.coefficients,
        arrays.primitive_counts, packet.overlap, overlap_fingerprint_sha256 = packet.overlap_fingerprint)
    density, potential = packet.density_fit, packet.potential_fit
    mkpath(dirname(path))
    jldopen(path, "w") do f
        group(name, values) = foreach(((key, value),) -> f["$name/$key"] = value, pairs(values))
        f["artifact_kind"] = :atomic_hf_reference_density_fit
        f["convention_id"] = :atomic_hf_reference_density_fit_v1
        group("system", (; spec.atom, element = spec.atom, Z = spec.nuclear_charge, spec.nuclear_charge,
            charge = spec.nuclear_charge - spec.electron_count, spec.electron_count, method = :RHF, closed_shell = true,
            spin_convention = :closed_shell_spin_averaged, spec.fill_shell_convention, center = collect(spec.center)))
        group("basis", basis)
        group("supplement_basis", basis)
        for (role, summary) in pairs(summaries)
            _GB_PARENT._cartesian_write_coulomb_expansion_summary!(f, summary; prefix = "coulomb_expansion/$(role)")
        end
        group("hf", (; occupied_coefficients_AA = packet.occupied_coefficients, packet.occupations, packet.orbital_energies,
            density_matrix_AA = packet.density_matrix, hf[_HF_ENTRIES]..., S_AA_orthogonality_error = packet.validation.occupied_orthogonality_error))
        group("density_fit", (; density.betas, density.widths, density.weights, density.radial_grid, density.radial_target, density.radial_fit))
        group("density_fit", (; density.row.fit_kind, density.row...))
        group("potential_fit", (; total_coefficients = potential.coefficients, total_exponents = potential.exponents,
            potential.radial_grid, potential.radial_exact, potential.radial_fit, potential.radial_error))
        group("potential_fit", (; potential.row.fit_kind, potential.row...))
        group("validation", packet.validation)
        group("provenance", map(value -> value isa Union{AtomicDensityFitOptions,AtomicPotentialFitOptions} ? repr(value) : value, packet.provenance))
        group("provenance", (; input_ns = spec.ns, input_core_spacing = spec.core_spacing, input_s_factor = spec.s_factor,
            reference_energy = something(spec.reference_energy, NaN)))
    end
    return path
end

function read_atomic_hf_reference_packet(path::AbstractString)
    return jldopen(path, "r") do f
        haskey(f, "artifact_kind") && f["artifact_kind"] === :atomic_hf_reference_density_fit ||
            throw(ArgumentError("$path does not hold the reference density of an atom"))
        haskey(f, "potential_fit/moment_polish") && throw(ArgumentError(
            "atomic reference packet contains retired potential_fit/moment_polish provenance; regenerate it"))
        missing = filter(name -> !haskey(f, "potential_fit/$(name)"), keys(_POTENTIAL_FIT_ENTRIES))
        isempty(missing) || throw(ArgumentError(
            "atomic reference packet lacks ordinary potential-fit fields $(join(missing, ", ")); regenerate it"))
        # Every entry is converted to its type here, and one that is something else stops.
        entry(T, name) = T(f[name])
        entries(group, types) = NamedTuple(name => entry(T, "$group/$name") for (name, T) in pairs(types))
        gaussians = entries("density_fit", (; betas = Vector{Float64}, widths = Vector{Float64}, weights = Vector{Float64}))
        allequal(map(length, values(gaussians))) ||
            throw(DimensionMismatch("$path: the fit of the density has different numbers of exponents, widths and weights"))
        coulomb_expansions = map((; rhf = "rhf", density_self_energy = "density_self_energy", potential_tail_scaffold = "potential_tail_scaffold")) do role
            _GB_PARENT._cartesian_read_coulomb_expansion_summary(f; prefix = "coulomb_expansion/$(role)")
        end
        # A file without the number of Gaussians for 1/r in `hf` may have them in `coulomb_expansion`.
        rhf = coulomb_expansions.rhf
        expansion(T, key, name) = haskey(f, "hf/$key") ? entry(T, "hf/$key") : isnothing(rhf) ? nothing : getproperty(rhf, name)
        return (;
            path = String(path),
            artifact_kind = f["artifact_kind"],
            convention_id = f["convention_id"],
            atom = entry(String, "system/atom"),
            nuclear_charge = entry(Float64, "system/nuclear_charge"),
            electron_count = entry(Int, "system/electron_count"),
            fill_shell_convention = entry(String, "system/fill_shell_convention"),
            center = _atom_center(f["system/center"]),
            basis_name = entry(String, "supplement_basis/name"),
            basisfile = entry(String, "supplement_basis/basisfile"),
            lmax = entry(Int, "supplement_basis/lmax"),
            labels = entry(Vector{String}, "supplement_basis/orbital_labels"),
            angular_powers = entry(Matrix{Int}, "supplement_basis/angular_powers"),
            overlap = entry(Matrix{Float64}, "supplement_basis/overlap"),
            overlap_fingerprint = entry(String, "supplement_basis/overlap_fingerprint_sha256"),
            C_occ = entry(Matrix{Float64}, "hf/occupied_coefficients_AA"),
            occupations = entry(Vector{Float64}, "hf/occupations"),
            density_AA = entry(Matrix{Float64}, "hf/density_matrix_AA"),
            rhf_energy = entry(Float64, "hf/rhf_energy"),
            rhf_converged = entry(Bool, "hf/converged"),
            rhf_iterations = entry(Int, "hf/iterations"),
            rhf_coulomb_expansion_doacc = expansion(Bool, "coulomb_expansion_doacc", :doacc),
            rhf_coulomb_expansion_terms = expansion(Int, "coulomb_expansion_terms", :term_count),
            rhf_coulomb_expansion_maxu = expansion(Float64, "coulomb_expansion_maxu", :maxu),
            coulomb_expansions,
            density_fit = (; gaussians..., row = entries("density_fit", _DENSITY_FIT_ENTRIES)),
            potential_fit = (; coefficients = entry(Vector{Float64}, "potential_fit/total_coefficients"),
                exponents = entry(Vector{Float64}, "potential_fit/total_exponents"), row = entries("potential_fit", _POTENTIAL_FIT_ENTRIES)))
    end
end

function validate_atomic_hf_reference_packet(packet)
    _validate_atomic_reference_ordinary_potential_fit(packet, "atomic reference packet validation")
    density = hasproperty(packet, :density_AA) ? packet.density_AA : packet.density_matrix
    return _packet_checks(_atomic_reference_converged(packet), packet.overlap, _packet_orbitals(packet), packet.occupations, density,
        _packet_spec(packet).electron_count, packet.density_fit.row, packet.potential_fit.row)
end

function validate_atomic_hf_reference_packet(path::AbstractString)
    packet = read_atomic_hf_reference_packet(path)
    return (; packet.artifact_kind, packet.convention_id, validate_atomic_hf_reference_packet(packet)...)
end

function atomic_reference_packet_p0_q0(packet)
    _require_usable_packet(packet, "atomic reference packet P0/q0 consumption")
    C = _packet_orbitals(packet)
    P = _sym(C * Diagonal(packet.occupations) * transpose(C))
    return (; P_AA = P, q_AA = diag(P), trace = tr(P * packet.overlap))
end

function _packet_cloud_from_readback(packet; center = _packet_center(packet))
    betas, weights = _density_fit_gaussians(packet.density_fit)
    return _cloud_supplement(betas, _packet_spec_at(packet, center)), Diagonal(weights)
end

function atomic_reference_packet_occupied_embedding(packet, supplement, S_AA, owner_indices;
    owner_index::Integer, center, supplement_indices, overlap_atol::Real = 1.0e-10)
    _require_usable_packet(packet, "protected occupied packet embedding")
    tolerance = Float64(overlap_atol)
    isfinite(tolerance) && tolerance >= 0 ||
        throw(ArgumentError("overlap_atol must be finite and nonnegative"))
    S_packet = Matrix{Float64}(packet.overlap)
    stored_packet_fingerprint = String(packet.overlap_fingerprint)
    recomputed_packet_fingerprint = _matrix_fingerprint(S_packet)
    stored_packet_fingerprint == recomputed_packet_fingerprint ||
        throw(ArgumentError("packet self-overlap fingerprint mismatch"))
    indices = Int.(collect(supplement_indices))
    length(unique(indices)) == length(indices) ||
        throw(ArgumentError("packet supplement indices must be unique"))
    size(S_packet) == (length(indices), length(indices)) ||
        throw(DimensionMismatch("packet and owner-local supplement counts differ"))
    all(index -> owner_indices[index] == Int(owner_index), indices) ||
        throw(ArgumentError("packet supplement indices cross owner boundaries"))
    placement = _atom_center(center)
    all(index -> maximum(abs(supplement.orbitals[index].center[axis] - placement[axis])
        for axis in 1:3) <= tolerance, indices) ||
        throw(ArgumentError("packet supplement indices do not match placement center"))
    spec, metadata = _packet_spec_at(packet, placement), supplement.metadata
    !isnothing(metadata.atom) && String(metadata.atom) == spec.atom &&
        !isnothing(metadata.basis_name) && String(metadata.basis_name) == spec.basis_name ||
        throw(ArgumentError("packet atom/basis does not match supplement metadata"))
    order = hasproperty(packet, :labels) ?
        (; labels = String.(packet.labels), powers = Matrix{Int}(packet.angular_powers)) :
        _orbital_arrays(packet.supplement)
    length(order.labels) == length(indices) && size(order.powers) == (3, length(indices)) ||
        throw(DimensionMismatch("packet supplement order metadata has wrong shape"))
    for (column, index) in enumerate(indices)
        orbital = supplement.orbitals[index]
        actual_label, expected_label = string(orbital.label), order.labels[column]
        (actual_label == expected_label || endswith(actual_label, "_" * expected_label)) &&
            ntuple(axis -> Int(orbital.angular_powers[axis]), 3) ==
                ntuple(axis -> order.powers[axis, column], 3) ||
            throw(ArgumentError("packet supplement basis/order mismatch at column $(column)"))
    end
    S_block = Matrix{Float64}(S_AA[indices, indices])
    mapped_block_fingerprint = _matrix_fingerprint(S_block)
    overlap_delta = S_block - S_packet
    max_abs_error = maximum(abs, overlap_delta)
    inf_error = norm(overlap_delta, Inf)
    inf_error <= tolerance || throw(ArgumentError(
        "packet owner-local overlap mismatch $(inf_error) exceeds $(tolerance)"))
    C = Matrix{Float64}(_packet_orbitals(packet))
    occupations = Vector{Float64}(packet.occupations)
    abs(sum(occupations) - spec.electron_count) <= tolerance ||
        throw(ArgumentError("packet occupations do not recover its electron count"))
    Y = zeros(Float64, size(S_AA, 1), size(C, 2))
    Y[indices, :] .= C
    orthogonality_error = norm(transpose(Y) * S_AA * Y - I, Inf)
    orthogonality_error <= tolerance ||
        throw(ArgumentError("embedded packet occupied block is not S_AA-orthonormal"))
    overlap_mapping = (; stored_packet_fingerprint, recomputed_packet_fingerprint,
        mapped_block_fingerprint,
        mapped_fingerprint_exact_match = mapped_block_fingerprint == stored_packet_fingerprint,
        max_abs_error, inf_error, overlap_atol = tolerance)
    return (; packet, owner_index = Int(owner_index), center = placement,
        supplement_indices = indices, Y, occupations, overlap_mapping)
end

function _packet_density_cloud_terms(packet, center)
    _require_usable_packet(packet, "atomic reference density-cloud evaluation")
    spec = _packet_spec_at(packet, center)
    return _density_fit_cloud_terms(packet.density_fit, spec, spec.center)
end

function atomic_reference_packet_additive_density_energy(placements)
    isempty(placements) && throw(ArgumentError("additive reference requires at least one packet"))
    expansion = _atomic_reference_coulomb_expansion(:compact)
    terms = vec([_packet_density_cloud_terms(packet, center) for (; packet, center) in placements])
    energies = [_density_cloud_terms_energy(a, b, expansion) for a in terms, b in terms]
    oracle = _density_cloud_terms_energy(reduce(vcat, terms), reduce(vcat, terms), expansion)
    return (; pair_energies = energies, total = sum(energies),
        cross_symmetry_error = norm(energies - transpose(energies), Inf),
        combined_cloud_oracle = oracle)
end

function _packet_potential_expansion(packet)
    _require_atomic_reference_converged(packet, "atomic reference fitted-potential consumption")
    _validate_atomic_reference_ordinary_potential_fit(packet, "atomic reference fitted-potential consumption")
    template = _atomic_reference_coulomb_expansion(:compact)
    return _GB_PARENT.CoulombGaussianExpansion(packet.potential_fit.coefficients,
        packet.potential_fit.exponents; del = template.del, s = template.s, c = template.c,
        maxu = template.maxu)
end

function atomic_reference_packet_fitted_potential_raw_blocks(base, supplement, packet;
    center = _packet_center(packet))
    realizer, bundles = _GB_PARENT.CartesianFinalBasisRealization, base.parent.parent_axis_bundle_object
    raw = _GB_PARENT.CartesianGaussianRawBlocks.placed_spherical_gaussian_potential_raw_blocks(
        base.terminal_basis, bundles, realizer._r3a_qw_proxy_layers(bundles), realizer._r3a_qw_supplement(supplement),
        _packet_potential_expansion(packet), _atom_center(center))
    return (; raw.GG, GA = realizer._r3a_project_parent_ga(base.terminal_basis, raw.GA), raw.AA)
end

function atomic_reference_packet_terminal_hartree_gg(base, packet; source::Symbol, center = _packet_center(packet))
    source in (:density_fit, :potential_fit) || throw(ArgumentError("source must be :density_fit or :potential_fit"))
    _require_usable_packet(packet, "atomic reference terminal Hartree consumption")
    raw, placement = _GB_PARENT.CartesianGaussianRawBlocks, _atom_center(center)
    lattice = (base.terminal_basis, base.parent.parent_axis_bundle_object)
    source === :potential_fit &&
        return raw.placed_spherical_gaussian_potential_gg_block(lattice..., _packet_potential_expansion(packet), placement)
    return raw.atomic_reference_hartree_gg_block(lattice..., _packet_cloud_from_readback(packet; center = placement)...;
        expansion = _atomic_reference_coulomb_expansion(:compact)).GG
end

# The starting Hamiltonian of the pair correction. In a small basis h and V give a wrong Hartree-Fock energy. Two steps repair it. First the
# repulsion of the neutral atoms, whose densities are known, is taken from their Gaussians instead of V. Then h gets a small change X, so that the
# Hartree-Fock orbitals of an accurate calculation with Gaussians are also the solution here, and the energy a constant.

_moved(gaussians, shift) = CartesianGaussianShellSupplementRepresentation3D(gaussians.supplement_kind,
    [CartesianGaussianShellOrbitalRepresentation3D(g.label, g.angular_powers, g.center .+ shift, g.exponents, g.coefficients, g.primitive_normalization)
        for g in gaussians.orbitals], gaussians.metadata)

# The nuclei of the reference must be those of the system that count.
function _check_nuclei(hamiltonian, center_weights, packet, shift)
    identity = get(packet.provenance, :external_cartesian_gto, nothing)
    all(name -> hasproperty(identity, name), (:nuclear_charges, :nuclear_positions)) || return @warn "The reference does not say for which nuclei it was made, so nobody can check that they are those of the system. " *
        "If you built it from a file, hand on the `provenance` of that file"
    nuclei(charges, places) = sort([(place..., Z) for (Z, place) in zip(charges, places) if Z != 0])
    ours = nuclei(center_weights .* hamiltonian.nuclear_charges, Tuple.(eachrow(hamiltonian.nuclear_positions)))
    theirs = nuclei(identity.nuclear_charges, [Tuple(place) .+ shift for place in eachrow(identity.nuclear_positions)])
    length(ours) == length(theirs) && all(maximum(abs, a .- b) < 1.0e-8 for (a, b) in zip(ours, theirs)) || throw(ArgumentError(
        "the nuclei of the reference are not those of the system: (x, y, z, charge) are $theirs and $ours"))
end

# The orbitals of a packet as they come out of the projection, one matrix for each spin, and their energies.
function _reference_orbitals(system, packet::ExternalGTOOrbitalPacket, shift)
    isnothing(packet.alpha.energies) && throw(ArgumentError(
        "the file of the reference has no orbital energies. Write it again with this version of bin/export_pyscf_cartesian_gto.py"))
    overlap = gto_overlap_matrix(system, _moved(packet.probes, shift))
    blocks = (packet.alpha, isnothing(packet.beta) && packet.alpha.spin === :restricted ? packet.alpha : packet.beta)
    orbitals = map(blocks) do block
        isnothing(block) && return (zeros(size(overlap, 1), 0), Float64[])
        all(n -> isapprox(n, block.spin === :restricted ? 2 : 1; atol = 1.0e-8), block.occupations) ||
            throw(ArgumentError("the orbitals of the reference must be full: one electron for each spin"))
        norm(block.coefficients' * packet.S_GG * block.coefficients - I) < 1.0e-6 || throw(ArgumentError(
            "the orbitals of the reference are not orthonormal in the overlap matrix `S_GG` of its Gaussians. An ordinary QR of the coefficients destroys that"))
        return (overlap * block.coefficients, block.energies)
    end
    identity = get(packet.provenance, :external_cartesian_gto, nothing)
    counts = map(block -> isnothing(block) ? 0 : size(block.coefficients, 2), blocks)
    recorded(name, otherwise) = hasproperty(identity, name) ? getproperty(identity, name) : otherwise
    electrons = (recorded(:nalpha, counts[1]), recorded(:nbeta, counts[2]))
    counts == electrons || throw(ArgumentError(
        "the reference was made for $(electrons[1]) + $(electrons[2]) electrons of the two spins, but it holds $(counts[1]) + $(counts[2]) orbitals"))
    sum(counts) == recorded(:electron_count, sum(counts)) || throw(ArgumentError(
        "the reference was made for $(identity.electron_count) electrons, but it holds $(counts[1]) + $(counts[2]) orbitals of the two spins"))
    return orbitals
end

_symmetric(A) = (A + A') / 2

function _spin_fock(h, V, up, down)
    density = vec(sum(abs2, up; dims = 2) + sum(abs2, down; dims = 2))
    mean = h + Diagonal(V * density)
    return map(C -> mean - V .* (C * C'), (up, down))
end

# The energy of the determinant without constants.
function _determinant_energy(h, V, up, down)
    fock = _spin_fock(h, V, up, down)
    return sum(dot(C, h, C) + dot(C, F, C) for (C, F) in zip((up, down), fock)) / 2
end

# The symmetric matrix X of lowest rank with X C = R on the space of the orthonormal columns C.
_action_on(C, R) = _symmetric(R * C' + C * R' - C * _symmetric(C' * R) * C')

# One X for both spins. If the two have the same orbitals this is exact. Otherwise it is the least-squares fit on the space of all occupied
# orbitals, without the directions in which the two spins hardly differ (singular value below 0.1; it is 0.06 for the 2s orbitals of nitrogen). In such a direction
# X would be the small difference of the two fields divided by a small number.
function _common_change(orbitals, residuals)
    up, down = orbitals
    size(up) == size(down) && norm(up - down) < 1.0e-6 && return _action_on(up, residuals[1])
    factors = svd(hcat(up, down))
    keep = factors.S .>= 0.1
    U, S = factors.U[:, keep], factors.S[keep]
    Y = hcat(residuals...) * factors.V[:, keep] / Diagonal(S)
    D, w = U' * Y, S .^ 2
    inner = (D .* w' + D' .* w) ./ (w .+ w')
    outer = Y - U * D
    return _symmetric(outer * U' + U * outer' + U * inner * U')
end

# Hartree-Fock from given orbitals: each step takes the lowest orbitals of the mean of the last Fock matrices (DIIS).
function _relax_orbitals(h, V, up, down; tol = 1.0e-9, maxiter = 200)
    orbitals, focks, errors = (up, down), Vector{NTuple{2,Matrix{Float64}}}(), Vector{Vector{Float64}}()
    for _ in 1:maxiter
        fock = _spin_fock(h, V, orbitals...)
        residual = map((F, C) -> F * C - C * (C' * F * C), fock, orbitals)
        # The occupied orbitals in the order of their energies, whatever the order of the reference was.
        maximum(norm, residual) < tol && return map((F, C) -> C * eigen(_symmetric(C' * F * C)).vectors, fock, orbitals)
        push!(focks, fock)
        push!(errors, reduce(vcat, vec(R * C' - C * R') for (R, C) in zip(residual, orbitals)))
        length(focks) > 8 && (popfirst!(focks); popfirst!(errors))
        n = length(focks)
        system = [[dot(a, b) for a in errors, b in errors] ones(n); ones(1, n) 0]
        mix = (pinv(system) * [zeros(n); 1])[1:n]
        # A spin without electrons keeps its empty matrix, because `eigen` refuses to look for no orbitals.
        orbitals = ntuple(spin -> isempty(orbitals[spin]) ? orbitals[spin] :
            eigen(Symmetric(sum(m * F[spin] for (m, F) in zip(mix, focks))), 1:size(orbitals[spin], 2)).vectors, 2)
    end
    throw(ErrorException("the Hartree-Fock orbitals of the matched Hamiltonian did not converge in $maxiter steps. " *
        "For an atom with a partly filled p shell the 2p orbitals of the reference must lie along x, y and z"))
end

"""
    MatchedHamiltonian

The result of [`match_hartree_fock`](@ref):

- `one_body` and `interaction`: h with all changes, and V, which stays as it was;
- `constant`: the nuclear repulsion and the constants of the changes, in hartree. Add it to every energy of the electrons;
- `up` and `down`: the occupied Hartree–Fock orbitals of the two spins, in columns, the lowest first;
- `energy`: their energy with `constant`, which is that of the reference;
- `matching`: the part X of the change of h, and `matching_constant`: the part `C_HF` of the constant;
- `captures`: the smallest norm that a normalized reference orbital keeps in this basis, for each spin. It should be close to 1.
"""
struct MatchedHamiltonian
    one_body::Matrix{Float64}
    interaction::Matrix{Float64}
    constant::Float64
    up::Matrix{Float64}
    down::Matrix{Float64}
    energy::Float64
    matching::Matrix{Float64}
    matching_constant::Float64
    captures::NTuple{2,Float64}
end

Base.show(io::IO, m::MatchedHamiltonian) = print(io, "MatchedHamiltonian(", size(m.one_body, 1), " functions, ", size(m.up, 2), " + ", size(m.down, 2),
    " electrons, Hartree-Fock energy ", m.energy, " Ha)")

one_body_hamiltonian(m::MatchedHamiltonian) = copy(m.one_body)

"""
    match_hartree_fock(system, reference; atoms = nothing, energy = reference energy, center_weights = ones, shift = (0, 0, 0))

Changes h so that the Hartree–Fock state of `reference` is also the solution in the basis of `system`, with the same energy. The result is a
[`MatchedHamiltonian`](@ref). The pair correction starts from it, see [`fit_onsite_pair_correction`](@ref).

The change X of h is the same for both spins. If their orbitals differ, it cannot make both exactly right, and X is a least-squares fit to what the reference Fock matrices do to
the occupied orbitals of both. Where an orbital hardly differs between the spins, as the 2s orbitals of nitrogen, only the mean is fitted. So the orbitals of an open shell
differ a little from the reference, but the energy is still right.

- `system` is the result of [`cartesian_residual_gto_mwg_system`](@ref) for one or two atoms. A row of atoms is not possible yet.
- `reference` holds the Hartree–Fock orbitals of an accurate calculation with Gaussians for the same nuclei, from
  [`read_external_cartesian_gto_packet`](@ref). It alone decides how many electrons of each spin the result has. So a file of the ion H⁻ gives two electrons.
- `atoms` lists for each nucleus the calculation of its neutral atom, with the atom at the origin and a density that is a sphere. Their repulsion is then taken from
  the Gaussians before the rest is matched ([Hartree screening](@ref)). `nothing` in the list stands for a nucleus without electrons, and it must stand for every nucleus whose
  `center_weights` is 0.
- `energy` replaces the energy of the reference, for example by a value for a complete basis.
- `center_weights` is 0 for a nucleus whose charge is left out. So `center_weights = [1, 0]` with `atoms = [lithium, nothing]` is the lithium atom alone in
  the basis of LiH. `shift` moves the reference, here from the origin to the place of the nucleus.
"""
function match_hartree_fock(system::_CartesianResidualGTOMWGSystem, reference::ExternalGTOOrbitalPacket; atoms = nothing,
        energy::Real = _reference_energy(reference), center_weights = ones(length(system.hamiltonian.nuclear_charges)), shift = (0.0, 0.0, 0.0))
    shift = Float64.(Tuple(shift))
    _check_nuclei(system.hamiltonian, center_weights, reference, shift)
    h, V = one_body_hamiltonian(system.hamiltonian; center_weights), Matrix(system.hamiltonian.electron_electron_ida)
    constant = Float64(nuclear_repulsion(system.hamiltonian; center_weights))
    if !isnothing(atoms)
        for (k, (atom, weight)) in enumerate(zip(atoms, center_weights))
            iszero(weight) && !isnothing(atom) && throw(ArgumentError(
                "nucleus $k has the weight 0, so its atom has no place in `atoms`: write `nothing` there"))
        end
        screening = neutral_atom_screening(system, atoms)
        h += screened_hartree_delta_one_body(screening)
        constant += screened_hartree_energy_constant(screening)
    end
    return _match_orbitals(h, V, constant, _reference_orbitals(system, reference, shift), energy)
end

# `projected` holds for each spin the orbitals of the reference in this basis, as they come out of the projection, and their energies.
# `common_change` makes one X for both spins from the closest orthonormal orbitals and what is missing in their Fock matrices.
function _match_orbitals(h, V, constant, projected, energy, common_change = _common_change)
    captures = map(((C, _),) -> size(C, 2) == 0 ? 1.0 : minimum(svdvals(C)), projected)
    minimum(captures) > 0.9 || throw(ArgumentError("the basis holds only $(minimum(captures)) of an orbital of the reference: are the nuclei at the same places?"))
    # The closest orthonormal orbitals, and what the Fock matrix of the reference makes of them.
    # Without an electron of one spin its matrix is empty, and Julia 1.10 cannot invert that.
    roots = map(((C, _),) -> isempty(C) ? zeros(0, 0) : _symmetric(inv(sqrt(Symmetric(C' * C)))), projected)
    orbitals = map(((C, _), root) -> C * root, projected, roots)
    actions = map(((C, energies), root) -> C * Diagonal(energies) * root, projected, roots)
    actions = map((C, A) -> (L = C' * A; A + C * (_symmetric(L) - L)), orbitals, actions)
    fock = _spin_fock(h, V, orbitals...)
    change = common_change(orbitals, map((A, F, C) -> A - F * C, actions, fock, orbitals))
    h += change
    up, down = _relax_orbitals(h, V, orbitals...)
    matching_constant = energy - constant - _determinant_energy(h, V, up, down)
    return MatchedHamiltonian(h, V, constant + matching_constant, up, down, energy, change, matching_constant, captures)
end

function _reference_energy(packet::ExternalGTOOrbitalPacket)
    identity = get(packet.provenance, :external_cartesian_gto, (;))
    energy = get(identity, :energy, nothing)
    isnothing(energy) && throw(ArgumentError("the file of the reference has no energy: give `energy`, or write the file again"))
    return energy
end

"""
    neutral_atom_screening(system, atoms)

The [`ScreenedHartreeCorrection`](@ref) for the sum of the densities of neutral atoms. `system` is the result of [`cartesian_residual_gto_mwg_system`](@ref) for one or two atoms,
and `atoms` lists for each nucleus the Hartree–Fock calculation of its atom from [`read_external_cartesian_gto_packet`](@ref), made with
the atom at the origin and with the Gaussians that were added for this nucleus. The density of each atom must be a sphere. `nothing` stands for a
nucleus without electrons.

The density and the potential of each atom are fitted with Gaussians, as in *Reference-Density Hartree Screening for Gausslet Hamiltonians*.
"""
function neutral_atom_screening(system::_CartesianResidualGTOMWGSystem, atoms)
    R = CartesianReferenceDensity
    places = _system_nuclei(system)
    length(atoms) == length(places) || throw(DimensionMismatch("there are $(length(places)) nuclei, but $(length(atoms)) atoms"))
    charges = system.hamiltonian.nuclear_charges
    parts = [_neutral_atom(atom, place, Z) for (atom, place, Z) in zip(atoms, places, charges) if !isnothing(atom)]
    isempty(parts) && throw(ArgumentError("at least one atom must have electrons"))
    base = (; terminal_basis = system.terminal_basis, parent = (; parent_axis_bundle_object = system.parent_axis_bundles))
    final = [system.kept; system.residual.base_dimension .+ (1:system.residual.residual_dimension)]
    fields = map(parts) do part
        blocks = R.atomic_reference_packet_fitted_potential_raw_blocks(base, system.supplement, part; center = part.spec.center)
        CartesianResidualGaussians.transform_augmented_operator(blocks.GG, blocks.GA, blocks.AA, system.residual)[final, final]
    end
    orbitals = [gto_overlap_matrix(system, part.gaussians) * part.orbitals for part in parts]
    occupations = [part.occupations for part in parts]
    pairs = R.atomic_reference_packet_additive_density_energy([(; packet = part, center = part.spec.center) for part in parts])
    densities = [C * Diagonal(n) * C' for (C, n) in zip(orbitals, occupations)]
    field = FittedReferenceHartreeField(sum(fields), pairs.total; provenance = "the potential of neutral atoms, fitted with Gaussians")
    return R.build_additive_screened_hartree_correction(system.hamiltonian.electron_electron_ida, field, pairs.total, orbitals, occupations;
        component_field_expectations = [dot(P, J) for P in densities, J in fields], density_pair_energies = pairs.pair_energies,
        consistency_atol = 1.0e-6, representation_atol = 1.0e-6)
end

# The natural orbitals of an atom, and the fits of its density and its potential.
function _neutral_atom(packet::ExternalGTOOrbitalPacket, place, Z)
    R = CartesianReferenceDensity
    all(orbital -> orbital.center == (0.0, 0.0, 0.0), packet.probes.orbitals) || throw(ArgumentError("the calculation of an atom must have it at the origin"))
    blocks = isnothing(packet.beta) ? [packet.alpha] : [packet.alpha, packet.beta]
    columns = reduce(hcat, block.coefficients .* sqrt.(block.occupations)' for block in blocks)
    natural = eigen(Symmetric(columns' * packet.S_GG * columns))
    used = natural.values .> 1.0e-10
    occupations = natural.values[used]
    isapprox(sum(occupations), Z; atol = 1.0e-6) ||
        throw(ArgumentError("the nucleus has the charge $Z, but the calculation of its neutral atom has $(round(sum(occupations); digits = 6)) electrons"))
    identity = get(packet.provenance, :external_cartesian_gto, nothing)
    isnothing(identity) || isapprox(sum(identity.nuclear_charges), Z; atol = 1.0e-6) ||
        throw(ArgumentError("the nucleus has the charge $Z, but the calculation of its neutral atom has a nucleus with $(sum(identity.nuclear_charges))"))
    orbitals = columns * natural.vectors[:, used] ./ sqrt.(occupations)'
    spec = R.AtomicHFReferencePacketSpec(; atom = "X", nuclear_charge = Float64(Z), electron_count = round(Int, Z),
        basis_name = "from a file", lmax = 1, center = place, core_spacing = 0.2, fill_shell_convention = "from a file")
    density = R._fit_atomic_reference_density(packet.probes, orbitals, occupations, orbitals * Diagonal(occupations) * orbitals', spec;
        options = R.AtomicDensityFitOptions(drop_high = 0))
    fit = R.fit_atomic_reference_potential(density)
    consistency = R._ordinary_potential_fit_consistency(packet.probes, orbitals * Diagonal(occupations) * orbitals', density, fit, (0.0, 0.0, 0.0))
    potential = R.AtomicReferencePotentialFit(fit.coefficients, fit.exponents, fit.radial_grid, fit.radial_exact, fit.radial_fit, fit.radial_error,
        merge(fit.row, consistency))
    return (; spec, density_fit = density, potential_fit = potential, rhf_diagnostics = (; converged = true), orbitals, occupations,
        gaussians = _moved(packet.probes, place))
end

_system_nuclei(system) = [Tuple(place) for place in eachrow(system.hamiltonian.nuclear_positions)]

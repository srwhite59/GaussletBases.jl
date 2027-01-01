# The pair correction of a molecule from its atoms. The pair energies of an atom are known, and each atom can be computed alone in the basis of the
# molecule. So the strengths come from the atoms, and no reference for the molecule is needed.

# The orbitals of the neutral atom that belong to each group: those that the entry names, or else the ones with the numbers of the electrons in the group.
_shells(atom) = haskey(atom, :shells) ? [collect(Int, shell) for shell in atom.shells] :
    [sort(union((getfield(part, spin) for group in (set isa AbstractVector ? set : [set]) for part in (group, _others(group)) for spin in (:up, :down))...))
        for set in atom.groups]

# The orbitals of a neutral atom from the lowest energy up, whatever their order in the file is. `groups` and `shells` count them so.
function _blocks_in_order(neutral::ExternalGTOOrbitalPacket)
    return map(isnothing(neutral.beta) ? [neutral.alpha] : [neutral.alpha, neutral.beta]) do block
        isnothing(block.energies) && throw(ArgumentError(
            "the file of a neutral atom has no orbital energies. Write it again with this version of bin/export_pyscf_cartesian_gto.py"))
        order = sortperm(block.energies)
        (; coefficients = block.coefficients[:, order], occupations = block.occupations[order])
    end
end

# The orbitals that `shells` names must exist, and each list must belong to its group. Both count from the lowest orbital up, and they hold the same numbers of
# electrons, except when the reference is an ion, such as H⁻ for hydrogen.
function _check_shells(blocks, shells, groups)
    count = maximum(size(block.coefficients, 2) for block in blocks)
    !any(isempty, shells) && issubset(1:count, reduce(vcat, shells)) && allunique(reduce(vcat, shells)) ||
        throw(ArgumentError("the groups name the orbitals $shells, but the neutral atom has $count. Name them in `shells`, one list for each group"))
    numbers(set) = [k for group in (set isa AbstractVector ? set : [set]) for part in (group, _others(group)) for spin in (:up, :down) for k in getfield(part, spin)]
    here = [sum(sum(block.occupations[filter(<=(length(block.occupations)), shell)]) for block in blocks) for shell in shells]
    there = length.(numbers.(groups))
    same_atom = isapprox(sum(here), sum(there); atol = 1.0e-6)
    sortperm(minimum.(shells)) == sortperm(minimum.(numbers.(groups))) && (!same_atom || isapprox(here, there; atol = 1.0e-6)) || throw(ArgumentError(
        "the shells $shells of the neutral atom hold $here electrons, but the groups hold $there. The shells must have the order of the groups"))
    return nothing
end

# The electrons of a neutral atom on each function of the basis, one column for each group.
function _shell_occupations(system, neutral::ExternalGTOOrbitalPacket, place, shells, groups)
    blocks = _blocks_in_order(neutral)
    _check_shells(blocks, shells, groups)
    overlap = gto_overlap_matrix(system, _moved(neutral.probes, place))
    return reduce(hcat, map(shells) do shell
        sum(blocks) do block
            columns = filter(<=(size(block.coefficients, 2)), shell)
            vec(abs2.(overlap * block.coefficients[:, columns]) * block.occupations[columns])
        end
    end)
end

# A reference that is the number of another atom in the table, as when the lists for Li and H are exchanged. The fit would hide it in the strengths.
function _check_references(packet, references)
    identity = get(packet.provenance, :external_cartesian_gto, nothing)
    all(name -> hasproperty(identity, name), (:nalpha, :nbeta, :nuclear_charges)) || return
    electrons = Int(identity.nalpha + identity.nbeta)
    symbols = ["H-", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne"]
    own = sum(identity.nuclear_charges) == 1 && electrons == 2 ? "H-" : 2 <= electrons <= 10 && sum(identity.nuclear_charges) == electrons ? symbols[electrons] : nothing
    isnothing(own) && return
    values(symbol) = (pairs = atomic_pair_energies(symbol); round.((pairs.core, pairs.valence); digits = 9))
    close(reference, symbol) = any(value -> value != 0 && abs(reference - value) < 5.0e-7, values(symbol))
    for reference in references, symbol in symbols
        close(reference, own) || !close(reference, symbol) || @warn "The reference $reference Ha is a pair energy of $symbol, but the file with the pairs " *
            "is of $own. `atomic_pair_energies(\"$own\")` gives (core, valence) = $(values(own))"
    end
end

# A message of the fit says nothing about the atom.
function _naming_the_atom(fit, a, charge)
    try
        return fit()
    catch problem
        problem isa ErrorException || rethrow()
        throw(ErrorException("atom $a" * (charge == 1 ? ", H⁻ (does a larger box help, such as `padding = 20`?)" : " with the charge $charge") * ": $(problem.msg)"))
    end
end

"""
    atomic_pair_correction(system, atoms; sites = nothing)

The pair correction of a molecule from the pair energies of its atoms, when those of the molecule are not known (the atomic approximation). `system` is the
result of [`cartesian_residual_gto_mwg_system`](@ref). `atoms` has one entry for each nucleus:

- `neutral`: the Hartree–Fock calculation of the neutral atom, at the origin and with a density that is a sphere, from [`read_external_cartesian_gto_packet`](@ref);
- `reference`: the Hartree–Fock calculation in which the pairs are counted. It is the same atom, or for hydrogen the ion H⁻, because a hydrogen atom has no pair;
- `groups` and `references`: the groups of its electrons and the energies of their pairs in hartree, as in [`fit_onsite_pair_correction`](@ref). The numbers in
  `groups` also count the orbitals of `neutral`, from the lowest energy up. If that atom has other orbitals, as when its p electrons are spread over all three p orbitals, name them in one more
  field `shells`, one list for each group and in the order of `groups`: `shells = [[1], 2:5]` for a core and a valence shell. If a group has several orbitals of one spin, they must be the 2s and 2p orbitals in the order of
  their energies. The call makes hybrids of them ([`atomic_hybrids`](@ref)). In B, C, O and F the 2p orbitals of `reference` must lie along x, y and z. PySCF gives them
  so only if it is told to ([The atomic approximation](@ref)).

A reference that belongs to another atom of [`atomic_pair_energies`](@ref) gives a warning, but still a result. There is also a warning if the functions whose `V_ii` became zero hold 0.02
electrons or more of the neutral atoms, because the correction is then too strong for this basis.

The ion H⁻ needs many s functions down to very small exponents. With an ordinary set its strength comes out far too large. It also needs a large box for the gausslets,
`padding = 20` in `basis`: with the usual box the strength is less than 1% larger in LiH. In FH at 1.5 bohr (q = 3) it is 9% larger, and 31% with `angular_resolution_scale = 1.0`.

For LiH these are

    lithium = (; neutral, reference, groups = [(up = [1], down = [1], others = (up = [2], down = Int[]))], references = [-0.042846977])
    hydrogen = (; neutral, reference, groups = [(up = [1], down = [1])], references = [-0.039821282])

Each atom is computed alone in the basis of the molecule, with its Hartree–Fock state matched ([`match_hartree_fock`](@ref)), and its strengths λ are fitted.
A gausslet gets the average of all strengths, weighted by the electrons that each shell of the neutral atoms has there.

The result has the fields `correction` (an [`OnsitePairCorrection`](@ref)), `lambdas` (the strengths of each atom), and `kept` as in the fit. No constant for missing
pair energies belongs to it, because that needs the pair energies of the molecule. `sites` is explained at [`group_fractions`](@ref).
"""
function atomic_pair_correction(system::_CartesianResidualGTOMWGSystem, atoms; sites = nothing)
    places = _system_nuclei(system)
    length(atoms) == length(places) || throw(DimensionMismatch("there are $(length(places)) nuclei, but $(length(atoms)) atoms"))
    V, weights, gausslets = Matrix(system.hamiltonian.electron_electron_ida), integral_weights(system), gausslet_range(system)
    occupations = reduce(hcat, [_shell_occupations(system, atom.neutral, place, _shells(atom), atom.groups) for (atom, place) in zip(atoms, places)])
    foreach(atom -> _check_references(atom.reference, atom.references), atoms)
    several = any(length(getfield(group, spin)) > 1 for atom in atoms for set in atom.groups for group in (set isa AbstractVector ? set : [set]) for spin in (:up, :down))
    positions = several ? position_matrices(system) : nothing
    fits = map(eachindex(atoms)) do a
        matched = match_hartree_fock(system, atoms[a].reference; atoms = [k == a ? atoms[a].neutral : nothing for k in eachindex(atoms)],
            center_weights = [k == a for k in eachindex(atoms)], shift = places[a])
        for set in atoms[a].groups, group in (set isa AbstractVector ? set : [set]), (orbitals, columns) in ((matched.up, group.up), (matched.down, group.down))
            length(columns) > 1 && (orbitals[:, columns] = atomic_hybrids(positions, orbitals[:, columns]))
        end
        _naming_the_atom(a, system.hamiltonian.nuclear_charges[a]) do
            fit_onsite_pair_correction(matched.one_body, V, matched.up, matched.down, weights; atoms[a].groups, atoms[a].references, gausslets, sites)
        end
    end
    strengths = group_fractions(occupations; sites) * reduce(vcat, fit.lambdas for fit in fits)
    correction = onsite_pair_correction(V, strengths .* onsite_shift(V, weights; gausslets))
    held = sum(occupations[correction.set_to_zero, :])
    held < 0.02 || @warn "The correction set V_ii to zero on $(length(correction.set_to_zero)) functions, which hold $(round(held; sigdigits = 2)) electrons of the neutral atoms. " *
        "It is too strong for this basis at this geometry, and its energies may be unreliable. Compare with a larger q" strengths = [fit.lambdas for fit in fits]
    return (; correction, lambdas = [fit.lambdas for fit in fits], kept = minimum(fit.kept for fit in fits))
end

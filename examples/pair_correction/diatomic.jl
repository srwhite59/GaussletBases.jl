# The gausslet part of diatomic.py, which calls it: julia --project diatomic.jl FOLDER Q FIRST SECOND DISTANCE [pairs]
# Reads the Hartree-Fock calculations in FOLDER and writes h, V, the corrected V, the constant and the occupied orbitals to FOLDER/hamiltonian_qQ.jld2.
using GaussletBases, JLD2, LinearAlgebra, Printf
set_timing_live!(false)

folder, symbols, distance = ARGS[1], ARGS[3:4], parse(Float64, ARGS[5])
q, with_pairs = parse(Int, ARGS[2]), "pairs" in ARGS
elements = ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne"]
charges = [findfirst(==(symbol), elements) for symbol in symbols]
sets = Dict(zip(elements, ["cc-pV6Z", "cc-pV6Z", "cc-pV5Z", "cc-pV6Z", "cc-pV5Z", "cc-pV5Z", "cc-pV5Z", "cc-pV5Z", "cc-pV5Z", "cc-pV5Z"]))
packet(name) = read_external_cartesian_gto_packet(joinpath(folder, name * ".toml"))

function atom(symbol)
    Z = findfirst(==(symbol), elements)
    unpaired = Dict("Li" => 1, "B" => 1, "C" => 2, "N" => 3, "O" => 2, "F" => 1)
    up = Z <= 2 ? 1 : (Z + get(unpaired, symbol, 0)) ÷ 2
    down = Z <= 2 ? 1 : Z - up
    pairs = atomic_pair_energies(symbol == "H" ? "H-" : symbol)
    core = (up = [1], down = [1])
    shared = (; neutral = packet(symbol * "_neutral"), reference = packet(symbol * "_reference"))
    Z <= 2 && return (; shared..., groups = [core], references = [pairs.core])
    Z == 3 && return (; shared..., groups = [(; core..., others = (up = [2], down = Int[]))], references = [pairs.core])       # its 2s electron has no partner
    return (; shared..., groups = [core, (up = collect(2:up), down = collect(2:down))], references = [pairs.core, pairs.valence], shells = [[1], Z == 4 ? [2] : 2:5])
end

atoms = symbols[1] == symbols[2] ? fill(atom(symbols[1]), 2) : atom.(symbols)
electrons = sum(charges)
iseven(electrons) || error("the molecule must be a closed shell")
nuclei = (; atom_symbols = symbols, nuclear_charges = Float64.(charges), atom_locations = [(0.0, 0.0, -distance / 2), (0.0, 0.0, distance / 2)],
    nup = electrons ÷ 2, ndn = electrons ÷ 2)
basis = (; q, core_spacing = 1.2 ./ (charges .* (q - 1)), padding = 20.0, keep_within = 20.0,
    angular_resolution_scale = any(>(4), charges) ? 1.0 : 1.4)           # with p electrons the functions along the bond must be closer together
system = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = (; basis_by_center = [sets[symbol] for symbol in symbols], lmax = 1, below_cutoff = :drop))
molecule = match_hartree_fock(system, packet("molecule"); atoms = [atom.neutral for atom in atoms])
corrected = atomic_pair_correction(system, atoms)
h, V, W, up = molecule.one_body, molecule.interaction, corrected.correction.interaction, molecule.up
println("q = $q: $(size(V, 1)) functions, strengths ", join((join(round.(strengths; digits = 3), " and ") for strengths in corrected.lambdas), "; "),
    ".")
zero = corrected.correction.set_to_zero
@printf("%d functions have V_ii = 0 after the correction. They hold %.1g of the %d electrons. Of the uncorrected pairs of the atoms %.4f is left.\n",
    length(zero), 2 * sum(abs2, up[zero, :]), electrons, corrected.kept)

if with_pairs                                                       # each pair of electrons by itself, with the others at rest
    cores = count(>(2), charges)
    positions = position_matrices(system)
    # With a smaller tol two atoms that hardly touch, such as Ne₂, take very long, because the orbitals of a full shell turn at almost no cost.
    orbitals = hcat(localize_orbitals(positions, up[:, 1:cores]; tol = 1e-8), localize_orbitals(positions, up[:, cores+1:end]; tol = 1e-8))
    for (name, interaction) in (("without the correction", V), ("with the correction", W))
        energies = pair_energies(h, V, orbitals, orbitals; corrected = interaction)
        @printf("sum of the pair energies %-22s  opposite spins %10.3f mHa   parallel spins %10.3f mHa\n", name, 1000 * sum(energies.opposite),
            1000 * (sum(energies.up) + sum(energies.down)))
        println("    two electrons in the same orbital: ", join((@sprintf("%.3f", 1000 * energy) for energy in diag(energies.opposite)), ", "))
    end
end

jldsave(joinpath(folder, "hamiltonian_q$q.jld2"); h, V, W, orbitals = up, constant = molecule.constant, reference_energy = molecule.energy)

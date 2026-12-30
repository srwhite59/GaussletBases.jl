# The pair correction for LiH at 3.015 bohr: strengths, errors of the pair energies, and the constant C.
#
#     python lih_references.py FOLDER          Hartree-Fock with Gaussians, needs PySCF
#     julia --project lih.jl FOLDER 3 4 5      the numbers after the folder are q
#
# q = 3 takes about a minute, q = 5 some minutes and 6 GB of memory.
using GaussletBases, LinearAlgebra, Printf
set_timing_live!(false)

folder, sizes = ARGS[1], parse.(Int, ARGS[2:end])
packet(name) = read_external_cartesian_gto_packet(joinpath(folder, name * ".toml"))

distance, charges = 3.015, [3.0, 1.0]
nuclei = (; atom_symbols = ["Li", "H"], nuclear_charges = charges, atom_locations = [(0.0, 0.0, -distance / 2), (0.0, 0.0, distance / 2)], nup = 2, ndn = 2)
gaussians = (; basis_by_center = ["cc-pV5Z", "cc-pV6Z"], lmax = 1, below_cutoff = :drop)      # as in the paper; it matters from q = 7 on

# The energies of the pairs in LiH, from a calculation with 4,434 functions (q = 7). The first orbital is the core, the second the bond.
reference = PairEnergies([-42782.798 -1150.222; -1150.222 -37282.431] * 1e-6, [0 -561.4; 0 0] * 1e-6, [0 -561.4; 0 0] * 1e-6)

lithium = (; neutral = packet("li_neutral"), reference = packet("li"), references = [atomic_pair_energies("Li").core],
    groups = [(up = [1], down = [1], others = (up = [2], down = Int[]))])       # the 2s electron takes the strength of the core
hydrogen = (; neutral = packet("h_neutral"), reference = packet("h_minus"), references = [atomic_pair_energies("H-").core], groups = [(up = [1], down = [1])])

function report(name, strengths, energies, constant = nothing)
    error = (energies.opposite - reference.opposite) * 1e6
    @printf("  %-15s %-14s core %8.1f   core-bond %6.1f   bond %8.1f", name, strengths, error[1, 1], error[1, 2], error[2, 2])
    println(isnothing(constant) ? "" : @sprintf("   C %6.1f", constant * 1e6))
end

for q in sizes
    basis = (; q, core_spacing = 1.2 ./ (charges .* (q - 1)), padding = 20.0, keep_within = 20.0)
    system = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = gaussians)
    molecule = match_hartree_fock(system, packet("lih"); atoms = [lithium.neutral, hydrogen.neutral])
    h, V, up, down = molecule.one_body, molecule.interaction, molecule.up, molecule.down
    energies(W) = pair_energies(h, V, up, down; corrected = W)
    println("q = $q, $(size(V, 1)) functions. Errors in microhartree for one pair:")
    report("no correction", "", energies(V))

    atoms = atomic_pair_correction(system, [lithium, hydrogen])
    report("from the atoms", @sprintf("%.2f, %.2f", only.(atoms.lambdas)...), energies(atoms.correction.interaction))

    fit = fit_onsite_pair_correction(h, V, up, down, integral_weights(system); gausslets = gausslet_range(system),
        groups = [(up = [1], down = [1]), (up = [2], down = [2])], references = diag(reference.opposite), start = only.(atoms.lambdas))
    corrected = energies(fit.correction.interaction)
    report("fitted to LiH", @sprintf("%.2f, %.2f", fit.lambdas...), corrected, missing_pair_energy(reference, corrected))
end

# "Hartree Screening": the unscreened Hartree-Fock energies of He and Ne, with their basis sizes. The tables print the difference from a
# Hartree-Fock calculation in the Gaussians alone. The energies themselves are from the runs for the paper, which used this library, so
# they only show a change. The screened rows need the correction X, which the library cannot make yet.

# The paper's He basis: the s and p functions of cc-pV6Z with the contracted s function complete. The file that comes with the library
# lists only 5 of its 10 primitives. That spans the same space, but the two-index interaction of the added functions differs, and at
# q = 4 the energy by 0.3 millihartree.
const _HELIUM_CC_PV6Z = """
#BASIS SET: He cc-pV6Z
He    S
 4785.0      0.0000006
  717.0      0.0000047
  163.2      0.0000244
   46.26     0.0001012
   15.10     0.0003486
    5.437    0.0009841
    2.088    0.0021631
    0.8297   0.0034905
    0.3366   0.0034660
    0.1369   0.0011519
He    S
    5.437    1.0
He    S
    2.088    1.0
He    S
    0.8297   1.0
He    S
    0.3366   1.0
He    S
    0.1369   1.0
He    P
   16.104    1.0
He    P
    6.342    1.0
He    P
    2.498    1.0
He    P
    0.984    1.0
He    P
    0.387    1.0
#BASIS SET: H end
H     S
    1.0      1.0
"""

@testset "Hartree Screening: unscreened He and Ne" begin
    mktempdir() do folder
        helium = joinpath(folder, "BasisSets")
        write(helium, _HELIUM_CC_PV6Z)
        # Hartree-Fock in the Gaussians alone, from PySCF.
        gaussians = Dict("He" => -2.861672966377, "Ne" => -128.547061100667)
        for (atom, Z, q, spacing, radius, basisfile, N, stored, difference) in (
                ("He", 2.0, 4, 0.20, 8.0, helium, 482, -2.8638126998756896, -2.14),
                ("He", 2.0, 5, 0.15, 8.0, helium, 832, -2.8615872945969498, 0.086),
                ("Ne", 10.0, 5, 0.03, 15.0, nothing, 1326, -128.55215226171097, -5.09))
            pairs = Int(Z) ÷ 2
            system = (; atom_symbols = [atom], nuclear_charges = [Z], atom_locations = [(0.0, 0.0, 0.0)], nup = pairs, ndn = pairs)
            supplement = (; basis_by_center = ["cc-pV6Z"], lmax = 1)
            basisfile === nothing || (supplement = (; supplement..., basisfile))
            H = cartesian_residual_gto_mwg_system(system; supplement,
                basis = (; q, core_spacing = spacing, radius, nesting = :pqs, coulomb_accuracy = :high)).hamiltonian
            h = one_body_hamiltonian(H)
            @test size(h, 1) == N
            result = closed_shell_hartree_fock(h, H.electron_electron_ida, pairs)
            @test 1000 * (result.energy - gaussians[atom]) ≈ difference atol = (abs(difference) > 1 ? 0.006 : 0.0006) rtol = 0
            @test result.energy ≈ stored atol = 1.0e-9 * Z rtol = 0
        end
    end
end

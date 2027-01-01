# Example 43: its energies, and its two functions in a small model that can be computed by hand.

module LithiumHydrideMP2
live = Main.GaussletBases.timing_live_enabled()
include(joinpath(@__DIR__, "..", "examples", "43_lithium_hydride_mp2.jl"))
set_timing_live!(live)
end

@testset "LiH to second order" begin
    # References: the Hartree-Fock limit, and MP2 of PySCF with all electrons, extrapolated with 1/n^3 from n = 3 and 4
    # (cc-pCVTZ and cc-pCVQZ for Li, cc-pVTZ and cc-pVQZ for H).
    example = LithiumHydrideMP2
    @test example.hf.energy + example.E_nuclei ≈ -7.98735 atol = 0.001
    @test example.correlation ≈ -0.07223 atol = 0.001

    # Four functions with the levels -2, -1, 1 and 2. The products of an occupied and an empty orbital have the repulsions 1/4 and 1/8.
    Q = [1 1 1 1; 1 -1 1 -1; 1 1 -1 -1; 1 -1 -1 1] / 2
    V = [4 2 1 1; 2 4 1 1; 1 1 4 2; 1 1 2 4] / 4
    h = Q * Diagonal([-27, -19, -5, 3] / 8) * Q'
    A, B = 1 / 4, 1 / 8
    opposite_spins = -A^2 / 6 - B^2 / 8 - B^2 / 4 - A^2 / 6 - 2 * (A^2 + B^2) / 6
    parallel_spins = -2 * (A - B)^2 / 6
    hf = example.closed_shell_hartree_fock(h, V, 2)
    @test hf.energy ≈ -8.75 atol = 1.0e-12
    @test hf.levels ≈ [-2, -1, 1, 2] atol = 1.0e-12
    @test example.mp2(V, hf.levels, hf.C, 2) ≈ opposite_spins + parallel_spins atol = 1.0e-12

    # Both electrons in the lower of two functions lift it above the other one. The iteration stands still there, but this is not the lowest state.
    @test_throws "not the lowest ones" example.closed_shell_hartree_fock([0.0 0.0; 0.0 0.2], [1.0 0.1; 0.1 1.0], 1)
end

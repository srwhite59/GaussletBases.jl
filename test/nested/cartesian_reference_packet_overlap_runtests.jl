using LinearAlgebra
using Test

using GaussletBases

const CRD = GaussletBases.CartesianReferenceDensity
const CFR = GaussletBases.CartesianFinalBasisRealization

function _be_full_reference_packet()
    spec = CRD.atomic_hf_reference_packet_spec(;
        atom = "Be",
        nuclear_charge = 4.0,
        electron_count = 4,
        basis_name = "cc-pV5Z",
        lmax = 1,
        ns = 5,
        core_spacing = 1.2 / (4.0 * (5 - 1)),
        fill_shell_convention = "Be closed-shell all-electron overlap test",
    )
    return CRD.build_atomic_hf_reference_packet(spec)
end

function _atom_system(packet)
    electrons = round(Int, packet.spec.nuclear_charge)
    return (; atom_symbols = [packet.spec.atom],
        nuclear_charges = [packet.spec.nuclear_charge],
        atom_locations = [packet.spec.center],
        nup = div(electrons, 2), ndn = div(electrons, 2))
end

function _atom_basis(packet)
    spec = packet.spec
    return (; ns = spec.ns, core_spacing = spec.core_spacing,
        radius = spec.radius, reference_spacing = spec.reference_spacing,
        s_factor = spec.s_factor)
end

function _check_packet_overlap(packet, noccupied)
    base = GaussletBases.cartesian_base_working_basis(
        _atom_system(packet); basis = _atom_basis(packet), supplemented = true)
    supplement = packet.supplement
    X = CFR._terminal_residual_mixed_overlap(
        base.terminal_basis, base.parent.parent_axis_bundle_object, supplement)
    S = Matrix{Float64}(GaussletBases._cartesian_supplement_cross_overlap(
        supplement, supplement))
    @test S ≈ packet.overlap atol = 1.0e-12 rtol = 1.0e-12
    @test base.terminal_due_diligence.dimensions.base_final_dimension == size(X, 1)
    Y = packet.occupied_coefficients
    @test size(Y) == (size(S, 1), noccupied)
    @test maximum(abs, Y' * S * Y - I) < 1.0e-10
    # X holds the overlaps of the Gaussians with orthonormal gausslets. What these leave of S cannot be negative,
    # and they describe nearly all of every occupied orbital, never more than all of it.
    @test size(X, 2) == size(S, 1)
    @test all(isfinite, X)
    @test eigmin(Symmetric(S - X' * X)) >= -1.0e-10
    captured = svdvals(X * Y) .^ 2
    println("smallest part of an occupied orbital in the gausslets: ", minimum(captured))
    @test length(captured) == noccupied
    @test 0.999 < minimum(captured) && maximum(captured) <= 1 + 1.0e-10
end

@testset "Atomic reference packet overlaps" begin
    _check_packet_overlap(_be_full_reference_packet(), 2)
    _check_packet_overlap(CRD.build_atomic_hf_reference_packet(
        CRD.ne_all_electron_reference_packet_spec(ns = 5)), 5)
end

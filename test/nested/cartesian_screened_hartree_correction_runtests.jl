using LinearAlgebra
using Logging
using Test

using GaussletBases

const CRD = GaussletBases.CartesianReferenceDensity

@testset "Collinear one-electron fitted screening" begin
    GB=GaussletBases; F=GB.CartesianFinalBasisRealization; R=GB.CartesianGaussianRawBlocks
    orbital(p,z,a)=CartesianGaussianShellOrbitalRepresentation3D("$p/$z/$a",p,(0.,0.,z),[a],[1.],:axiswise_normalized_cartesian_gaussian)
    atom=CartesianGaussianShellSupplementRepresentation3D(:H_s,[orbital((0,0,0),0.,a) for a in (.8,1.6,3.2,6.4,12.8,25.6)],(;))
    C=reshape([1.,0.,0.,0.,0.,0.],:,1); z=[-1.2,0.,1.2]; e=coulomb_gaussian_expansion(doacc=false)
    w=cartesian_collinear_working_basis(z,ones(3);core_spacing=.6,transverse_spacing=.6,
        padding_parallel=3.,padding_transverse=3.,core_side=3,angular_reference_count=3,
        outer_face_count=3,tail_spacing=2.8,angular_resolution_scale=1.4,expansion=e)
    probes=CartesianGaussianShellSupplementRepresentation3D(:sp,
        [orbital(p,x,.8) for x in z for p in ((0,0,0),(1,0,0),(0,1,0))],(;))
    system=cartesian_residual_gto_mwg_system(w,z,ones(3);supplement=probes,expansion=e)
    axes=ntuple(i->GB._nested_axis_pgdg(w.parent_axis_bundles,(:x,:y,:z)[i]),3)
    borrowed=map(a->deepcopy(a.gaussian_factor_terms),axes)
    field, correction=@test_logs min_level=Logging.Warn GB._collinear_atomic_fit_screening(system,z,atom,C,[1.])
    # Any wrong position gives an ArgumentError. This one must come from the length of the row.
    @test_throws "120.0 bohr" GB._collinear_atomic_fit_screening(system,[-60.,0.,60.],atom,C,[1.])
    # V with its functions in another order: no error in the consistency of the field shows it, only the self-repulsion.
    blocks_z=[gto_overlap_matrix(system,CartesianGaussianShellSupplementRepresentation3D(:H_s,[orbital((0,0,0),x,.8)],(;))) for x in z]
    P=sum(b*b' for b in blocks_z)
    fitted=FittedReferenceHartreeField(field.matrix,field.density_coulomb_self_integral;provenance="the same field")
    one_density=(eigvecs(Symmetric(P))[:,end-2:end],eigvals(Symmetric(P))[end-2:end])
    V_right=system.hamiltonian.electron_electron_ida
    @test_logs min_level=Logging.Warn screened_hartree_correction(V_right,fitted,one_density...)
    @test_logs (:warn,) screened_hartree_correction(reverse(V_right),fitted,one_density...)
    @test all(axes[i].gaussian_factor_terms == borrowed[i] for i in 1:3)
    fit,pot=CRD._one_electron_h_reference_fits(atom,C,[1.])
    pe=CoulombGaussianExpansion(pot.coefficients,pot.exponents;del=e.del,s=e.s,c=e.c,maxu=e.maxu)
    B=gto_overlap_matrix(system,probes); blocks=[B[:,i:i] for i in (1,4,7)]
    @test B'B ≈ GB._cartesian_supplement_cross_overlap(probes,probes) atol=1e-10
    @test abs(dot(blocks[1],blocks[2])) > .1
    oracle=sum(CRD._nuclear_matrix(probes,-1.,(0.,0.,x),pe) for x in z)
    @test B'*field.matrix*B ≈ oracle atol=1e-10
    for i in (2,3,5,6,8,9) # Separate px/py checks after the sensitive residual transform.
        @test dot(B[:,i],field.matrix*B[:,i]) ≈ oracle[i,i] atol=1e-10
    end
    proxy,donor=F._r3a_qw_proxy_layers(w.parent_axis_bundles),F._r3a_qw_supplement(probes)
    for center in ((0.,0.,0.),(.2,-.3,.4))
        split=R.placed_spherical_gaussian_potential_ga_aa_blocks(proxy,donor,pe,center)
        whole=R.placed_spherical_gaussian_potential_raw_blocks(w.terminal_basis,w.parent_axis_bundles,proxy,donor,pe,center)
        @test split.GA == whole.GA && split.AA == whole.AA
        @test B'*GB.CartesianResidualGaussians.transform_augmented_operator(
            whole.GG,F._r3a_project_parent_ga(w.terminal_basis,split.GA),split.AA,system.residual)*B ≈
            CRD._nuclear_matrix(probes,-1.,center,pe) atol=1e-10
    end
    percenter=zeros(size(field.matrix))
    for x in z
        raw=R.placed_spherical_gaussian_potential_raw_blocks(w.terminal_basis,w.parent_axis_bundles,proxy,donor,pe,(0.,0.,x))
        percenter .+= GB.CartesianResidualGaussians.transform_augmented_operator(
            raw.GG,F._r3a_project_parent_ga(w.terminal_basis,raw.GA),raw.AA,system.residual)
    end
    @test field.matrix ≈ percenter atol=1e-10
    @test field.matrix*B ≈ percenter*B atol=1e-10
    @test field.matrix ≈ field.matrix' atol=1e-12
    expectations=[sum(c*(1.6/(1.6+a))^1.5*exp(-1.6*a/(1.6+a)*(x-y)^2)
        for (a,c) in zip(pot.exponents,pot.coefficients)) for x in z,y in z]
    energies=[sum(u*v*sum(c*(b*a/(b*a+t*(b+a)))^1.5*exp(-t*b*a/(b*a+t*(b+a))*(x-y)^2)
        for (t,c) in zip(e.exponents,e.coefficients)) for (b,u) in zip(fit.betas,fit.weights),
        (a,v) in zip(fit.betas,fit.weights)) for x in z,y in z]
    @test field.density_coulomb_self_integral ≈ sum(energies) atol=1e-10
    @test sum(energies) ≈ tr(energies)+2sum(energies[i,j] for i in 1:3 for j in i+1:3) atol=1e-12
    @test screened_hartree_consistency_error(correction) ≈ sum(expectations-energies) atol=1e-10
    @test screened_hartree_field_kind(correction) == :fitted_reference
    q=vec(sum(abs2,hcat(blocks...);dims=2)); V=system.hamiltonian.electron_electron_ida
    delta=screened_hartree_delta_one_body(correction); constant=screened_hartree_energy_constant(correction)
    @test Diagonal(V*q)+delta ≈ field.matrix atol=1e-10
    @test .5dot(q,V*q)+sum(dot(b,delta*b) for b in blocks)+constant ≈
        .5sum(energies)+screened_hartree_consistency_error(correction) atol=1e-10
    build(E,J=expectations)=CRD.build_additive_screened_hartree_correction(V,field,field.density_coulomb_self_integral,blocks,[[1.] for _ in z];
        component_field_expectations=J,density_pair_energies=E)
    @test build(energies).delta_one_body ≈ delta atol=1e-10
    @test_throws ArgumentError build(energies,expectations .+ 1e-4)
    bad=copy(energies); bad[1,2]+=1e-4; bad[2,1]-=1e-4
    @test_throws ArgumentError build(bad)
    @test_throws ArgumentError build(2energies)
    @test_throws ArgumentError build(fill(NaN,3,3))
    @test_throws DimensionMismatch build(energies[1:2,1:2])
    @test_throws ArgumentError CRD.build_additive_screened_hartree_correction(V,field,field.density_coulomb_self_integral,blocks,[[1.] for _ in z])
end

function _unconverged_packet(packet)
    diagnostics = merge(packet.rhf_diagnostics, (; converged = false))
    return typeof(packet)(packet.spec, packet.supplement, packet.overlap,
        packet.overlap_fingerprint, packet.occupied_coefficients,
        packet.occupations, packet.orbital_energies, packet.density_matrix,
        diagnostics, packet.density_fit, packet.potential_fit,
        packet.validation, packet.provenance)
end

function _packet_with_occupations(packet, occupations)
    return typeof(packet)(packet.spec, packet.supplement, packet.overlap,
        packet.overlap_fingerprint, packet.occupied_coefficients,
        occupations, packet.orbital_energies, packet.density_matrix,
        packet.rhf_diagnostics, packet.density_fit, packet.potential_fit,
        packet.validation, packet.provenance)
end

function _packet_with_overlap_fingerprint(packet, fingerprint)
    return typeof(packet)(packet.spec, packet.supplement, packet.overlap,
        String(fingerprint), packet.occupied_coefficients,
        packet.occupations, packet.orbital_energies, packet.density_matrix,
        packet.rhf_diagnostics, packet.density_fit, packet.potential_fit,
        packet.validation, packet.provenance)
end

function _retired_polish_packet(packet)
    fit0 = packet.potential_fit
    fit = typeof(fit0)(fit0.coefficients, fit0.exponents, fit0.radial_grid,
        fit0.radial_exact, fit0.radial_fit, fit0.radial_error,
        merge(fit0.row, (; moment_polish = (; policy_id = :retired_test,))))
    return typeof(packet)(packet.spec, packet.supplement, packet.overlap,
        packet.overlap_fingerprint, packet.occupied_coefficients,
        packet.occupations, packet.orbital_energies, packet.density_matrix,
        packet.rhf_diagnostics, packet.density_fit, fit,
        packet.validation, packet.provenance)
end

function _be_core_fixture()
    spec = CRD.be_core_reference_packet_spec(ns = 3, core_spacing = 0.15)
    packet = CRD.build_atomic_hf_reference_packet(spec)
    system = (;
        atom_symbols = ["Be"],
        nuclear_charges = [4.0],
        atom_locations = [(0.0, 0.0, 0.0)],
        nup = 2,
        ndn = 2,
    )
    basis = (;
        q = spec.ns,
        core_spacing = spec.core_spacing,
        radius = spec.radius,
        reference_spacing = spec.reference_spacing,
        d = spec.core_spacing,
        s_factor = spec.s_factor,
    )
    base = GaussletBases.cartesian_base_working_basis(
        system; basis, supplemented = true)
    ham = GaussletBases.cartesian_base_hamiltonian_assembly(base)
    J0 = CRD.atomic_reference_packet_terminal_hartree_gg(
        base, packet; source = :potential_fit)
    exact = CRD.atomic_reference_packet_terminal_hartree_gg(
        base, packet; source = :density_fit)
    return (; spec, packet, base, ham, J0, exact)
end

function _orthonormal_packet_reference(packet)
    S = Symmetric(packet.overlap)
    values, vectors = eigen(S)
    Ssqrt = vectors * Diagonal(sqrt.(values)) * transpose(vectors)
    Sinvsqrt = vectors * Diagonal(1 ./ sqrt.(values)) * transpose(vectors)
    C_final = Ssqrt * packet.occupied_coefficients
    # The energies in a packet use 45 Gaussians for 1/r.
    pair = gaussian_coulomb_pair_matrix(packet.supplement;
        expansion = coulomb_gaussian_expansion(doacc = false),
        max_orbitals = length(packet.supplement.orbitals))
    J_AA, _ = CRD._coulomb_exchange_matrices(pair, packet.density_matrix)
    J_final = Sinvsqrt' * J_AA * Sinvsqrt
    E0 = sum(packet.density_matrix .* J_AA)
    raw = GaussletBases.CartesianGaussianRawBlocks
    donor = GaussletBases.CartesianFinalBasisRealization._r3a_qw_supplement(
        packet.supplement)
    inventory = raw._axis_family_inventory(donor)
    cloud, cloud_density = CRD._packet_cloud_from_readback(packet)
    cloud_terms, _ = raw._atomic_reference_pair_density_terms(cloud, cloud_density)
    density_terms = raw._atomic_reference_hartree_potential_terms(
        cloud_terms, CRD._atomic_reference_coulomb_expansion(:compact))
    J_density_AA = raw._mixed_hartree_aa_block(donor, inventory, density_terms)
    term_type = raw._AtomicReferenceHartreePotentialTerm
    potential_terms = term_type[term_type(coefficient, exponent,
        packet.spec.center, (0, 0, 0)) for (coefficient, exponent) in
        zip(packet.potential_fit.coefficients, packet.potential_fit.exponents)]
    J_fit_AA = raw._mixed_hartree_aa_block(donor, inventory, potential_terms)
    V = Matrix{Float64}(I, size(J_final, 1), size(J_final, 2)) .+
        0.01 .* abs.(0.5 .* (J_final .+ transpose(J_final)))
    # With the self-repulsion of the exact integrals, as in a real basis.
    q0 = vec(sum(abs2.(C_final) .* transpose(packet.occupations); dims = 2))
    V = (0.5 * E0 / dot(q0, V, q0)) .* (V .+ transpose(V))
    return (; C_final, occupations = packet.occupations, J_final, V, E0,
        J_density_final = Sinvsqrt' * J_density_AA * Sinvsqrt,
        J_fit_final = Sinvsqrt' * J_fit_AA * Sinvsqrt,
        E0_fit = packet.density_fit.row.fit_self_energy)
end

function _terminal_control_reference(J)
    values, vectors = eigen(Symmetric(0.5 .* (J .+ transpose(J))))
    return reshape(vectors[:, argmax(values)], :, 1), [2.0]
end

@testset "Screened Hartree correction assembly" begin
    fixture = _be_core_fixture()
    packet_reference = _orthonormal_packet_reference(fixture.packet)

    correction = CRD.build_screened_hartree_correction(
        packet_reference.V,
        packet_reference.J_final,
        packet_reference.E0,
        packet_reference.C_final,
        packet_reference.occupations;
        packet = fixture.packet,
        source = :density_fit,
    )

    @test size(correction.delta_one_body) == size(packet_reference.V)
    @test all(isfinite, correction.delta_one_body)
    @test correction.diagnostics.V_IDA_input_symmetry_error < 1.0e-12
    @test correction.diagnostics.J0_G_input_symmetry_error < 1.0e-12
    @test correction.diagnostics.Delta_J0_symmetry_error < 1.0e-12
    @test correction.diagnostics.J0_G_finite
    @test correction.diagnostics.Delta_J0_finite
    @test correction.diagnostics.q0_charge ≈
        sum(packet_reference.occupations) atol = 1.0e-10
    @test correction.diagnostics.P0_trace ≈
        sum(packet_reference.occupations) atol = 1.0e-10
    @test correction.diagnostics.represented_orthogonality_error < 1.0e-10
    @test correction.diagnostics.direct_hartree_energy_anchor_error ≈
        0.0 atol = 1.0e-10
    @test correction.energy_accounting ==
        "Delta_J0 + C is accounted as screened direct electron-electron/Hartree interaction, not as a physical kinetic/nuclear one-body change."
    @test correction.packet_summary.atom == "Be"
    @test correction.packet_summary.density_fit_self_energy_relative_error < 1.0e-8
    @test fixture.packet.density_fit.row.potential_relative_max < 1.0e-4
    @test packet_reference.E0 ≈
        fixture.packet.density_fit.row.exact_self_energy atol = 1.0e-8

    packet_fit = CRD._build_validated_atomic_packet_screened_hartree_correction(
        packet_reference.V, packet_reference.J_fit_final, packet_reference.E0_fit,
        packet_reference.C_final, packet_reference.occupations, fixture.packet;
        source = :potential_fit,
        J0_G_exact = packet_reference.J_density_final)
    @test packet_fit.diagnostics.potential_fit_consistency_error ≈
        fixture.packet.potential_fit.row.consistency_error atol = 1.0e-10
    @test packet_fit.diagnostics.potential_fit_consistency_validation_error ≈
        0.0 atol = 1.0e-10
    @test abs(packet_fit.diagnostics.exact_reference_energy_identity_error) <= 1.0e-8
    @test_throws ArgumentError CRD.build_screened_hartree_correction(
        packet_reference.V, packet_reference.J_fit_final, packet_reference.E0_fit,
        packet_reference.C_final, packet_reference.occupations;
        source = :potential_fit)
    bad_oracle = packet_reference.J_density_final +
        1.0e-4 .* Matrix{Float64}(I, size(packet_reference.J_density_final)...)
    @test_throws ArgumentError CRD._build_validated_atomic_packet_screened_hartree_correction(
        packet_reference.V, packet_reference.J_fit_final, packet_reference.E0_fit,
        packet_reference.C_final, packet_reference.occupations, fixture.packet;
        source = :potential_fit, J0_G_exact = bad_oracle)

    packet_count = length(fixture.packet.supplement.orbitals)
    packet_embedding = CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count)
    @test sum(packet_embedding.occupations) == fixture.spec.electron_count
    exact_mapping = packet_embedding.overlap_mapping
    @test exact_mapping.stored_packet_fingerprint == fixture.packet.overlap_fingerprint
    @test exact_mapping.recomputed_packet_fingerprint == fixture.packet.overlap_fingerprint
    @test exact_mapping.mapped_block_fingerprint == fixture.packet.overlap_fingerprint
    @test exact_mapping.mapped_fingerprint_exact_match
    @test exact_mapping.max_abs_error == 0.0
    @test exact_mapping.inf_error == 0.0
    @test exact_mapping.overlap_atol == 1.0e-10
    corrupt_fingerprint = _packet_with_overlap_fingerprint(fixture.packet, "corrupt")
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        corrupt_fingerprint, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count, overlap_atol = NaN)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count, overlap_atol = Inf)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count, overlap_atol = -1.0)

    orbital_type = GaussletBases.CartesianGaussianShellOrbitalRepresentation3D
    centers = ((0.0, 0.0, -2.0), (0.0, 0.0, 2.0))
    molecular_orbitals = orbital_type[]
    for (prefix, center) in zip(("a_", "b_"), centers), orbital in fixture.packet.supplement.orbitals
        push!(molecular_orbitals, orbital_type(prefix * orbital.label,
            orbital.angular_powers, center, copy(orbital.exponents),
            copy(orbital.coefficients), orbital.primitive_normalization))
    end
    molecular_supplement = typeof(fixture.packet.supplement)(
        fixture.packet.supplement.supplement_kind, molecular_orbitals,
        fixture.packet.supplement.metadata)
    molecular_overlap = Matrix{Float64}(GaussletBases._cartesian_supplement_cross_overlap(
        molecular_supplement, molecular_supplement))
    molecular_owners = vcat(fill(1, packet_count), fill(2, packet_count))
    owner2 = (packet_count + 1):(2packet_count)
    mapped_fingerprint = CRD._matrix_fingerprint(molecular_overlap[owner2, owner2])
    equivalent_overlap = copy(molecular_overlap)
    if mapped_fingerprint == fixture.packet.overlap_fingerprint
        # Exact translation can reproduce the same bytes; one symmetric ULP makes
        # the numerical-equivalence branch deterministic without changing physics.
        equivalent_overlap[first(owner2), first(owner2)] =
            nextfloat(equivalent_overlap[first(owner2), first(owner2)])
    end
    translated_embedding = CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, molecular_supplement, equivalent_overlap, molecular_owners;
        owner_index = 2, center = centers[2], supplement_indices = owner2)
    translated_mapping = translated_embedding.overlap_mapping
    @test !translated_mapping.mapped_fingerprint_exact_match
    @test translated_mapping.mapped_block_fingerprint !=
        translated_mapping.stored_packet_fingerprint
    @test translated_mapping.inf_error < 1.0e-10
    @test translated_mapping.max_abs_error <= translated_mapping.inf_error
    @test norm(transpose(translated_embedding.Y) * equivalent_overlap *
        translated_embedding.Y - I, Inf) < 1.0e-10
    @test sum(translated_embedding.occupations) == fixture.spec.electron_count
    too_different = copy(equivalent_overlap)
    too_different[first(owner2), first(owner2)] += 2.0e-10
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, molecular_supplement, too_different, molecular_owners;
        owner_index = 2, center = centers[2], supplement_indices = owner2)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, molecular_supplement, equivalent_overlap, molecular_owners;
        owner_index = 1, center = centers[2], supplement_indices = owner2)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, molecular_supplement, equivalent_overlap, molecular_owners;
        owner_index = 2, center = (0.0, 0.0, 2.1), supplement_indices = owner2)
    wrong_basis_metadata = merge(molecular_supplement.metadata,
        (; basis_name = "wrong-basis"))
    wrong_basis_supplement = typeof(molecular_supplement)(
        molecular_supplement.supplement_kind, molecular_orbitals,
        wrong_basis_metadata)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, wrong_basis_supplement, equivalent_overlap, molecular_owners;
        owner_index = 2, center = centers[2], supplement_indices = owner2)
    packet_labels = string.(getproperty.(fixture.packet.supplement.orbitals, :label))
    px = findfirst(label -> startswith(label, "px"), packet_labels)
    py = findfirst(==("py" * packet_labels[px][3:end]), packet_labels)
    reordered_orbitals = copy(fixture.packet.supplement.orbitals)
    reordered_orbitals[px], reordered_orbitals[py] =
        reordered_orbitals[py], reordered_orbitals[px]
    reordered_supplement = typeof(fixture.packet.supplement)(
        fixture.packet.supplement.supplement_kind, reordered_orbitals,
        fixture.packet.supplement.metadata)
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        fixture.packet, reordered_supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count)
    bad_occupations = _packet_with_occupations(fixture.packet, [1.5])
    @test_throws ArgumentError CRD.atomic_reference_packet_occupied_embedding(
        bad_occupations, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count)

    C_A = reshape([1.0, 0.0, 0.0], 3, 1)
    C_B = reshape([0.6, 0.8, 0.0], 3, 1)
    occupations = [[2.0], [2.0]]
    additive_reference = CRD.represented_additive_reference_p0_q0(
        [C_A, C_B], occupations)
    additive_J = [1.2 0.1 0.0; 0.1 0.9 0.2; 0.0 0.2 0.7]
    additive_E0 = sum(additive_reference.P0 .* additive_J)
    additive_V = [1.0 0.2 0.1; 0.2 1.1 0.3; 0.1 0.3 0.8]
    additive_V .*= additive_E0 / dot(additive_reference.q0, additive_V, additive_reference.q0)
    V_before, J_before = copy(additive_V), copy(additive_J)
    additive = CRD.build_additive_screened_hartree_correction(
        additive_V, additive_J, additive_E0, [C_A, C_B], occupations)
    @test additive.diagnostics.P0_trace ≈ 4.0 atol = 1.0e-12
    @test additive.diagnostics.q0_charge ≈ 4.0 atol = 1.0e-12
    @test additive.diagnostics.additive_reference.block_traces ≈ [2.0, 2.0]
    @test additive.diagnostics.additive_reference.interpacket_occupied_overlap_max ≈ 0.6
    @test additive.diagnostics.direct_hartree_energy_anchor_error ≈ 0.0 atol = 1.0e-12
    @test isnan(additive.diagnostics.potential_fit_consistency_error)
    @test additive_V == V_before
    @test additive_J == J_before
    @test_throws ArgumentError CRD.build_additive_screened_hartree_correction(
        additive_V, additive_J, additive_E0, [C_A, 1.1 .* C_B], occupations)

    packet_expectation = sum(packet_fit.P0 .* packet_reference.J_fit_final)
    packet_fields = fill(packet_expectation, 2, 2)
    packet_energies = fill(packet_reference.E0_fit, 2, 2)
    packet_additive = CRD.build_additive_screened_hartree_correction(
        packet_reference.V, 2.0 .* packet_reference.J_fit_final,
        4.0 * packet_reference.E0_fit,
        [packet_reference.C_final, packet_reference.C_final],
        [packet_reference.occupations, packet_reference.occupations];
        packets = [fixture.packet, fixture.packet],
        component_field_expectations = packet_fields,
        density_pair_energies = packet_energies)
    packet_report = packet_additive.diagnostics.additive_reference
    @test packet_report.self_consistency_errors ≈
        fill(fixture.packet.potential_fit.row.consistency_error, 2) atol = 1.0e-10
    @test maximum(abs, packet_report.self_consistency_validation_errors) <= 1.0e-10
    @test packet_report.consistency_decomposition_total ≈
        packet_report.consistency_assembled_total atol = 1.0e-10
    @test_throws ArgumentError CRD.build_additive_screened_hartree_correction(
        packet_reference.V, 2.0 .* packet_reference.J_fit_final,
        4.0 * packet_reference.E0_fit,
        [packet_reference.C_final, packet_reference.C_final],
        [packet_reference.occupations, packet_reference.occupations];
        packets = [fixture.packet, fixture.packet])
    bad_packet_fields = copy(packet_fields)
    bad_packet_fields[1, 1] += 1.0e-4
    @test_throws ArgumentError CRD.build_additive_screened_hartree_correction(
        packet_reference.V, 2.0 .* packet_reference.J_fit_final,
        4.0 * packet_reference.E0_fit,
        [packet_reference.C_final, packet_reference.C_final],
        [packet_reference.occupations, packet_reference.occupations];
        packets = [fixture.packet, fixture.packet],
        component_field_expectations = bad_packet_fields,
        density_pair_energies = packet_energies)
    @test_throws ArgumentError CRD.build_additive_screened_hartree_correction(
        packet_reference.V, 2.0 .* packet_reference.J_fit_final,
        4.0 * packet_reference.E0_fit,
        [packet_reference.C_final, packet_reference.C_final],
        [packet_reference.occupations, packet_reference.occupations];
        packets = [fixture.packet, fixture.packet],
        component_field_expectations = packet_fields,
        density_pair_energies = packet_energies,
        consistency_atol = NaN)

    placements = [(; packet = fixture.packet, center = (-2.0, 0.0, 0.0)),
        (; packet = fixture.packet, center = (2.0, 0.0, 0.0))]
    cloud_energy = CRD.atomic_reference_packet_additive_density_energy(placements)
    @test cloud_energy.pair_energies[1, 2] ≈ cloud_energy.pair_energies[2, 1] atol = 1.0e-12
    @test cloud_energy.pair_energies[1, 1] ≈
        fixture.packet.density_fit.row.fit_self_energy atol = 1.0e-10
    @test cloud_energy.total ≈ sum(cloud_energy.pair_energies) atol = 1.0e-12
    @test cloud_energy.total ≈ cloud_energy.combined_cloud_oracle atol = 1.0e-12

    packet_raw = CRD.atomic_reference_packet_fitted_potential_raw_blocks(
        fixture.base, fixture.packet.supplement, fixture.packet)
    @test all(isfinite, packet_raw.GG) && all(isfinite, packet_raw.GA) &&
        all(isfinite, packet_raw.AA)
    @test norm(packet_raw.GG - transpose(packet_raw.GG), Inf) < 1.0e-10
    @test norm(packet_raw.AA - transpose(packet_raw.AA), Inf) < 1.0e-10
    @test abs(sum(fixture.packet.density_matrix .* packet_raw.AA) -
        fixture.packet.density_fit.row.fit_self_energy) ≈
        fixture.packet.potential_fit.row.consistency_error atol = 1.0e-10

    terminal_C, terminal_occ = _terminal_control_reference(fixture.J0)
    @test_throws ArgumentError CRD.build_atomic_packet_screened_hartree_correction(
        fixture.base,
        fixture.ham,
        fixture.packet;
        reference_coefficients = terminal_C,
        occupations = terminal_occ,
        check_density_fit_matrix = true,
    )

    shifted_center = (0.2, 0.0, 0.0)
    shifted_potential = CRD.atomic_reference_packet_terminal_hartree_gg(
        fixture.base, fixture.packet; source = :potential_fit, center = shifted_center)
    shifted_density = CRD.atomic_reference_packet_terminal_hartree_gg(
        fixture.base, fixture.packet; source = :density_fit, center = shifted_center)
    @test norm(shifted_potential - shifted_density) /
        max(norm(shifted_density), eps(Float64)) < 1.0e-3
    @test norm(shifted_potential - fixture.J0, Inf) > 1.0e-8

    cloud, cloud_density = CRD._packet_cloud_from_readback(fixture.packet)
    compact_expansion = CRD._atomic_reference_coulomb_expansion(:compact)
    explicit_density = GaussletBases.CartesianGaussianRawBlocks.atomic_reference_hartree_gg_block(
        fixture.base.terminal_basis,
        fixture.base.parent.parent_axis_bundle_object,
        cloud,
        cloud_density;
        expansion = compact_expansion)
    @test fixture.exact == explicit_density.GG
    @test explicit_density.diagnostics.coulomb_expansion_term_count == 45

    unconverged = _unconverged_packet(fixture.packet)
    @test_throws ArgumentError CRD.atomic_reference_packet_p0_q0(unconverged)
    for source in (:density_fit, :potential_fit)
        @test_throws ArgumentError CRD.atomic_reference_packet_terminal_hartree_gg(
            fixture.base, unconverged; source)
    end
    @test_throws ArgumentError CRD.atomic_reference_packet_additive_density_energy(
        [(; packet = unconverged, center = fixture.spec.center)])
    @test_throws ArgumentError CRD.build_screened_hartree_correction(
        packet_reference.V,
        packet_reference.J_final,
        packet_reference.E0,
        packet_reference.C_final,
        packet_reference.occupations;
        packet = unconverged)
    @test_throws ArgumentError CRD.build_atomic_packet_screened_hartree_correction(
        fixture.base,
        fixture.ham,
        unconverged;
        reference_coefficients = terminal_C,
        occupations = terminal_occ)
    retired = _retired_polish_packet(fixture.packet)
    @test_throws ArgumentError CRD.atomic_reference_packet_fitted_potential_raw_blocks(
        fixture.base, fixture.packet.supplement, retired)
    @test_throws ArgumentError CRD.build_atomic_packet_screened_hartree_correction(
        fixture.base, fixture.ham, retired;
        reference_coefficients = terminal_C, occupations = terminal_occ)

    packet_path = joinpath(mktempdir(), "screened_hartree_packet.jld2")
    CRD.write_atomic_hf_reference_packet(packet_path, fixture.packet)
    readback = CRD.read_atomic_hf_reference_packet(packet_path)
    readback_embedding = CRD.atomic_reference_packet_occupied_embedding(
        readback, fixture.packet.supplement, fixture.packet.overlap,
        ones(Int, packet_count); owner_index = 1, center = fixture.spec.center,
        supplement_indices = 1:packet_count)
    @test readback_embedding.Y == packet_embedding.Y
    @test readback_embedding.overlap_mapping == packet_embedding.overlap_mapping

    @test_throws DimensionMismatch CRD.build_atomic_packet_screened_hartree_correction(
        fixture.base,
        fixture.ham,
        fixture.packet;
        reference_coefficients = terminal_C[1:(end - 1), :],
        occupations = terminal_occ,
    )
end
@testset "Additive screening storage and scalar reduction" begin
    D = GaussletBases.CartesianReferenceDensity
    blocks = [[1. 0.; 0. 1.; 0. 0.], [.6 0.; .8 0.; 0. 1.]]
    occupations = [[.25, 1.5], [.5, 0.]]
    ref = D.represented_additive_reference_p0_q0(blocks, occupations)
    combined = D.represented_reference_p0_q0(hcat(blocks...), vcat(occupations...))
    separate = [D.represented_reference_p0_q0(C,o) for (C,o) in zip(blocks,occupations)]
    @test ref.P0 == combined.P0 && ref.q0 == combined.q0
    @test ref.block_traces ≈ [x.trace for x in separate] atol=1e-14 rtol=0
    @test ref.trace_loss ≈ sum(x.trace_loss for x in separate) atol=1e-14 rtol=0
    @test ref.occupied_orthogonality_error == maximum(x.occupied_orthogonality_error for x in separate)
    @test ref.cross_overlap_max ≈ .8
    @test_throws DimensionMismatch D.represented_additive_reference_p0_q0(blocks, [[1.],[1.,2.,3.]])
    @test_throws DimensionMismatch D.represented_additive_reference_p0_q0([ones(2,1),ones(3,1)], [[1.],[1.]])
    for (C,o) in ((fill(NaN,3,1),[1.]),(ones(3,1),[Inf]),(ones(3,1),[-1.]))
        @test_throws ArgumentError D.represented_additive_reference_p0_q0([C],[o])
    end
    A=Float32[1e20 2; 3 4]; B=Float32[1e20 5; 6 7]
    @test D._screened_hartree_trace_product(A,B) ≈ sum(Float64.(A).*Float64.(B))
    @test_throws DimensionMismatch D._screened_hartree_trace_product(ones(2,3),ones(3,2))
    @test_throws MethodError D._screened_hartree_trace_product(ones(2),ones(2))
    @test D._screened_hartree_trace_product(zeros(0,0),zeros(0,0)) === 0.0
    @test_throws InexactError D._screened_hartree_trace_product(fill(1+im,2,2),ones(2,2))
    C=fill(inv(sqrt(128.)),128,1); Cs=fill(C,10); os=[[1.] for _ in 1:10]
    D.represented_additive_reference_p0_q0(Cs,os)
    @test (@allocated D.represented_additive_reference_p0_q0(Cs,os)) < 10*8*128^2
    X=ones(128,128); D._screened_hartree_trace_product(X,X)
    @test (@allocated D._screened_hartree_trace_product(X,X)) < sizeof(X)
end

@testset "Sharp densities far from the origin" begin
    # The integrals depend only on the distances between the three centers.
    raw = GaussletBases.CartesianGaussianRawBlocks
    between_gaussians(x, power) = raw._mixed_hartree_polynomial_factor_integral(
        1.0e3, x, 1, 1.0, 1.0e3, x + 0.01, 1, 1.0, 1.0e8, x - 0.02, power)
    between_gausslets(x, power) = raw._mixed_hartree_primitive_polynomial_factor(
        Gaussian(center = x, width = 0.02), Gaussian(center = x + 0.01, width = 0.02), 1.0e8, x - 0.02, power)
    for integral in (between_gaussians, between_gausslets), x in (10.0, 1000.0), power in (1, 2)
        @test integral(x, power) ≈ integral(0.0, power) rtol = 1.0e-9
    end
end

@testset "The file of a Hamiltonian with protected Gaussians" begin
    n = 8
    h, V = Matrix(Diagonal(collect(1.0:n))), Matrix(Diagonal(fill(0.5, n)))
    # The names stand here in full, because files that exist use them. Each has another value.
    diagnostics = (; B_min = 0.91, B_median = 0.97, B_max = 1.0, F_S_F_identity_error = 1.0e-10, Z_S_M_Qperp_error = 2.0e-10, Qperp_identity_error = 3.0e-10,
        protected_span_min_sv = 0.99, L_identity_error = 4.0e-10, M_L_diag_delta_max = 5.0e-10, M_L_offdiag_max = 6.0e-10, M_L_fro_delta = 7.0e-10,
        H1_L_symmetry_error = 8.0e-10, Vee_L_symmetry_error = 9.0e-10, B_lt_0p999 = 5, B_lt_0p99 = 4, B_lt_0p98 = 3, B_lt_0p95 = 2, B_lt_0p9 = 1)
    provenance = (; source_artifact = "synthetic.jld2", source_commit = "one", current_commit = "two")
    basis_controls = (; nesting = :pqs, ns = 5, core_spacing = 0.3, s_factor = 1.25, basisname = "synthetic", lmax = 1)
    geometry_inputs = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.5)])
    coulomb_expansion = GaussletBases._cartesian_coulomb_expansion_summary(:compact, coulomb_gaussian_expansion(doacc = false))
    given = (; diagnostics, provenance, basis_controls, geometry_inputs)
    write(path; changes...) = GaussletBases.write_protected_localized_ida_hamiltonian(path; H1_L = h, Vee_L = V, nup = 1, ndn = 1, nuclear_charges = [1.0],
        nuclear_positions = [0.0 0.0 0.5], sector_counts = (; base = n, compact_R = 0, protected_Z = 0, broad_Z = 0), coulomb_expansion, given..., changes...)
    mktempdir() do folder
        path = joinpath(folder, "member.jld2")
        # The writer refuses what the reader could not read. Only `s_factor` may be missing: older files lack it.
        for (group, entries) in pairs(given), name in setdiff(keys(entries), (:s_factor,))
            @test_throws ArgumentError write(path; (; group => Base.structdiff(entries, NamedTuple{(name,)}))...)
        end
        @test_throws ArgumentError write(path; coulomb_expansion = Base.structdiff(coulomb_expansion, (; policy = 0)))
        @test !isfile(path)
        write(path)
        loaded = GaussletBases.read_protected_localized_ida_hamiltonian(path)
        @test loaded.H1_L == h && loaded.Vee_L == V
        @test (loaded.nup, loaded.ndn, loaded.nuclear_charges, loaded.nuclear_positions) == (1, 1, [1.0], [0.0 0.0 0.5])
        @test (loaded.diagnostics, loaded.provenance, loaded.coulomb_expansion) == (diagnostics, provenance, coulomb_expansion)
        @test (loaded.basis_controls, loaded.geometry_inputs) == (Base.structdiff(basis_controls, (; s_factor = 0)), geometry_inputs)
        jldopen(path, "r+") do file
            for (group, entries) in pairs(given), (name, value) in pairs(entries)
                saved = file["$group/$name"]
                @test (saved isa AbstractString ? Symbol(saved) : saved) == (value isa AbstractString ? Symbol(value) : value)
            end
            # V is divided by the integrals of the functions. A file that says otherwise is not read.
            @test file["interaction_divided_by_integrals"]
            delete!(file, "interaction_divided_by_integrals")
            file["interaction_divided_by_integrals"] = false
        end
        @test_throws ArgumentError GaussletBases.read_protected_localized_ida_hamiltonian(path)
    end
end

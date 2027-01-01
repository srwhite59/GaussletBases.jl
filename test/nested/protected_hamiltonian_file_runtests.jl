@testset "The file of a Hamiltonian with protected Gaussians" begin
    n = 8
    h, V = Matrix(Diagonal(collect(1.0:n))), Matrix(Diagonal(fill(0.5, n)))
    controls = (; nesting = :pqs, ns = 5, core_spacing = 0.3, s_factor = 1.0, basisname = "synthetic", lmax = 1)
    geometry = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.0)])
    diagnostics = (; (name => 0.0 for name in GaussletBases._PROTECTED_LOCALIZED_FLOAT_DIAGNOSTICS)...,
        (name => 0 for name in GaussletBases._PROTECTED_LOCALIZED_INT_DIAGNOSTICS)...)
    write(path; diagnostics = diagnostics) = GaussletBases.write_protected_localized_ida_hamiltonian(path; H1_L = h, Vee_L = V, nup = 1, ndn = 1,
        nuclear_charges = [1.0], nuclear_positions = [0.0 0.0 0.0], sector_counts = (; base = n, compact_R = 0, protected_Z = 0, broad_Z = 0), diagnostics,
        provenance = (; source_artifact = "synthetic.jld2", source_commit = "one", current_commit = "two"), basis_controls = controls,
        geometry_inputs = geometry, coulomb_expansion = GaussletBases._cartesian_coulomb_expansion_summary(:compact, coulomb_gaussian_expansion(doacc = false)))
    mktempdir() do folder
        path = joinpath(folder, "member.jld2")
        # The writer refuses what the reader could not read.
        @test_throws ArgumentError write(path; diagnostics = Base.structdiff(diagnostics, (; B_min = 0.0)))
        @test !isfile(path)
        write(path)
        loaded = GaussletBases.read_protected_localized_ida_hamiltonian(path)
        @test loaded.H1_L == h && loaded.Vee_L == V
        @test (loaded.nup, loaded.ndn, loaded.nuclear_charges) == (1, 1, [1.0])
        # V is divided by the integrals of the functions. A file that says otherwise is not read.
        jldopen(path, "r+") do file
            @test file["interaction_divided_by_integrals"]
            delete!(file, "interaction_divided_by_integrals")
            file["interaction_divided_by_integrals"] = false
        end
        @test_throws ArgumentError GaussletBases.read_protected_localized_ida_hamiltonian(path)
    end
end

# The reference must list every public name, and the programs on the front pages must run.

# Public names that the reference leaves out. Nothing uses them, and they go with the
# other unused names.
const _NAMES_NOT_IN_REFERENCE = (
    :OneCenterAtomicNestedStructureDiagnostics,
    :QiuWhiteHybridOrbital3D,
    :ShellLocalAngularProfileKey,
    :diagnose_qwrg_residual_space,
    :one_center_atomic_nested_structure_diagnostics,
    :one_center_atomic_nested_structure_report,
)

# All names in the ```@docs blocks of the reference. Building the website fails if one of
# them has no documentation.
function _names_in_reference()
    listed = Symbol[]
    for page in readdir(joinpath(_PROJECT_ROOT, "docs", "src", "reference"); join = true)
        for block in eachmatch(r"^```@docs\n(.*?)^```"ms, read(page, String))
            append!(listed, Symbol.(filter(!isempty, strip.(split(block[1], '\n')))))
        end
    end
    return listed
end

# Runs the first program of a page and returns the module in which it ran.
function _run_first_program(page...)
    program = match(r"^```julia\n(.*?)^```"ms, read(joinpath(_PROJECT_ROOT, page...), String))[1]
    sandbox = Module()
    include_string(sandbox, program, last(page))
    return sandbox
end

@testset "Documents" begin
    @testset "The reference lists every public name once" begin
        listed = _names_in_reference()
        public = filter(!=(:GaussletBases), names(GaussletBases))
        @test allunique(listed)
        @test issetequal(setdiff(public, listed), _NAMES_NOT_IN_REFERENCE)
    end

    @testset "The program on the page of projected q-shells runs" begin
        ran = _run_first_program("docs", "src", "manual", "projected_q_shells.md")
        H, V = Base.invokelatest(() -> (Matrix(ran.h1), Matrix(ran.Vee)))
        energy = eigmin(Symmetric(H)) + ran.E_nn
        @test V ≈ V'
        # The exact energy of H2+ at a distance of 2 bohr. The basis of the page is small.
        @test -0.6026342 < energy < -0.55
        @test Base.invokelatest(size, H) == size(V)
    end
end

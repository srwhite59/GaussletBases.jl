# The reference must list every public name, and the programs in the README, in the manual and in the descriptions must run.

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

# Runs the programs of a page one after the other in the module `reader`, like a person who copies them, and returns the
# numbers that they print.
function _printed_numbers(reader::Module, page...)
    text = read(joinpath(_PROJECT_ROOT, page...), String)
    printed = mktemp() do path, file
        redirect_stdout(file) do
            for program in eachmatch(r"^```julia\n(.*?)^```"ms, text)
                occursin("Pkg.add", program[1]) || include_string(reader, program[1], last(page))
            end
        end
        close(file)
        read(path, String)
    end
    return [parse(Float64, number.match) for number in eachmatch(r"-?\d+(\.\d+)?(e-?\d+)?", printed)]
end

# Says whether the printed numbers are those of the page, `expected`, to all their digits, and whether the page has them.
function _as_on_the_page(printed, expected, page...)
    text = replace(read(joinpath(_PROJECT_ROOT, page...), String), "−" => "-", "," => "")
    length(printed) == length(expected) || return false
    return all(zip(printed, expected)) do (number, digits)
        decimals = occursin('.', digits) ? length(split(digits, '.')[2]) : 0
        abs(number - parse(Float64, digits)) <= 0.6 * 10.0^-decimals && occursin(Regex("(?<![\\d.])\\Q$digits\\E(?!\\d)"), text)
    end
end

# The description of a public name, one text for each method that has its own.
function _descriptions(name)
    binding = Base.Docs.Binding(GaussletBases, name)
    stored = Base.Docs.meta(binding.mod)                    # a part of the library that is a module of its own keeps its own descriptions
    return haskey(stored, binding) ? [join(description.text) for description in values(stored[binding].docs)] : String[]
end

# The programs in the description of a public name.
_programs_in_description(name) = [String(program[1]) for text in _descriptions(name) for program in eachmatch(r"^```julia\n(.*?)^```"ms, text)]

# Words such as V_ii in running text, outside code, formulas and addresses. On the website the text between two underscores comes out in italics, and links
# break.
function _bare_underscores(text)
    running = replace(text, r"^```.*?^```"ms => "", r"``[^`]+``" => "", r"`[^`]*`" => "", r"^    .*$"m => "", r"\]\([^)]*\)" => "", r"https?://\S+" => "")
    return [word.match for word in eachmatch(r"[\w)]+_[\w({]+", running)]
end

@testset "Documents" begin
    @testset "The reference lists every public name once" begin
        listed = _names_in_reference()
        public = filter(!=(:GaussletBases), names(GaussletBases))
        @test allunique(listed)
        @test issetequal(setdiff(public, listed), _NAMES_NOT_IN_REFERENCE)
    end

    @testset "No underscores in running text" begin
        for name in names(GaussletBases), text in _descriptions(name)
            @test isempty(_bare_underscores(text))
        end
        for (folder, _, files) in walkdir(joinpath(_PROJECT_ROOT, "docs", "src")), file in filter(endswith(".md"), files)
            @test isempty(_bare_underscores(read(joinpath(folder, file), String)))
        end
    end

    live = timing_live_enabled()
    set_timing_live!(false)                    # otherwise the library's own times stand among the numbers

    @testset "The program in the README gives the energy in the text" begin
        @test _as_on_the_page(_printed_numbers(Module(), "README.md"), ["-1.13325"], "README.md")
    end

    @testset "The programs of the manual give the numbers in the text" begin
        reader = Module()                      # some pages use functions of the pages before
        numbers = [
            "first_steps.md" => ["36", "-2.8616799956", "945", "-1.13325", "-1.17382", "6.41"],
            "manual/atoms.md" => ["0", "1.5000004", "1", "2.5000026", "-128.5470981", "-2.8790287"],
            "manual/angular_gausslets.md" => ["768", "-2.86168", "-2.90351", "1.384"],
            "manual/molecules.md" => ["-7.98535", "0.04928", "0.0148", "1205", "-2.18305", "1803"],
            "manual/reference_density_hartree_screening.md" => ["-14.58618", "-14.56530"],
            "manual/pair_correction.md" => ["3.544", "-45.74", "-46.30", "194", "-14.573023", "0.817", "0.635",
                "1.144", "0.046", "0.239", "0.000", "0.007", "0.000"],
            "reference/molecules.md" => ["1.5010"],
        ]
        source = joinpath(_PROJECT_ROOT, "docs", "src")
        for folder in ("", "manual", "reference"), file in filter(endswith(".md"), readdir(joinpath(source, folder)))
            page = joinpath(folder, file)
            occursin(r"^```julia$"m, read(joinpath(source, page), String)) || continue
            @test page in first.(numbers)          # a page with programs is in this list
        end

        for (page, expected) in numbers
            @testset "$page" begin
                place = ("docs", "src", split(page, '/')...)
                @test _as_on_the_page(_printed_numbers(reader, place...), expected, place...)
            end
        end
    end

    with_program = filter(name -> !isempty(_programs_in_description(name)), names(GaussletBases))
    @testset "The program in the description of $name runs" for name in with_program
        for program in _programs_in_description(name)
            sandbox = Module()
            Core.eval(sandbox, :(using GaussletBases, LinearAlgebra))
            @test (include_string(sandbox, program, string(name)); true)
        end
    end

    set_timing_live!(live)
end

using GaussletBases

comparison = pqs_h2plus_comparison(
    independent_reference_total_energy_hartree = -0.6026342144949465,
)
fields = fieldnames(PQSH2PlusRow)
# A test that includes this file has arguments of its own.
started_directly = abspath(PROGRAM_FILE) == @__FILE__
output_path = started_directly && !isempty(ARGS) ? abspath(only(ARGS)) : joinpath(tempdir(), "pqs_h2plus_table1.tsv")
open(output_path, "w") do io
    println(io, join(string.(fields), '\t'))
    for row in comparison.rows
        println(io, join((repr(getfield(row, field)) for field in fields), '\t'))
    end
end

for row in comparison.rows
    println(row.basis, ": dimension=", row.dimension,
        ", capture=", row.capture,
        ", total energy=", row.total_energy_hartree,
        ", total error=", row.total_error_hartree)
end
println("TSV: ", output_path)

comparison

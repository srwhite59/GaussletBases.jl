"""
    LegacyAtomicGaussianShell

One shell of a Gaussian set: the angular momentum `l`, the `exponents`, the `widths` (1/√(2 exponent)) and the `coefficients` of the
contraction.
"""
struct LegacyAtomicGaussianShell
    l::Int
    exponents::Vector{Float64}
    widths::Vector{Float64}
    coefficients::Vector{Float64}
end

"""
    LegacyAtomicGaussianSupplement

The Gaussians of a named set for one atom, from [`legacy_atomic_gaussian_supplement`](@ref). `shells` holds them all, as
`LegacyAtomicGaussianShell`. `basis_representation(set).orbitals` gives them as functions in space.

The other fields describe the s functions: `primitive_exponents`, `primitive_widths` and `primitive_gaussians` (along one axis, with height 1) for
the single Gaussians, in the columns of `contraction_matrix` what each function in space holds of them if they are normalized in space, and in `widths` and `gaussians`
one Gaussian for each function, with the same mean square width along an axis. To combine `primitive_gaussians`, multiply row i of the matrix by (2α_i/π)^(3/4).
"""
struct LegacyAtomicGaussianSupplement
    atom::String
    basis_name::String
    basisfile::String
    lmax::Int
    shells::Vector{LegacyAtomicGaussianShell}
    primitive_exponents::Vector{Float64}
    primitive_widths::Vector{Float64}
    primitive_gaussians::Vector{Gaussian}
    contraction_matrix::Matrix{Float64}
    widths::Vector{Float64}
    gaussians::Vector{Gaussian}
    uncontracted::Bool
    max_width::Union{Nothing, Float64}
end

"""
    LegacyBondAlignedDiatomicGaussianSupplement

One Gaussian set on two equal nuclei, from [`legacy_bond_aligned_diatomic_gaussian_supplement`](@ref).
"""
struct LegacyBondAlignedDiatomicGaussianSupplement
    atomic_source::LegacyAtomicGaussianSupplement
    nuclei::Vector{NTuple{3,Float64}}
    max_width::Union{Nothing, Float64}
end

"""
    LegacyBondAlignedHeteronuclearGaussianSupplement

Gaussian sets on two different nuclei, from [`legacy_bond_aligned_heteronuclear_gaussian_supplement`](@ref).
"""
struct LegacyBondAlignedHeteronuclearGaussianSupplement
    atomic_sources::NTuple{2,LegacyAtomicGaussianSupplement}
    nuclei::Vector{NTuple{3,Float64}}
    max_width::Union{Nothing, Float64}
end

const _NamedGaussianSet = Union{
    LegacyAtomicGaussianSupplement,
    LegacyBondAlignedDiatomicGaussianSupplement,
    LegacyBondAlignedHeteronuclearGaussianSupplement,
}

# The function (x-X)^lx (y-Y)^ly (z-Z)^lz Σ_k c_k N_k exp(-ζ_k r²), with the normalized Gaussians around `center` = (X, Y, Z).
struct _AtomicCartesianShellOrbital3D
    label::String
    lx::Int
    ly::Int
    lz::Int
    exponents::Vector{Float64}
    coefficients::Vector{Float64}
    center::NTuple{3,Float64}
end

struct _CartesianShellSupplement3D
    orbitals::Vector{_AtomicCartesianShellOrbital3D}
end

# The names and the powers of x, y and z of all functions with angular momentum l: dxx, dyy, dzz, dxy, … and from l = 3 on f_x3_, f_y3_, f_z3_, f_x2y_, …
function _atomic_cartesian_shell_labels(l::Int)
    0 <= l <= 6 || throw(ArgumentError("functions in space are only made up to l = 6, got l = $l"))
    l == 0 && return [("s", (0, 0, 0))]
    powers = [(lx, ly, l - lx - ly) for lx in l:-1:0 for ly in (l - lx):-1:0]
    sort!(powers; by = p -> count(!iszero, p))
    written(p) = l < 3 ? join(repeat(axis, n) for (axis, n) in zip("xyz", p)) :
        "_" * join(string(axis, n == 1 ? "" : n) for (axis, n) in zip("xyz", p) if n > 0) * "_"
    return [("spdfghi"[l + 1] * written(p), p) for p in powers]
end

# The functions in space of a set at `center`, numbered for each kind. `max_width` leaves out the wider Gaussians of a contraction, and a shell
# only if none is left.
function _cartesian_shell_orbitals(set::LegacyAtomicGaussianSupplement, center, prefix = "", max_width = nothing)
    orbitals = _AtomicCartesianShellOrbital3D[]
    numbers = Dict{String,Int}()
    for shell in set.shells
        allequal(length.((shell.exponents, shell.widths, shell.coefficients))) ||
            throw(DimensionMismatch("a shell of the Gaussian set does not have one width and one coefficient for each exponent"))
        labels = _atomic_cartesian_shell_labels(shell.l)        # stops above l = 6, even if `max_width` leaves out the shell
        keep = max_width === nothing ? eachindex(shell.widths) : findall(<=(max_width), shell.widths)
        isempty(keep) && continue
        for coefficients in _legacy_contraction(shell.coefficients[keep], set.uncontracted), (kind, powers) in labels
            numbers[kind] = get(numbers, kind, 0) + 1
            push!(orbitals, _AtomicCartesianShellOrbital3D(string(prefix, kind, numbers[kind]), powers..., shell.exponents[keep], coefficients, center))
        end
    end
    return orbitals
end

# The coefficients of each function of a shell. Without a contraction each Gaussian is a function.
_legacy_contraction(coefficients, uncontracted) = uncontracted ? collect.(eachcol(Matrix(1.0I, length(coefficients), length(coefficients)))) : [normalize(coefficients)]

function _atomic_cartesian_shell_supplement_3d(data::LegacyAtomicGaussianSupplement)
    place = isempty(data.primitive_gaussians) ? 0.0 : first(data.primitive_gaussians).center_value
    return _CartesianShellSupplement3D(_cartesian_shell_orbitals(data, (place, place, place)))
end

_legacy_sources(data::LegacyBondAlignedDiatomicGaussianSupplement) = (data.atomic_source, data.atomic_source)
_legacy_sources(data::LegacyBondAlignedHeteronuclearGaussianSupplement) = data.atomic_sources

function _bond_aligned_diatomic_cartesian_shell_supplement_3d(data)
    length(data.nuclei) == 2 || throw(ArgumentError("a Gaussian set on two nuclei needs two positions, not $(length(data.nuclei))"))
    return _CartesianShellSupplement3D(reduce(vcat, map(_legacy_sources(data), data.nuclei, ("a_", "b_")) do source, center, prefix
        _cartesian_shell_orbitals(source, center, prefix, data.max_width)
    end))
end

_show_max_width(io, data) = print(io, data.max_width === nothing ? ")" : ", max_width=$(data.max_width))")

function Base.show(io::IO, data::LegacyAtomicGaussianSupplement)
    print(io, "LegacyAtomicGaussianSupplement(atom=\"", data.atom, "\", basis=\"", data.basis_name, "\", lmax=", data.lmax,
        ", shell_ls=", sort!(unique(shell.l for shell in data.shells)), ", nshells=", length(data.shells),
        ", nactive_primitive=", length(data.primitive_gaussians), ", nactive_contracted=", length(data.gaussians), ", uncontracted=", data.uncontracted)
    _show_max_width(io, data)
end

function Base.show(io::IO, data::LegacyBondAlignedDiatomicGaussianSupplement)
    source = data.atomic_source
    print(io, "LegacyBondAlignedDiatomicGaussianSupplement(atom=\"", source.atom, "\", basis=\"", source.basis_name, "\", lmax=", source.lmax,
        ", nuclei=", data.nuclei, ", nshells=", length(source.shells), ", uncontracted=", source.uncontracted)
    _show_max_width(io, data)
end

function Base.show(io::IO, data::LegacyBondAlignedHeteronuclearGaussianSupplement)
    a, b = data.atomic_sources
    print(io, "LegacyBondAlignedHeteronuclearGaussianSupplement(atoms=", (a.atom, b.atom), ", bases=", (a.basis_name, b.basis_name), ", lmax=", max(a.lmax, b.lmax),
        ", nuclei=", data.nuclei, ", nshells=", length.((a.shells, b.shells)), ", uncontracted=", (a.uncontracted, b.uncontracted))
    _show_max_width(io, data)
end

function _legacy_basisfile_path(; basisfile::Union{Nothing, AbstractString} = nothing)
    basisfile !== nothing && return String(basisfile)
    named = get(ENV, "GAUSSLETBASES_BASISSETS_PATH", "")
    isempty(named) || return named
    vendored = _package_data_path("legacy", "BasisSets")
    return isfile(vendored) ? vendored : joinpath(homedir(), "BasisSets")
end

function _legacy_basis_angular_momentum(label::AbstractString)
    l = findfirst(lowercase(label), "spdfghijk")
    l === nothing && throw(ArgumentError("unsupported angular-momentum label \"$label\" in legacy basis file"))
    return first(l) - 1
end

# A shell as it stands in the file: l, the exponents, and one column of coefficients for each contracted function.
function _legacy_shell_columns(l::Int, rows::Vector{Vector{Float64}}, name::AbstractString)
    isempty(rows) && throw(ArgumentError("$name has a shell without primitives"))
    allequal(length.(rows)) || throw(ArgumentError("$name has a shell whose lines differ in their number of coefficients"))
    exponents = first.(rows)
    all(>(0), exponents) && all(row -> all(isfinite, row), rows) ||
        throw(ArgumentError("$name has an exponent that is not positive, or a number that is not finite"))
    return [(l, copy(exponents), [row[column] for row in rows]) for column in 2:length(first(rows))]
end

"""
    _legacy_basis_shells(atom, basis_name; basisfile = nothing) -> (shells, path)

Read one Gaussian basis set. The block starts with `#BASIS SET: <atom> <name>` and ends at the next line `#BASIS SET: …`, at
`END` or at the end of the file. In it a line `C    S` starts a shell, and each further line holds an exponent and one
coefficient for each contracted function. A shell with several columns gives one entry `(l, exponents, coefficients)` for each
column. Empty lines and comments (`#` or `!`) are skipped. Any other line stops the reader.
"""
function _legacy_basis_shells(
    atom::AbstractString,
    basis_name::AbstractString;
    basisfile::Union{Nothing, AbstractString} = nothing,
)
    path = _legacy_basisfile_path(; basisfile = basisfile)
    isfile(path) || throw(ArgumentError("legacy basis file not found at \"$path\""))
    name = "basis set \"$basis_name\" of $atom in \"$path\""
    header(line) = match(r"^\s*#\s*BASIS\s+SET\s*:\s*([A-Za-z]{1,2})\s+(\S.*?)\s*$"i, line)
    # The Basis Set Exchange writes the numbers of functions in such a line, not the name. Below a header it is only a comment.
    nameless_header(line) = occursin(r"^\s*#\s*BASIS\s+SET\b"i, line)
    lines = readlines(path)
    start = findfirst(lines) do line
        found = header(line)
        found !== nothing && lowercase.((found[1], found[2])) == lowercase.((atom, basis_name))
    end
    if start === nothing
        sets = [String(found[2]) for found in header.(lines) if found !== nothing && lowercase(found[1]) == lowercase(atom)]
        throw(ArgumentError("could not find $name. " * (isempty(sets) ? "It has no set for $atom" : "It has " * join(unique(sets), ", ")) *
            ". `basisfile` names a file with sets of your own"))
    end

    shells = Tuple{Int, Vector{Float64}, Vector{Float64}}[]
    l, rows = nothing, Vector{Float64}[]
    for line in Iterators.drop(lines, start)
        next_set = header(line) !== nothing || (l !== nothing && nameless_header(line))
        (next_set || occursin(r"^\s*END\s*$"i, line)) && break
        words = split(line)
        (isempty(words) || startswith(words[1], r"[#!]")) && continue
        numbers = tryparse.(Float64, words)
        if length(words) == 2 && occursin(r"^[A-Za-z]$", words[2]) && lowercase(words[1]) == lowercase(atom)
            l === nothing || append!(shells, _legacy_shell_columns(l, rows, name))
            l, rows = _legacy_basis_angular_momentum(words[2]), Vector{Float64}[]
        elseif l !== nothing && length(words) >= 2 && !any(isnothing, numbers)
            push!(rows, Float64.(numbers))
        else
            throw(ArgumentError("cannot read the line \"$line\" of $name"))
        end
    end
    l === nothing && throw(ArgumentError("$name has no shells"))
    return append!(shells, _legacy_shell_columns(l, rows, name)), path
end

# One Gaussian for each s function, with its mean square width along an axis.
function _legacy_contracted_gaussian_representatives(primitive_gaussians, contraction_matrix)
    set = PrimitiveSet1D(AbstractPrimitiveFunction1D[gaussian for gaussian in primitive_gaussians]; name = :legacy_supplement_primitives)
    # The integrals in space: along x the integral with 1, x or x², along y and z the overlaps.
    along_axis = overlap_matrix(set)
    overlap, position, x2 = along_axis .^ 3, position_matrix(set) .* along_axis .^ 2, _x2_matrix(set) .* along_axis .^ 2
    return map(eachcol(contraction_matrix)) do c
        electrons = dot(c, overlap * c)
        electrons > 1.0e-12 || throw(ArgumentError("legacy contracted supplement requires nonzero contracted norm"))
        center = dot(c, position * c) / electrons
        variance = dot(c, x2 * c) / electrons - center^2
        variance > 1.0e-12 || throw(ArgumentError("legacy contracted supplement requires positive contracted variance"))
        Gaussian(; center, width = sqrt(2.0 * variance))
    end
end

"""
    legacy_atomic_gaussian_supplement(atom, basis_name; lmax = 0, basisfile = nothing, center = 0.0,
                                      uncontracted = false, max_width = nothing)

Reads a Gaussian basis set by its name, for example `("Be", "cc-pVQZ")`, up to the angular momentum `lmax`. The gausslet bases take at
most `lmax = 6`.

With `uncontracted = true` each Gaussian of the set becomes a function of its own. One that several contracted functions share counts once.
`max_width` leaves out all Gaussians that are wider, where the width is 1/√(2 exponent). The functions stand at the
point (`center`, `center`, `center`).

The sets are read from `basisfile`. If you give none, they come from the file that the environment variable `GAUSSLETBASES_BASISSETS_PATH`
names, or else from the library's own file. The page [Orbitals from PySCF](../manual/external_cartesian_gto_transfer.md) shows how orbitals
in such a set are taken into a gausslet basis.

A file of your own has the format of NWChem, as the Basis Set Exchange writes it, with two changes. After `#BASIS SET:` the first line of
each set must have the atom and the name of the set. And a shell `SP`, as in 6-31G, must be split into an `S` and a `P` shell:

    #BASIS SET: He my-set
    He    S
          4.0        0.5
          0.9        0.6
    He    P
          1.2        1.0
    END

A line `He    S` begins a shell. Each line below it has an exponent and a coefficient for each contracted function.
"""
function legacy_atomic_gaussian_supplement(
    atom::AbstractString,
    basis_name::AbstractString;
    lmax::Integer = 0,
    basisfile::Union{Nothing, AbstractString} = nothing,
    center::Real = 0.0,
    uncontracted::Bool = false,
    max_width::Union{Nothing, Real} = nothing,
)
    lmax >= 0 || throw(ArgumentError("legacy_atomic_gaussian_supplement requires lmax >= 0"))
    columns, path = _legacy_basis_shells(atom, basis_name; basisfile)
    shells = LegacyAtomicGaussianShell[]
    seen = Set{Tuple{Int,Float64}}()
    for (l, exponents, coefficients) in columns
        if !uncontracted            # files from the Basis Set Exchange list every exponent of an atom for each function, many with the coefficient 0
            used = findall(!iszero, coefficients)
            isempty(used) && throw(ArgumentError("a function of the basis \"$basis_name\" for atom \"$atom\" has only zeros as coefficients"))
            exponents, coefficients = exponents[used], coefficients[used]
        end
        l <= lmax || continue
        widths = [inv(sqrt(2.0 * exponent)) for exponent in exponents]
        keep = max_width === nothing ? collect(eachindex(widths)) : findall(<=(Float64(max_width)), widths)
        # Several contracted functions may share their Gaussians. Without the contraction each counts once.
        uncontracted && filter!(i -> (l, exponents[i]) in seen ? false : (push!(seen, (l, exponents[i])); true), keep)
        isempty(keep) || push!(shells, LegacyAtomicGaussianShell(l, exponents[keep], widths[keep], coefficients[keep]))
    end
    isempty(shells) && throw(
        ArgumentError("legacy basis \"$basis_name\" for atom \"$atom\" contains no shells at or below lmax = $lmax after filtering"))
    s_shells = filter(shell -> shell.l == 0, shells)
    isempty(s_shells) && throw(
        ArgumentError("current atomic legacy supplement needs at least one centered s shell in \"$basis_name\" for atom \"$atom\""))

    exponents, widths = reduce(vcat, shell.exponents for shell in s_shells), reduce(vcat, shell.widths for shell in s_shells)
    contraction_matrix = cat((reduce(hcat, _legacy_contraction(shell.coefficients, uncontracted)) for shell in s_shells)...; dims = (1, 2))
    primitive_gaussians = [Gaussian(; center, width) for width in widths]
    # Its coefficients belong to Gaussians that are normalized in space, and the ones here have the height 1.
    heights = (2 .* exponents ./ pi) .^ (3 / 4)
    gaussians = _legacy_contracted_gaussian_representatives(primitive_gaussians, heights .* contraction_matrix)
    return LegacyAtomicGaussianSupplement(atom, basis_name, path, lmax, shells, exponents, widths, primitive_gaussians, contraction_matrix,
        [gaussian.width for gaussian in gaussians], gaussians, uncontracted, max_width)
end

"""
    legacy_bond_aligned_diatomic_gaussian_supplement(atom, basis_name, nuclei; lmax = 0, basisfile = nothing,
                                                     uncontracted = false, max_width = nothing)

The same Gaussian set on two equal nuclei. `nuclei` holds their two positions, and the other arguments are those of
[`legacy_atomic_gaussian_supplement`](@ref).
"""
function legacy_bond_aligned_diatomic_gaussian_supplement(
    atom::AbstractString,
    basis_name::AbstractString,
    nuclei::AbstractVector{<:NTuple{3,<:Real}};
    lmax::Integer = 0,
    basisfile::Union{Nothing,AbstractString} = nothing,
    uncontracted::Bool = false,
    max_width::Union{Nothing,Real} = nothing,
)
    length(nuclei) == 2 || throw(
        ArgumentError("legacy_bond_aligned_diatomic_gaussian_supplement currently expects exactly two nuclear centers"),
    )
    source = legacy_atomic_gaussian_supplement(atom, basis_name; lmax, basisfile, uncontracted)
    return LegacyBondAlignedDiatomicGaussianSupplement(source, [Float64.(center) for center in nuclei], max_width)
end

"""
    legacy_bond_aligned_heteronuclear_gaussian_supplement(atom_a, basis_name_a, atom_b, basis_name_b, nuclei; lmax = 0,
                                                          basisfile = nothing, uncontracted = false, max_width = nothing)

Gaussian sets on two different nuclei. `nuclei` holds their two positions, and the other arguments are those of
[`legacy_atomic_gaussian_supplement`](@ref).
"""
function legacy_bond_aligned_heteronuclear_gaussian_supplement(
    atom_a::AbstractString,
    basis_name_a::AbstractString,
    atom_b::AbstractString,
    basis_name_b::AbstractString,
    nuclei::AbstractVector{<:NTuple{3,<:Real}};
    lmax::Integer = 0,
    basisfile::Union{Nothing,AbstractString} = nothing,
    uncontracted::Bool = false,
    max_width::Union{Nothing,Real} = nothing,
)
    length(nuclei) == 2 || throw(
        ArgumentError("legacy_bond_aligned_heteronuclear_gaussian_supplement currently expects exactly two nuclear centers"),
    )
    sources = map((atom_a, atom_b), (basis_name_a, basis_name_b)) do atom, basis_name
        legacy_atomic_gaussian_supplement(atom, basis_name; lmax, basisfile, uncontracted)
    end
    return LegacyBondAlignedHeteronuclearGaussianSupplement(sources, [Float64.(center) for center in nuclei], max_width)
end

"""
    legacy_s_gaussian_data(atom, basis_name; kwargs...)

An older name for [`legacy_atomic_gaussian_supplement`](@ref) with `lmax = 0`.
"""
function legacy_s_gaussian_data(atom::AbstractString, basis_name::AbstractString; basisfile::Union{Nothing,AbstractString} = nothing,
    center::Real = 0.0, uncontracted::Bool = false, max_width::Union{Nothing,Real} = nothing)
    return legacy_atomic_gaussian_supplement(atom, basis_name; lmax = 0, basisfile, center, uncontracted, max_width)
end

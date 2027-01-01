const _RADIAL_BOUNDARY_PROTOTYPE_NAME = :paper_parity_g10_k6_x2
const _RADIAL_BOUNDARY_PROTOTYPE_RMAX_INT = 80.0   # the integrals for the stored functions went up to here

"""
    RadialBoundaryPrototype

The radial functions next to r = 0 as they were made for *Radial Gausslets*, with 256 bits, and stored in a file. Do not change the
arrays, because all calls share them.
"""
struct RadialBoundaryPrototype
    name::Symbol
    family_value::GaussletFamily
    reference_spacing::Float64
    odd_seed_half_width::Int
    even_tail_kmax::Int
    xgaussians::Vector{XGaussian}
    seed_indices::Vector{Int}
    canonical_coefficients_big::Matrix{BigFloat}
    canonical_coefficients::Matrix{Float64}
    reference_centers_big::Vector{BigFloat}
    reference_centers::Vector{Float64}
    runtime_primitives::Vector{AbstractPrimitiveFunction1D}
    runtime_coefficients::Matrix{Float64}
    stage_dimensions::NamedTuple
    diagnostics::NamedTuple
    checksums::NamedTuple
    provenance::NamedTuple
end

const _RADIAL_BOUNDARY_PROTOTYPE_CACHE = Ref{Union{Nothing, RadialBoundaryPrototype}}(nothing)

Base.show(io::IO, prototype::RadialBoundaryPrototype) = print(io, "RadialBoundaryPrototype(name=:", prototype.name,
    ", family=", repr(prototype.family_value.name), ", dim=", prototype.stage_dimensions.final_dimension, ", strict=true)")

"""
    radial_boundary_prototype_names()

The names of the stored radial functions. There is one, `:paper_parity_g10_k6_x2`.
"""
radial_boundary_prototype_names() = [_RADIAL_BOUNDARY_PROTOTYPE_NAME]

function _load_radial_boundary_prototype(path::AbstractString)
    return jldopen(path, "r") do file
        group(name) = (; (Symbol(key) => file["$name/$key"] for key in keys(file[name]))...)
        xgaussians = [XGaussian(; alpha) for alpha in file["meta/xgaussian_alphas"]]
        width = file["runtime/primitive_width"]
        gaussians = [HalfLineGaussian(; center, width) for center in file["runtime/primitive_centers"]]
        diagnostics = group("diagnostics")
        diagnostics.retained_dimension == diagnostics.expected_final_dimension && diagnostics.mode_drop_count == 0 ||
            throw(ArgumentError("the file $path does not hold all radial functions of the construction"))
        return RadialBoundaryPrototype(
            Symbol(file["meta/name"]),
            GaussletFamily(Symbol(file["meta/family"])),
            file["meta/reference_spacing"],
            file["meta/odd_seed_half_width"],
            file["meta/even_tail_kmax"],
            xgaussians,
            file["canonical/js"],
            file["canonical/final_coefficients_big"],
            file["canonical/final_coefficients_f64"],
            file["canonical/reference_centers_big"],
            file["canonical/reference_centers_f64"],
            [gaussians; xgaussians],
            file["runtime/final_coefficients_f64"],
            group("stage_dimensions"),
            diagnostics,
            group("checksums"),
            group("provenance"),
        )
    end
end

"""
    radial_boundary_prototype(name = :paper_parity_g10_k6_x2)

The stored radial functions next to r = 0, a [`RadialBoundaryPrototype`](@ref). They contain x-Gaussians of the widths 0.09358986806 and
0.02357750369. [`RadialBasisSpec`](@ref) uses the rounded values 0.0936 and 0.0236.
"""
function radial_boundary_prototype(name::Symbol = _RADIAL_BOUNDARY_PROTOTYPE_NAME)
    name == _RADIAL_BOUNDARY_PROTOTYPE_NAME || throw(ArgumentError("no cached radial boundary prototype is available for $(repr(name)); " *
        "available names are $(_RADIAL_BOUNDARY_PROTOTYPE_NAME)"))
    if _RADIAL_BOUNDARY_PROTOTYPE_CACHE[] === nothing
        _RADIAL_BOUNDARY_PROTOTYPE_CACHE[] = _load_radial_boundary_prototype(_package_data_path("radial", "$name.jld2"))
    end
    return _RADIAL_BOUNDARY_PROTOTYPE_CACHE[]
end

"""
    build_paper_parity_radial_basis(; rmax, mapping = IdentityMapping(), rmax_count_policy = :legacy_strict_trim)
    build_paper_parity_radial_basis(prototype; rmax, mapping = IdentityMapping(), rmax_count_policy = :legacy_strict_trim)

A radial basis from the stored functions of *Radial Gausslets*, for a comparison with that paper. As in the paper, the last center lies
before `rmax`. For all other work use [`RadialBasisSpec`](@ref) and [`build_basis`](@ref).
"""
function build_paper_parity_radial_basis(
    prototype::RadialBoundaryPrototype;
    rmax::Real,
    mapping::AbstractCoordinateMapping = IdentityMapping(),
    rmax_count_policy::Symbol = :legacy_strict_trim,
)
    (; family_value, reference_spacing, xgaussians, reference_centers, runtime_primitives, runtime_coefficients) = prototype
    spec = RadialBasisSpec(family_value; rmax, mapping, reference_spacing, tails = prototype.even_tail_kmax,
        odd_even_kmax = prototype.even_tail_kmax, xgaussians, rmax_count_policy)
    nodd = _radial_rmax_target_odd_count(spec)
    nothers = prototype.even_tail_kmax + length(xgaussians)
    length(reference_centers) == prototype.odd_seed_half_width + nothers ||
        throw(ArgumentError("there are $(length(reference_centers)) stored radial functions, but the counts of their parts give another number"))
    nstored = min(nodd + nothers, length(reference_centers))

    # Beyond the stored functions the gausslets of the row follow as they are. Their Gaussians continue the stored ones.
    js = (prototype.odd_seed_half_width + 1):nodd
    places, tail = _row_of_gausslets(js, family_value, reference_spacing)
    width = reference_spacing / 3.0
    ngaussians = length(runtime_primitives) - length(xgaussians)
    first_place = round(Int, center(first(runtime_primitives)) / width)
    follows(i) = runtime_primitives[i] isa HalfLineGaussian && abs(center(runtime_primitives[i]) - (first_place + i - 1) * width) <= 1.0e-12
    isempty(js) || all(follows, 1:ngaussians) ||
        throw(ArgumentError("the stored radial functions must begin with Gaussians on the half line, each $width from the one before"))
    new_places = (first_place + ngaussians):last(places)
    primitives_ref = [runtime_primitives[1:ngaussians]; [HalfLineGaussian(center = place * width, width = width) for place in new_places]; xgaussians]

    coefficients = zeros(Float64, length(primitives_ref), nstored + length(js))
    coefficients[1:ngaussians, 1:nstored] = runtime_coefficients[1:ngaussians, 1:nstored]
    coefficients[(end - length(xgaussians) + 1):end, 1:nstored] = runtime_coefficients[(ngaussians + 1):end, 1:nstored]
    coefficients[places .- first_place .+ 1, (nstored + 1):end] = tail
    centers_ref = [reference_centers[1:nstored]; [reference_spacing * j for j in js]]
    build_umax = max(_RADIAL_BOUNDARY_PROTOTYPE_RMAX_INT, _radial_quadrature_umax(spec, centers_ref))
    return RadialBasis(spec, _stretched_fields(primitives_ref, coefficients, centers_ref, mapping)..., build_umax)
end

build_paper_parity_radial_basis(; prototype_name::Symbol = _RADIAL_BOUNDARY_PROTOTYPE_NAME, options...) =
    build_paper_parity_radial_basis(radial_boundary_prototype(prototype_name); options...)

function build_basis(
    prototype::RadialBoundaryPrototype;
    mapping::AbstractCoordinateMapping = IdentityMapping(),
    rmax::Union{Nothing, Real} = nothing,
    rmax_count_policy::Symbol = :legacy_strict_trim,
)
    rmax === nothing || return build_paper_parity_radial_basis(prototype; rmax, mapping, rmax_count_policy)
    (; reference_spacing, xgaussians, reference_centers, runtime_primitives, runtime_coefficients) = prototype
    spec = RadialBasisSpec(prototype.family_value.name; count = length(reference_centers), mapping, reference_spacing, tails = 0,
        odd_even_kmax = prototype.even_tail_kmax, xgaussians, rmax_count_policy = :legacy_strict_trim)
    # All calls share the arrays of the prototype, so the basis gets copies.
    fields = _stretched_fields(copy(runtime_primitives), copy(runtime_coefficients), copy(reference_centers), mapping)
    return RadialBasis(spec, fields..., _RADIAL_BOUNDARY_PROTOTYPE_RMAX_INT)
end

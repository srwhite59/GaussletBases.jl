const _RADIAL_BOUNDARY_PROTOTYPE_NAME = :paper_parity_g10_k6_x2
const _RADIAL_BOUNDARY_PROTOTYPE_RMAX_INT = 80.0
const _RADIAL_BOUNDARY_PROTOTYPE_REFERENCE_SPACING = 1.0
const _RADIAL_BOUNDARY_PROTOTYPE_EVEN_K = 6
const _RADIAL_BOUNDARY_PROTOTYPE_EXPECTED_DIM = 32
const _RADIAL_BOUNDARY_PROTOTYPE_CACHE =
    Ref{Union{Nothing, Dict{Symbol,Any}}}(nothing)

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

function Base.show(io::IO, prototype::RadialBoundaryPrototype)
    print(
        io,
        "RadialBoundaryPrototype(name=:",
        prototype.name,
        ", family=",
        repr(prototype.family_value.name),
        ", dim=",
        prototype.stage_dimensions.final_dimension,
        ", strict=true)",
    )
end

"""
    radial_boundary_prototype_names()

The names of the stored radial functions. There is one, `:paper_parity_g10_k6_x2`.
"""
radial_boundary_prototype_names() = [_RADIAL_BOUNDARY_PROTOTYPE_NAME]

function _paper_parity_xgaussians()
    return XGaussian[
        XGaussian(alpha = 0.09358986806),
        XGaussian(alpha = 0.02357750369),
    ]
end

function _paper_parity_runtime_spec(mapping_value::AbstractCoordinateMapping)
    return RadialBasisSpec(
        :G10;
        count = _RADIAL_BOUNDARY_PROTOTYPE_EXPECTED_DIM,
        mapping = mapping_value,
        reference_spacing = _RADIAL_BOUNDARY_PROTOTYPE_REFERENCE_SPACING,
        tails = 0,
        odd_even_kmax = _RADIAL_BOUNDARY_PROTOTYPE_EVEN_K,
        xgaussians = _paper_parity_xgaussians(),
        rmax_count_policy = :legacy_strict_trim,
    )
end

function _radial_boundary_prototype_path(name::Symbol)
    name == _RADIAL_BOUNDARY_PROTOTYPE_NAME ||
        throw(
            ArgumentError(
                "no cached radial boundary prototype is available for $(repr(name)); available names are $(join(string.(radial_boundary_prototype_names()), ", "))",
            ),
        )
    return _package_data_path("radial", "paper_parity_g10_k6_x2.jld2")
end

function _load_paper_parity_radial_prototype(path::AbstractString)
    return jldopen(path, "r") do file
        name = Symbol(String(file["meta/name"]))
        seed_indices = Vector{Int}(file["canonical/js"])
        canonical_coefficients_big =
            Matrix{BigFloat}(file["canonical/final_coefficients_big"])
        canonical_coefficients =
            Matrix{Float64}(file["canonical/final_coefficients_f64"])
        reference_centers_big =
            Vector{BigFloat}(file["canonical/reference_centers_big"])
        reference_centers =
            Vector{Float64}(file["canonical/reference_centers_f64"])
        primitive_centers = Vector{Float64}(file["runtime/primitive_centers"])
        primitive_width = Float64(file["runtime/primitive_width"])
        runtime_coefficients =
            Matrix{Float64}(file["runtime/final_coefficients_f64"])

        runtime_primitives = AbstractPrimitiveFunction1D[
            HalfLineGaussian(center = center_value, width = primitive_width) for
            center_value in primitive_centers
        ]
        append!(runtime_primitives, AbstractPrimitiveFunction1D[x for x in _paper_parity_xgaussians()])

        stage_dimensions = (
            seed_count = Int(file["stage_dimensions/seed_count"]),
            raw_odd_count = Int(file["stage_dimensions/raw_odd_count"]),
            raw_even_count = Int(file["stage_dimensions/raw_even_count"]),
            cleaned_even_count = Int(file["stage_dimensions/cleaned_even_count"]),
            xgaussian_count = Int(file["stage_dimensions/xgaussian_count"]),
            canonical_base_count = Int(file["stage_dimensions/canonical_base_count"]),
            final_dimension = Int(file["stage_dimensions/final_dimension"]),
            runtime_primitive_count = Int(file["stage_dimensions/runtime_primitive_count"]),
        )
        diagnostics = (
            expected_final_dimension = Int(file["diagnostics/expected_final_dimension"]),
            retained_dimension = Int(file["diagnostics/retained_dimension"]),
            mode_drop_count = Int(file["diagnostics/mode_drop_count"]),
            smallest_overlap_eigenvalue = Float64(file["diagnostics/smallest_overlap_eigenvalue"]),
            overlap_condition = Float64(file["diagnostics/overlap_condition"]),
            overlap_identity_error = Float64(file["diagnostics/overlap_identity_error"]),
            evaluation_overlap_identity_error = Float64(file["diagnostics/evaluation_overlap_identity_error"]),
            D = Float64(file["diagnostics/D"]),
            centers_monotone = Bool(file["diagnostics/centers_monotone"]),
        )
        diagnostics.retained_dimension == diagnostics.expected_final_dimension ||
            throw(
                ArgumentError(
                    "cached paper-parity radial prototype lost modes; retained $(diagnostics.retained_dimension) but expected $(diagnostics.expected_final_dimension)",
                ),
            )
        diagnostics.mode_drop_count == 0 ||
            throw(
                ArgumentError(
                    "cached paper-parity radial prototype reports nonzero mode_drop_count=$(diagnostics.mode_drop_count)",
                ),
            )

        checksums = (
            reference_centers = String(file["checksums/reference_centers"]),
            canonical_coefficients = String(file["checksums/canonical_coefficients"]),
            runtime_coefficients = String(file["checksums/runtime_coefficients"]),
            sampled_basis_u0_10_du0_01 = String(file["checksums/sampled_basis_u0_10_du0_01"]),
        )
        provenance = (
            family = Symbol(String(file["provenance/family"])),
            reference_spacing = Float64(file["provenance/reference_spacing"]),
            odd_seed_half_width = Int(file["provenance/odd_seed_half_width"]),
            even_tail_kmax = Int(file["provenance/even_tail_kmax"]),
            xgaussian_alphas = Vector{Float64}(file["provenance/xgaussian_alphas"]),
            h = Float64(file["provenance/h"]),
            sigma = Float64(file["provenance/sigma"]),
            s0 = Float64(file["provenance/s0"]),
            rmax_int = Float64(file["provenance/rmax_int"]),
            precision_bits = Int(file["provenance/precision_bits"]),
            construction = String(file["provenance/construction"]),
        )

        return RadialBoundaryPrototype(
            name,
            GaussletFamily(:G10),
            Float64(file["meta/reference_spacing"]),
            Int(file["meta/odd_seed_half_width"]),
            Int(file["meta/even_tail_kmax"]),
            _paper_parity_xgaussians(),
            seed_indices,
            canonical_coefficients_big,
            canonical_coefficients,
            reference_centers_big,
            reference_centers,
            runtime_primitives,
            runtime_coefficients,
            stage_dimensions,
            diagnostics,
            checksums,
            provenance,
        )
    end
end

function _radial_boundary_prototype_cache()
    cache = _RADIAL_BOUNDARY_PROTOTYPE_CACHE[]
    if cache === nothing
        prototype =
            _load_paper_parity_radial_prototype(
                _radial_boundary_prototype_path(_RADIAL_BOUNDARY_PROTOTYPE_NAME),
            )
        cache = Dict{Symbol, Any}(_RADIAL_BOUNDARY_PROTOTYPE_NAME => prototype)
        _RADIAL_BOUNDARY_PROTOTYPE_CACHE[] = cache
    end
    return cache
end

"""
    radial_boundary_prototype(name = :paper_parity_g10_k6_x2)

The stored radial functions next to r = 0, a [`RadialBoundaryPrototype`](@ref). They contain x-Gaussians of the widths 0.09358986806 and
0.02357750369. [`RadialBasisSpec`](@ref) uses the rounded values 0.0936 and 0.0236.
"""
function radial_boundary_prototype(name::Symbol = _RADIAL_BOUNDARY_PROTOTYPE_NAME)
    cache = _radial_boundary_prototype_cache()
    prototype = get(cache, name, nothing)
    prototype === nothing &&
        throw(
            ArgumentError(
                "no cached radial boundary prototype is available for $(repr(name)); available names are $(join(string.(collect(keys(cache))), ", "))",
            ),
        )
    return prototype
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
    nodd = _radial_rmax_target_odd_count(spec, reference_spacing)
    nstored = min(nodd + prototype.even_tail_kmax + length(xgaussians), length(reference_centers))

    # Beyond the stored functions the gausslets of the row follow as they are.
    js = (prototype.odd_seed_half_width + 1):nodd
    places, tail = _row_of_gausslets(js, family_value, reference_spacing)
    width = reference_spacing / 3.0
    ngaussians = length(runtime_primitives) - length(xgaussians)
    first_place = round(Int, center(first(runtime_primitives)) / width)
    new_places = (first_place + ngaussians):last(places)
    primitives_ref = [runtime_primitives[1:ngaussians]; [HalfLineGaussian(center = place * width, width = width) for place in new_places]; xgaussians]

    coefficients = zeros(Float64, length(primitives_ref), nstored + length(js))
    coefficients[1:ngaussians, 1:nstored] = runtime_coefficients[1:ngaussians, 1:nstored]
    coefficients[(end - length(xgaussians) + 1):end, 1:nstored] = runtime_coefficients[(ngaussians + 1):end, 1:nstored]
    coefficients[places .- first_place .+ 1, (nstored + 1):end] = tail
    centers_ref = [reference_centers[1:nstored]; [reference_spacing * j for j in js]]
    build_umax = max(_RADIAL_BOUNDARY_PROTOTYPE_RMAX_INT, _gausslet_reference_support_umax(centers_ref, family_value, reference_spacing),
        _xgaussian_reference_support_umax(xgaussians))
    return RadialBasis(spec, _stretched_fields(primitives_ref, coefficients, centers_ref, mapping)..., build_umax)
end

function build_paper_parity_radial_basis(
    ;
    rmax::Real,
    mapping::AbstractCoordinateMapping = IdentityMapping(),
    prototype_name::Symbol = _RADIAL_BOUNDARY_PROTOTYPE_NAME,
    rmax_count_policy::Symbol = :legacy_strict_trim,
)
    return build_paper_parity_radial_basis(
        radial_boundary_prototype(prototype_name);
        rmax = rmax,
        mapping = mapping,
        rmax_count_policy = rmax_count_policy,
    )
end

function build_basis(
    prototype::RadialBoundaryPrototype;
    mapping::AbstractCoordinateMapping = IdentityMapping(),
    rmax::Union{Nothing, Real} = nothing,
    rmax_count_policy::Symbol = :legacy_strict_trim,
)
    if rmax !== nothing
        return build_paper_parity_radial_basis(
            prototype;
            rmax = rmax,
            mapping = mapping,
            rmax_count_policy = rmax_count_policy,
        )
    end
    fields = _stretched_fields(prototype.runtime_primitives, prototype.runtime_coefficients, prototype.reference_centers, mapping)
    return RadialBasis(_paper_parity_runtime_spec(mapping), fields..., _RADIAL_BOUNDARY_PROTOTYPE_RMAX_INT)
end

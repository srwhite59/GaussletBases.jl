"""
    AtomicShellLocalInjectedAngularAssembly

An angular basis for every radial function of an atom, made by [`build_atomic_shell_local_angular_assembly`](@ref). The functions of radial
function a are the `shell_dimensions[a]` functions from number `shell_offsets[a]` on. `overlap` and `kinetic` are the matrices of 1 and of
L²/2 between all angular functions. The other fields can change. Change none of the matrices: radial functions with the same angular basis
share theirs.
"""
struct AtomicShellLocalInjectedAngularAssembly
    shell_radii::Vector{Float64}
    shell_ids::Vector{Int}
    shell_orders::Vector{Int}
    shell_offsets::Vector{Int}
    shell_dimensions::Vector{Int}
    profiles::Vector{ShellLocalAngularProfile}
    shells::Vector{ShellLocalInjectedAngularBasis}
    shell_moment_blocks::Vector{Dict{Int,Matrix{Float64}}}
    shell_kinetic_moment_blocks::Vector{Dict{Int,Matrix{Float64}}}
    shell_interaction_moment_blocks::Vector{Dict{Int,Matrix{Float64}}}
    shell_exact_lmax::Vector{Int}
    shell_kinetic_lcap::Vector{Int}
    shell_kinetic_lexpand::Vector{Int}
    shell_kinetic_tail::Vector{Float64}
    shell_interaction_lcap::Vector{Int}
    shell_interaction_lexpand::Vector{Int}
    shell_interaction_tail::Vector{Float64}
    overlap_blocks::Matrix{Matrix{Float64}}
    kinetic_blocks::Matrix{Matrix{Float64}}
    overlap::Matrix{Float64}
    kinetic::Matrix{Float64}
end

Base.show(io::IO, assembly::AtomicShellLocalInjectedAngularAssembly) = print(io, "AtomicShellLocalInjectedAngularAssembly(nshells=",
    length(assembly.shells), ", total_dim=", size(assembly.overlap, 1), ", shell_orders=", assembly.shell_orders, ")")

# The angular bases were made for certain distances from the nucleus.
function _check_shell_radii(radii, assembly)
    length(radii) == length(assembly.shell_radii) ||
        throw(ArgumentError("there are $(length(radii)) radial functions but $(length(assembly.shell_radii)) angular bases, and each radial function needs one"))
    for (k, (radius, made_for)) in enumerate(zip(radii, assembly.shell_radii))
        isapprox(radius, made_for; rtol = 1.0e-6, atol = 1.0e-6) || throw(ArgumentError(
            "the angular bases were not made for these radial functions: function $k is at $radius bohr, but its angular basis was made for $made_for"))
    end
end

"""
    atomic_contact_integrals(basis, assembly; radial_grid, angular_quadrature, supplements = nothing, supplement_labels = nothing)

Integrals over products of four functions at one point, for an atom in angular gausslets:

- `U_ij = ∫ φ_i² φ_j² d³r`,
- `T_ij = ∫ φ_i³ φ_j d³r`,
- `w_i = (∫ φ_i d³r)²`.

They are what a correction needs that acts when two electrons meet. The result holds their radial and angular factors.
[`materialize_atomic_contact_integrals`](@ref) makes the matrices, and [`write_atomic_contact_integrals_jld2`](@ref) a file.

- `basis` holds the radial functions, `assembly` their angular ones ([`build_atomic_shell_local_angular_assembly`](@ref)).
- `radial_grid` and `angular_quadrature = (; directions, weights)` are the points for the integrals. The weights on the sphere add up to 4π. The products of four functions need a
  finer grid than the overlaps. `diagnostics.overlap` of the result only says how well the grid does the overlaps, so repeat the calculation
  with more points.
- `supplements = (; grid, reduced_values, channels)` adds functions `u(r)/r · Y_lm`, with a column of u on the points of the same radial
  grid and a [`YlmChannel`](@ref) for each. The harmonics are those of [`real_spherical_harmonic`](@ref). `supplement_labels` names them.
  They must be orthonormal, among each other and to the other functions, before.

In place of `assembly` the call takes a list of angular bases and one with the ranges of their functions. Then `labels` must name the
functions.
"""
function atomic_contact_integrals(rb::RadialBasis, assembly::AtomicShellLocalInjectedAngularAssembly; kwargs...)
    ranges = [o:o+d-1 for (o, d) in zip(assembly.shell_offsets, assembly.shell_dimensions)]
    _check_shell_radii(centers(rb), assembly)
    return atomic_contact_integrals(rb, assembly.shells, ranges;
        labels=reduce(vcat, [p.labels for p in assembly.profiles]; init=String[]), kwargs...)
end

function atomic_contact_integrals(rb::RadialBasis, shells::AbstractVector, ranges::AbstractVector;
    radial_grid::RadialQuadratureGrid, angular_quadrature, labels,
    supplements=nothing, supplement_labels=nothing, provenance=nothing)
    r, w = _validate_radial_operator_grid(rb, radial_grid)
    all(isfinite, r) && all(>(0), r) && all(isfinite, w) ||
        throw(ArgumentError("contact radial points and weights must be finite and positive"))
    xyz, wa = angular_quadrature.directions, angular_quadrature.weights
    wa isa AbstractVector{<:Real} && size(xyz, 1) == length(wa) > 0 && all(x -> isfinite(x) && x > 0, wa) ||
        throw(ArgumentError("sphere weights must be finite, positive and match directions"))
    isapprox(sum(Float64, wa), 4pi; rtol = 1.0e-6) || throw(ArgumentError("the weights on the sphere add up to $(sum(Float64, wa)), but they must add up to 4π. " *
        "Some programs give weights that add up to 1"))
    length(shells) == length(ranges) == length(rb) > 0 ||
        throw(DimensionMismatch("one actual angular shell and range per radial function required"))
    offset = 1
    for (shell, range) in zip(shells, ranges)
        shell isa ShellLocalInjectedAngularBasis || throw(ArgumentError("actual angular bases required"))
        range == offset:offset+shell.final_count-1 || throw(ArgumentError("base ranges must be contiguous and ordered"))
        offset += shell.final_count
    end
    length(labels) == offset-1 && all(x -> x isa AbstractString, labels) ||
        throw(ArgumentError("explicit labels must match the base site order"))
    source = provenance === nothing ? (producer_commit="", basis_manifest_sha256="") : provenance
    source isa NamedTuple && propertynames(source) == (:producer_commit, :basis_manifest_sha256) &&
        all(x -> x isa AbstractString, Base.values(source)) || throw(ArgumentError("invalid contact provenance"))
    supplements === nothing || (supplements isa NamedTuple &&
        propertynames(supplements) == (:grid, :reduced_values, :channels)) || throw(ArgumentError("invalid supplement record"))
    ns = supplements === nothing ? 0 : length(supplements.channels)
    if supplements !== nothing
        quadrature_points(supplements.grid) == r && quadrature_weights(supplements.grid) == w ||
            throw(ArgumentError("supplement samples must use exactly the contact radial grid"))
        supplements.reduced_values isa AbstractMatrix{<:Real} &&
            size(supplements.reduced_values) == (length(r), ns) && all(isfinite, supplements.reduced_values) ||
            throw(ArgumentError("invalid final reduced-radial supplement samples"))
        all(ch -> ch isa YlmChannel, supplements.channels) || throw(ArgumentError("Ylm channels required"))
        supplement_labels !== nothing && length(supplement_labels) == ns &&
            all(x -> x isa AbstractString, supplement_labels) || throw(ArgumentError("explicit supplement labels required"))
    elseif supplement_labels !== nothing
        throw(ArgumentError("supplement labels require supplement functions"))
    end
    angular_values, unique_shells = Matrix{Float64}[], ShellLocalInjectedAngularBasis[]
    profile_index = Int[]
    values = @timeg "contact function evaluation" begin
        for shell in shells
            p = findfirst(s -> s === shell, unique_shells)
            if p === nothing
                push!(unique_shells, shell)
                push!(angular_values, evaluate_angular_basis(shell, xyz))
                p = length(angular_values)
            end
            push!(profile_index, p)
        end
        channels = Dict{YlmChannel,Int}()
        for ch in (supplements === nothing ? YlmChannel[] : supplements.channels)
            p = get!(channels, ch) do
                push!(angular_values, reshape([_real_spherical_harmonic(ch, view(xyz, i, :)) for i in axes(xyz, 1)], :, 1))
                length(angular_values)
            end
            push!(profile_index, p)
        end
        base = _basis_values_matrix(rb, r)
        ns == 0 ? base : hcat(base, supplements.reduced_values)
    end
    radial, radial_overlap = @timeg "contact radial contractions" begin
        squared = values.^2
        R = transpose(squared) * ((w ./ r.^2) .* squared)
        Tr = transpose(values.^3) * ((w ./ r.^2) .* values)
        ((R=R, Tr=Tr, wrad=(transpose(values) * (w .* r)).^2), transpose(values) * (w .* values))
    end
    A, Ta, angular_overlap = Matrix{Float64}[], Matrix{Float64}[], Matrix{Float64}[]
    np = length(angular_values)
    pair_index = zeros(Int, np, np)
    wang = Vector{Float64}[]
    @timeg "contact angular pair contractions" begin
        for F in angular_values
            push!(wang, (transpose(F) * wa).^2)
        end
        for q in 1:np, p in 1:np
            F, G = angular_values[p], angular_values[q]
            push!(A, transpose(F.^2) * (wa .* G.^2))
            push!(Ta, transpose(F.^3) * (wa .* G))
            push!(angular_overlap, transpose(F) * (wa .* G))
            pair_index[p, q] = length(A)
        end
    end
    all(isfinite, radial.R) && all(isfinite, radial.Tr) && all(isfinite, radial.wrad) &&
        all(M -> all(isfinite, M), A) && all(M -> all(isfinite, M), Ta) &&
        all(v -> all(isfinite, v), wang) || throw(ArgumentError("nonfinite contact integrals"))
    site_labels = ns == 0 ? String.(labels) : vcat(String.(labels), String.(supplement_labels))
    site_map = [(group=g, local_index=k, label="") for g in eachindex(profile_index)
        for k in axes(angular_values[profile_index[g]], 2)]
    site_map = [(group=s.group, local_index=s.local_index, label=site_labels[i]) for (i, s) in enumerate(site_map)]
    row_sums = zeros(length(site_map))
    full_error, cursor = 0.0, 1
    @timeg "contact overlap and row diagnostics" for g in eachindex(profile_index)
        p = profile_index[g]
        rows = zeros(length(wang[p]))
        for h in eachindex(profile_index)
            q = profile_index[h]
            pair = pair_index[p, q]
            block = radial_overlap[g, h] .* angular_overlap[pair]
            if g == h
                block -= I
            end
            full_error = max(full_error, maximum(abs, block))
            rows .+= radial.R[g, h] .* vec(sum(A[pair]; dims=2))
        end
        count = length(rows)
        row_sums[cursor:cursor+count-1] .= radial.wrad[g] .* wang[p] .* rows
        cursor += count
    end
    overlap = (radial=maximum(abs, radial_overlap[1:length(rb), 1:length(rb)]-I),
        angular=maximum(maximum(abs, angular_overlap[pair_index[p, p]]-I) for p in 1:np), full=full_error)
    factors = (radial=radial, angular=(A=A, Ta=Ta, wang=wang, profile_index=profile_index, pair_index=pair_index))
    diagnostics = (overlap=overlap, row_sums=row_sums,
        quadrature=(radial_nodes=length(r), sphere_nodes=length(wa), radial_extent=extrema(r)))
    return (factors=factors, site_map=site_map, diagnostics=diagnostics, provenance=source)
end

"""
    materialize_atomic_contact_integrals(result)

The matrices `U` and `T` and the vector `w` from the result of [`atomic_contact_integrals`](@ref).
"""
function materialize_atomic_contact_integrals(result)
    radial, angular, sites = result.factors.radial, result.factors.angular, result.site_map
    n = length(sites)
    U, T, w = zeros(n, n), zeros(n, n), zeros(n)
    @timeg "contact dense materialization" for (i, a) in enumerate(sites)
        p = angular.profile_index[a.group]
        w[i] = radial.wrad[a.group] * angular.wang[p][a.local_index]
        for (j, b) in enumerate(sites)
            pair = angular.pair_index[p, angular.profile_index[b.group]]
            U[i, j] = radial.R[a.group, b.group] * angular.A[pair][a.local_index, b.local_index]
            T[i, j] = radial.Tr[a.group, b.group] * angular.Ta[pair][a.local_index, b.local_index]
        end
    end
    return (U=U, T=T, w=w)
end

# The number of points wanted at this radius: a smooth step up at `r_lo` and down at `r_hi`, with the widths `w_lo` and `w_hi`
function _smooth_shell_order_of_radius(radius, ord_min, ord_max, r_lo, r_hi, w_lo, w_hi)
    (radius <= r_lo || radius >= r_hi) && return ord_min
    step(x, width) = width <= 0 ? Float64(x >= 0) : inv(1 + exp(-x / width))
    window = clamp(step(radius - r_lo, w_lo) * step(r_hi - radius, w_hi), 0.0, 1.0)
    return ord_min + round(Int, window^2.5 * (ord_max - ord_min))
end

"""
    assign_atomic_angular_shell_orders(radii; ord_min, ord_max, r_lo = 0.15, r_hi = 7.0, w_lo = 0.2, w_hi = 0.7)

A number of points on the sphere for each radius: up to `ord_max` between `r_lo` and `r_hi` (in bohr), and down to `ord_min` closer to the
nucleus and further out. `w_lo` and `w_hi` are the widths of the two transitions. Each number is the next larger one of which the library has a set,
so 105 gives 110. `available_orders` can name other numbers to choose from. The result is meant for the keyword `shell_orders`.
"""
function assign_atomic_angular_shell_orders(
    shell_radii::AbstractVector{<:Real};
    ord_min::Int,
    ord_max::Int,
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
    available_orders::AbstractVector{<:Integer} = sphere_point_set_orders(),
)
    available = sort(Vector{Int}(available_orders))
    isempty(available) && throw(ArgumentError("available_orders must not be empty"))
    ord_min >= available[1] || throw(ArgumentError("ord_min must be within the vendored order range"))
    ord_max <= available[end] || throw(ArgumentError("ord_max must be within the vendored order range"))
    ord_min <= ord_max || isempty(shell_radii) || throw(ArgumentError("ord_min must be <= ord_max"))
    wanted = [_smooth_shell_order_of_radius(radius, ord_min, ord_max, r_lo, r_hi, w_lo, w_hi) for radius in Float64[shell_radii...]]
    return [available[searchsortedfirst(available, order)] for order in wanted]
end

"""
    assign_atomic_angular_shell_orders(radial_operators; ord_max, estimated_energy_cutoff, required_l = 1)

The same with an estimate of the correlation energy. Close to the nucleus the high angular momenta give little of it, so fewer points are
enough there. `estimated_energy_cutoff` is the energy in hartree that may be lost. It is an estimate for two electrons and no strict limit,
so compare with a calculation that has `ord_max` points everywhere.

At most the 12 innermost radial functions get fewer points, and all functions keep the harmonics up to `required_l`. The call takes at most
40 radial functions, and sets of 10 to 100 points.
"""
function assign_atomic_angular_shell_orders(
    radial_ops::RadialAtomicOperators; ord_max, estimated_energy_cutoff, required_l=1,
)
    ord_max isa Integer && !(ord_max isa Bool) && 10 <= ord_max <= 100 &&
        ord_max in sphere_point_set_orders() || throw(ArgumentError("ord_max must be a vendored 10:100 point count"))
    estimated_energy_cutoff isa Real && !(estimated_energy_cutoff isa Bool) &&
        isfinite(estimated_energy_cutoff) && estimated_energy_cutoff > 0 ||
        throw(ArgumentError("estimated_energy_cutoff must be finite and positive (Ha)"))
    cutoff = Float64(estimated_energy_cutoff)
    isfinite(cutoff) && cutoff > 0 || throw(ArgumentError("cutoff must be representable as positive finite Float64"))
    lmax = _choose_l_inject(Int(ord_max))
    required_l isa Integer && !(required_l isa Bool) && 1 <= required_l <= lmax ||
        throw(ArgumentError("required_l must lie between 1 and the maximum rule's auto-injected l"))
    radii = radial_ops.shell_centers_r
    n = length(radii)
    1 <= n <= 40 || throw(ArgumentError("estimated allocation supports 1:40 radial functions"))
    all(r -> isfinite(r) && r > 0, radii) && all(i -> radii[i] < radii[i+1], 1:n-1) ||
        throw(ArgumentError("shell radii must be finite, positive and strictly ordered"))
    radial_ops.approximation isa IntegralDiagonal || throw(ArgumentError("estimated allocation requires IntegralDiagonal"))
    length(radial_ops.centrifugal_data) >= 2 || throw(ArgumentError("inverse-r2 data are required"))
    inverse_r2 = centrifugal(radial_ops, 1)
    for matrix in (radial_ops.overlap, radial_ops.kinetic, radial_ops.nuclear, inverse_r2)
        size(matrix) == (n, n) && all(isfinite, matrix) || throw(ArgumentError("radial matrices must be finite and match the shell count"))
    end
    shell = shell_local_angular_profile(Int(ord_max)).basis
    moments = _build_shell_local_interaction_moment_blocks(shell)
    moments.lcap <= _stored_multipole_lmax(radial_ops) || _radial_multipoles_extendable(radial_ops) ||
        throw(ArgumentError("radial multipoles must cover the maximum profile's moment span"))
    couplings = _angular_correlation_couplings(radial_ops, shell, moments.blocks)
    weights = _angular_correlation_weights(radial_ops.kinetic + radial_ops.nuclear, inverse_r2, couplings)
    keeps = _angular_correlation_keeps(weights, Int(required_l), cutoff)
    available = filter(order -> 10 <= order <= ord_max, sphere_point_set_orders())
    counts = [l == lmax ? Int(ord_max) : first(order for order in available if _choose_l_inject(order) >= l) for l in 1:lmax]
    return [i <= min(12, n) ? counts[keeps[i]] : Int(ord_max) for i in 1:n]
end

function _ylm_rows_for_l(channels::YlmChannelSet, l::Int)
    return findall(channel -> channel.l == l, channels.channel_data)
end

function _shell_local_ylm_moment_block(shell::ShellLocalInjectedAngularBasis, l::Int)
    l >= 0 || throw(ArgumentError("the angular momentum l must not be negative"))
    channels = YlmChannelSet(l, [YlmChannel(l, m) for m in -l:l])
    moments = _ylm_prototype_overlap(shell.point_set.coordinates, shell.kappa, channels) * shell.prototype_coefficients
    l > shell.l_inject && return moments
    return shell.ylm_coefficients[_ylm_rows_for_l(shell.injected_channels, l), :] .+ moments
end

"""
    angular_moments(angular_basis, l; divide_by_integrals = false)

Integrals `∫ Y_lm(Ω) φ_i(Ω) dΩ` over the sphere: one row for each m = −l, …, l and one column for each function `φ_i` of an
angular basis or of its profile (`shell_local_angular_profile`). The harmonics are those of [`real_spherical_harmonic`](@ref).
With `divide_by_integrals = true` each column is divided by `∫ φ_i dΩ`. The interaction needs that form, see
[`atomic_interaction`](@ref). The sign of a function is arbitrary, so some integrals are negative. The divided form does not
depend on it.

```julia
profile = shell_local_angular_profile(32)
moments = angular_moments(profile, 0)
integrals = sqrt(4pi) .* vec(moments)               # ∫ φ_i dΩ
```
"""
function angular_moments(shell::ShellLocalInjectedAngularBasis, l::Integer; divide_by_integrals::Bool = false)
    moments = _shell_local_ylm_moment_block(shell, Int(l))
    divide_by_integrals || return moments
    return moments ./ reshape(_shell_angular_weights(Dict(0 => _shell_local_ylm_moment_block(shell, 0))), 1, :)
end

angular_moments(profile::ShellLocalAngularProfile, l::Integer; divide_by_integrals::Bool = false) =
    angular_moments(profile.basis, l; divide_by_integrals)

function _shell_raw_overlap(a::ShellLocalInjectedAngularBasis, b::ShellLocalInjectedAngularBasis)
    harmonics = Float64[p == q for p in a.injected_channels.channel_data, q in b.injected_channels.channel_data]
    a_with_b = _ylm_prototype_overlap(b.point_set.coordinates, b.kappa, a.injected_channels)
    b_with_a = _ylm_prototype_overlap(a.point_set.coordinates, a.kappa, b.injected_channels)
    gaussians = [_prototype_overlap(view(a.point_set.coordinates, i, :), a.kappa[i], view(b.point_set.coordinates, j, :), b.kappa[j])
        for i in 1:a.prototype_count, j in 1:b.prototype_count]
    return [harmonics a_with_b; transpose(b_with_a) gaussians]
end

function _shell_local_overlap(shell_a::ShellLocalInjectedAngularBasis, shell_b::ShellLocalInjectedAngularBasis)
    raw_overlap = _shell_raw_overlap(shell_a, shell_b)
    coeff_a = vcat(shell_a.ylm_coefficients, shell_a.prototype_coefficients)
    coeff_b = vcat(shell_b.ylm_coefficients, shell_b.prototype_coefficients)
    return transpose(coeff_a) * raw_overlap * coeff_b
end

function _shell_local_pair_kinetic(
    shell_a::ShellLocalInjectedAngularBasis,
    shell_b::ShellLocalInjectedAngularBasis,
    blocks_a::Dict{Int,Matrix{Float64}},
    blocks_b::Dict{Int,Matrix{Float64}},
    lcap_a::Int,
    lcap_b::Int,
)
    pair_lmax = min(lcap_a, lcap_b)
    kinetic = zeros(Float64, shell_a.final_count, shell_b.final_count)
    for l in 1:pair_lmax
        kinetic .+= _kinetic_eigenvalue(YlmChannel(l, 0)) .* (transpose(blocks_a[l]) * blocks_b[l])
    end
    return kinetic
end

# The moments ∫ Y_lm φ_α for l = 0, 1, … until two l in a row give less than 1e-12, at least up to l = `needed`. `lcap` is the last l of the
# table, `lexpand` the last one that matters, and `tail` the largest part of a function of norm one that the harmonics do not describe.
# `known` has moments that were calculated before.
function _shell_local_moment_blocks(shell::ShellLocalInjectedAngularBasis, needed::Int, known)
    blocks = Dict{Int,Matrix{Float64}}()
    described = zeros(shell.final_count)
    lcap, lexpand, small = 0, needed, 0
    for l in 0:256
        blocks[l] = get(() -> _shell_local_ylm_moment_block(shell, l), known, l)
        part = vec(sum(abs2, blocks[l]; dims = 1))
        described .+= part
        lcap = l
        if sqrt(maximum(part)) > 1.0e-12
            lexpand, small = max(lexpand, l), 0
        elseif l >= needed
            small += 1
            small == 2 && break
        end
    end
    tail = sqrt(maximum(max.(diag(shell.final_overlap) .- described, 0.0)))
    return (; blocks, lcap, lexpand, tail)
end

# The harmonics up to `l_inject` belong to the basis. The rest of the functions needs more of them: with too few the kinetic energy of some
# states comes out too low, and an atom gets wrong s states.
_build_shell_local_kinetic_moment_blocks(shell::ShellLocalInjectedAngularBasis, known = Dict{Int,Matrix{Float64}}()) =
    _shell_local_moment_blocks(shell, shell.l_inject + 4, known)

# The product of two harmonics up to `l_inject` contains those up to twice that.
_build_shell_local_interaction_moment_blocks(shell::ShellLocalInjectedAngularBasis, known = Dict{Int,Matrix{Float64}}()) =
    _shell_local_moment_blocks(shell, max(2 * shell.l_inject, shell.l_inject + 4), known)

function _assemble_shell_block_matrix(blocks::Matrix{Matrix{Float64}}, offsets::Vector{Int}, dims::Vector{Int})
    full = zeros(Float64, sum(dims), sum(dims))
    ranges = _matrix_ranges(offsets, dims)
    for (a, ia) in enumerate(ranges), (b, ib) in enumerate(ranges)
        full[ia, ib] .= blocks[a, b]
    end
    return full
end

"""
    build_atomic_shell_local_angular_assembly(radii; shell_orders, beta = 2.0, l_inject = :auto)

An angular basis for every radial function of an atom, with the overlaps and kinetic energies between all of them. `radii` are the centers
of the radial functions, `centers(basis)`, and `shell_orders` has a number of points on the sphere for each. The points are the library's
sets, and [`shell_local_angular_profile`](@ref) makes the functions with `beta`, `l_inject`, `tau` and `whiten`.

Without `shell_orders` the numbers come from the radii, as [`assign_atomic_angular_shell_orders`](@ref) says, with its keywords. Give
`ord_min` and `ord_max` then, because without them they are the smallest and the largest set of the library.
"""
function build_atomic_shell_local_angular_assembly(
    shell_radii::AbstractVector{<:Real};
    shell_orders::Union{Nothing,AbstractVector{<:Integer}} = nothing,
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    ord_min::Int = minimum(sphere_point_set_orders()),
    ord_max::Int = maximum(sphere_point_set_orders()),
    r_lo::Real = 0.15,
    r_hi::Real = 7.0,
    w_lo::Real = 0.2,
    w_hi::Real = 0.7,
)
    assigned_orders = shell_orders === nothing ? assign_atomic_angular_shell_orders(shell_radii; ord_min, ord_max, r_lo, r_hi, w_lo, w_hi) :
        Int[shell_orders...]
    length(assigned_orders) == length(shell_radii) ||
        throw(ArgumentError("shell_orders length must match the number of shell radii"))
    profiles = @timeg "angular profile preparation" [shell_local_angular_profile(order; beta, l_inject, tau, whiten) for order in assigned_orders]
    return _assemble_shell_local_angular_profiles(shell_radii, profiles; assigned_orders)
end

"""
    build_atomic_shell_local_angular_assembly(radii, profiles)

The same with angular bases of your choice, such as the aligned ones. `profiles` has a [`ShellLocalAngularProfile`](@ref) for each radial
function, and the same one can occur many times.

```julia
stretch = AsinhMapping(c = 0.05, s = 0.2)
basis = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = stretch))
sphere = coiflet_angular_profile("Ih_32")
shells = build_atomic_shell_local_angular_assembly(centers(basis), fill(sphere, length(basis)))
```
"""
build_atomic_shell_local_angular_assembly(shell_radii::AbstractVector{<:Real}, profiles::AbstractVector{ShellLocalAngularProfile}) =
    _assemble_shell_local_angular_profiles(shell_radii, ShellLocalAngularProfile[profiles...])

function _assemble_shell_local_angular_profiles(
    shell_radii::AbstractVector{<:Real}, profiles::Vector{ShellLocalAngularProfile};
    assigned_orders::Vector{Int}=Int[p.basis.final_count for p in profiles],
)
    radii = Float64[shell_radii...]
    nshells = length(radii)
    nshells >= 1 || throw(ArgumentError("angular assembly requires at least one shell radius"))
    length(profiles) == length(assigned_orders) == nshells ||
        throw(ArgumentError("profiles and assigned_orders lengths must match shell_radii"))
    shells = [profile.basis for profile in profiles]
    shell_exact_lmax = [shell.l_inject for shell in shells]
    tables = Dict{ShellLocalAngularProfileKey,NamedTuple}()      # many radial functions have the same angular basis
    moments = @timeg "angular moment tables" map(profiles) do profile
        get!(tables, profile.key) do
            interaction = _build_shell_local_interaction_moment_blocks(profile.basis)
            (; kinetic = _build_shell_local_kinetic_moment_blocks(profile.basis, interaction.blocks), interaction)
        end
    end
    shell_moment_blocks = [Dict(l => m.interaction.blocks[l] for l in 0:lmax) for (m, lmax) in zip(moments, shell_exact_lmax)]
    shell_kinetic_moment_blocks = [m.kinetic.blocks for m in moments]
    shell_kinetic_lcap = [m.kinetic.lcap for m in moments]
    shell_kinetic_tail = [m.kinetic.tail for m in moments]
    missing_part, worst = findmax(shell_kinetic_tail)
    missing_part < 1.0e-4 || @warn "Harmonics up to l = $(shell_kinetic_lcap[worst]) do not describe the angular functions of radial function $worst: " *
        "$(round(missing_part; sigdigits = 3)) of one is missing. So the kinetic energy and V come out wrong. Perhaps some of its points lie much closer together than the others"

    shell_dimensions = [shell.final_count for shell in shells]
    shell_offsets = cumsum(vcat(1, shell_dimensions[1:end-1]))
    blocks = Dict{Tuple{ShellLocalAngularProfileKey,ShellLocalAngularProfileKey},NTuple{2,Matrix{Float64}}}()
    pair_blocks = @timeg "angular ordered pair blocks" [get!(blocks, (profiles[a].key, profiles[b].key)) do
        (_shell_local_overlap(shells[a], shells[b]), _shell_local_pair_kinetic(shells[a], shells[b],
            shell_kinetic_moment_blocks[a], shell_kinetic_moment_blocks[b], shell_kinetic_lcap[a], shell_kinetic_lcap[b]))
    end for a in 1:nshells, b in 1:nshells]
    overlap_blocks, kinetic_blocks = first.(pair_blocks), last.(pair_blocks)

    overlap, kinetic = @timeg "angular final dense assembly" begin
        overlap = _assemble_shell_block_matrix(overlap_blocks, shell_offsets, shell_dimensions)
        overlap = 0.5 .* (overlap .+ transpose(overlap))
        kinetic = _assemble_shell_block_matrix(kinetic_blocks, shell_offsets, shell_dimensions)
        kinetic = 0.5 .* (kinetic .+ transpose(kinetic))
        (overlap, kinetic)
    end

    return AtomicShellLocalInjectedAngularAssembly(
        radii,
        collect(1:nshells),
        assigned_orders,
        shell_offsets,
        shell_dimensions,
        profiles,
        shells,
        shell_moment_blocks,
        shell_kinetic_moment_blocks,
        [m.interaction.blocks for m in moments],
        shell_exact_lmax,
        shell_kinetic_lcap,
        [m.kinetic.lexpand for m in moments],
        shell_kinetic_tail,
        [m.interaction.lcap for m in moments],
        [m.interaction.lexpand for m in moments],
        [m.interaction.tail for m in moments],
        overlap_blocks,
        kinetic_blocks,
        overlap,
        kinetic,
    )
end

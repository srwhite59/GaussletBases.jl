"""
    ShellLocalInjectedAngularBasis

The functions of a [`ShellLocalAngularProfile`](@ref) with everything that belongs to them. `point_set` holds the points, `final_count` the
number of functions and `l_inject` the highest l of the spherical harmonics that the functions describe exactly. `final_overlap` and
`final_kinetic` are the matrices of 1 and of L²/2 between the functions. The other fields are steps of the construction and can change.
"""
struct ShellLocalInjectedAngularBasis
    point_set::SpherePointSet
    beta::Float64
    shell_weights::Vector{Float64}
    theta_nn::Vector{Float64}
    kappa::Vector{Float64}
    l_inject::Int
    injected_channels::YlmChannelSet
    prototype_count::Int
    injected_count::Int
    whitened_complement_count::Int
    final_count::Int
    prototype_overlap::Matrix{Float64}
    prototype_kinetic::Matrix{Float64}
    prototype_orthonormalizer::Matrix{Float64}
    ylm_prototype_coupling::Matrix{Float64}
    raw_to_grand::Matrix{Float64}
    grand_coefficients::Matrix{Float64}
    ylm_coefficients::Matrix{Float64}
    prototype_coefficients::Matrix{Float64}
    final_overlap::Matrix{Float64}
    final_kinetic::Matrix{Float64}
    injected_overlap::Matrix{Float64}
    injected_kinetic::Matrix{Float64}
end

struct ShellLocalAngularProfileKey
    point_set_source_tag::String
    point_set_checksum::String
    order::Int
    beta::Float64
    l_inject::Int
    tau::Float64
    whiten::Symbol
    gauge_version::Symbol
end

"""
    ShellLocalAngularProfile

Localized functions `φ_α(Ω)` on the sphere, one for each point of a point set. [`shell_local_angular_profile`](@ref) and
[`coiflet_angular_profile`](@ref) make them. They are orthonormal, and together they describe every spherical harmonic up to l =
`basis.l_inject` exactly.

`basis.injected_overlap[a, α]` is the integral of `φ_α` times the harmonic `basis.injected_channels[a]`. The entries of `labels` only count
the functions: no single function is a harmonic, also not the one with the label `exact_l1_m0`. `profile_id` is a checksum.
"""
struct ShellLocalAngularProfile
    key::ShellLocalAngularProfileKey
    basis::ShellLocalInjectedAngularBasis
    labels::Vector{String}
    block_kinds::Vector{Symbol}
    exact_labels::Vector{String}
    mixed_labels::Vector{String}
    gauge_metadata::NamedTuple
    diagnostics::NamedTuple
    profile_id::String
end

"""
    ShellLocalAngularProfileOverlap

The overlaps between the functions of two angular bases, made by [`adjacent_shell_local_angular_profile_overlap`](@ref). `overlap` has a row
for each function of the first basis and a column for each function of the second.
"""
struct ShellLocalAngularProfileOverlap
    source_profile_id::String
    target_profile_id::String
    source_labels::Vector{String}
    target_labels::Vector{String}
    overlap::Matrix{Float64}
    source_exact_count::Int
    source_mixed_count::Int
    target_exact_count::Int
    target_mixed_count::Int
    shell_independent::Bool
    diagnostics::NamedTuple
end

const _SHELL_LOCAL_ANGULAR_PROFILE_GAUGE_VERSION =
    :v1_seed_order_dominant_positive

"""
    evaluate_angular_basis(angular_basis, directions)

The values of the functions of an angular basis: a row for each direction, a column for each function. `directions` has a direction (x, y,
z) of length one in each row.
"""
function evaluate_angular_basis(shell::ShellLocalInjectedAngularBasis, directions::AbstractMatrix{<:Real})
    size(directions, 2) == 3 && all(isfinite, directions) ||
        throw(ArgumentError("directions must be a finite N-by-3 matrix"))
    all(i -> isapprox(sum(abs2, view(directions, i, :)), 1.0; atol=1e-10, rtol=1e-10), axes(directions, 1)) ||
        throw(ArgumentError("directions must be unit vectors"))
    ylm = [_real_spherical_harmonic(ch, view(directions, i, :))
           for i in axes(directions, 1), ch in shell.injected_channels.channel_data]
    prototypes = exp.((directions * transpose(shell.point_set.coordinates) .- 1) .* transpose(shell.kappa))
    return ylm * shell.ylm_coefficients + prototypes * shell.prototype_coefficients
end
evaluate_angular_basis(profile::ShellLocalAngularProfile, directions::AbstractMatrix{<:Real}) =
    evaluate_angular_basis(profile.basis, directions)
const _SHELL_LOCAL_ANGULAR_CACHE_LOCK = ReentrantLock()
const _SHELL_LOCAL_ANGULAR_PROFILE_CACHE =
    Ref{Union{Nothing,Dict{ShellLocalAngularProfileKey,ShellLocalAngularProfile}}}(nothing)
const _SHELL_LOCAL_ANGULAR_PROFILE_OVERLAP_CACHE =
    Ref{Union{Nothing,Dict{Tuple{String,String},ShellLocalAngularProfileOverlap}}}(nothing)

function Base.show(io::IO, shell::ShellLocalInjectedAngularBasis)
    print(
        io,
        "ShellLocalInjectedAngularBasis(order=",
        shell.point_set.order,
        ", l_inject=",
        shell.l_inject,
        ", injected_count=",
        shell.injected_count,
        ", whitened_complement_count=",
        shell.whitened_complement_count,
        ", final_count=",
        shell.final_count,
        ")",
    )
end

function Base.show(io::IO, profile::ShellLocalAngularProfile)
    print(
        io,
        "ShellLocalAngularProfile(order=",
        profile.key.order,
        ", l_inject=",
        profile.key.l_inject,
        ", dim=",
        profile.basis.final_count,
        ", profile_id=",
        repr(profile.profile_id),
        ")",
    )
end

function Base.show(io::IO, overlap::ShellLocalAngularProfileOverlap)
    print(
        io,
        "ShellLocalAngularProfileOverlap(source=",
        repr(overlap.source_profile_id),
        ", target=",
        repr(overlap.target_profile_id),
        ", size=",
        size(overlap.overlap),
        ", shell_independent=",
        overlap.shell_independent,
        ")",
    )
end

function _angular_digest_float_vector(values::AbstractVector{<:Real})
    text = join((bitstring(Float64(value)) for value in values), "\n")
    return bytes2hex(SHA.sha1(text))
end

function _angular_digest_float_matrix(values::AbstractMatrix{<:Real})
    text =
        join((bitstring(Float64(value)) for value in vec(Matrix{Float64}(values))), "\n")
    return bytes2hex(SHA.sha1(text))
end

function _angular_digest_strings(values::AbstractVector{<:AbstractString})
    return bytes2hex(SHA.sha1(join(values, "\n")))
end

function _shell_local_angular_profile_cache()
    cache = _SHELL_LOCAL_ANGULAR_PROFILE_CACHE[]
    if cache === nothing
        cache = Dict{ShellLocalAngularProfileKey,ShellLocalAngularProfile}()
        _SHELL_LOCAL_ANGULAR_PROFILE_CACHE[] = cache
    end
    return cache
end

function _shell_local_angular_profile_overlap_cache()
    cache = _SHELL_LOCAL_ANGULAR_PROFILE_OVERLAP_CACHE[]
    if cache === nothing
        cache = Dict{Tuple{String,String},ShellLocalAngularProfileOverlap}()
        _SHELL_LOCAL_ANGULAR_PROFILE_OVERLAP_CACHE[] = cache
    end
    return cache
end

function _cached_shell_local_angular!(build, cache, key)
    # A coiflet cache miss can build its ordinary parent under the same lock.
    return lock(_SHELL_LOCAL_ANGULAR_CACHE_LOCK) do
        get!(build, cache(), key)
    end
end

_angular_small_argument_cutoff() = 1.0e-8

# Normalize during recurrence; separate factorials and raw polynomials lose range at high m.
# The normalized function at x = cos θ. Near the z axis x is 1 up to rounding and says little about θ. So the caller gives sin θ too, and for
# |x| > 1/2 the sum uses t = 1 − |x|, which sin θ gives with all digits.
function _normalized_associated_legendre(l::Int, m::Int, x::Float64, sintheta::Float64)
    0 <= m <= l || throw(ArgumentError("_normalized_associated_legendre requires 0 <= m <= l"))
    pmm = 1 / sqrt(4 * pi)
    for k in 1:m
        pmm *= -sqrt((2k + 1) / (2k)) * sintheta
    end
    l == m && return pmm
    near_axis, t = abs(x) > 0.5, sintheta^2 / (1 + abs(x))
    p_prev = pmm
    p_curr = sqrt(2m + 3.0) * (near_axis ? pmm - t * pmm : abs(x) * pmm)
    for ell in (m + 2):l
        a = sqrt((4.0 * ell^2 - 1) / (ell^2 - m^2))
        b = sqrt((4.0 * (ell - 1)^2 - 1) / ((ell - 1)^2 - m^2))
        p_prev, p_curr = p_curr, a * (near_axis ? p_curr - p_prev / b - t * p_curr : abs(x) * p_curr - p_prev / b)
    end
    return x < 0 && isodd(l + m) ? -p_curr : p_curr
end

function _real_spherical_harmonic(channel::YlmChannel, direction::AbstractVector{<:Real})
    x = Float64(direction[1])
    y = Float64(direction[2])
    z = Float64(direction[3])
    phi = atan(y, x)
    l = channel.l
    m = channel.m
    mm = abs(m)
    plm = _normalized_associated_legendre(l, mm, z, hypot(x, y))

    if m == 0
        return plm
    elseif m > 0
        return sqrt(2.0) * plm * cos(mm * phi)
    else
        return sqrt(2.0) * plm * sin(mm * phi)
    end
end

"""
    real_spherical_harmonic(l, m, direction)

Real spherical harmonic `Y_lm` in the direction (x, y, z), whose length does not matter. A matrix with one direction in each row
gives a vector of values. The integral of `Y_lm²` over the sphere is one.

With the associated Legendre function `P_l^m` that contains the sign (−1)^m, a norm N, and m > 0:

    Y_l0 = N P_l^0(cos θ),   Y_lm = √2 N P_l^m(cos θ) cos(mφ),   Y_l,−m = √2 N P_l^m(cos θ) sin(mφ).

So `Y_1,−1`, `Y_10` and `Y_11` are −y, z and −x times √(3/4π)/r. All real harmonics in the library have these signs.

```julia
real_spherical_harmonic(1, 0, (0.0, 0.0, 2.0))      # √(3/4π) = 0.4886
```
"""
function real_spherical_harmonic(l::Integer, m::Integer, direction)
    length(direction) == 3 || throw(ArgumentError("a direction has three components"))
    vector = Float64[component for component in direction]
    r = norm(vector)
    0 < r < Inf || throw(ArgumentError("a direction must be finite and not zero"))
    return _real_spherical_harmonic(YlmChannel(Int(l), Int(m)), vector ./ r)
end

real_spherical_harmonic(l::Integer, m::Integer, directions::AbstractMatrix{<:Real}) =
    [real_spherical_harmonic(l, m, direction) for direction in eachrow(directions)]

function _scaled_spherical_besseli(l::Int, k::Float64)
    k == 0.0 && return l == 0 ? 1.0 : 0.0
    return sqrt(pi / (2 * k)) * SpecialFunctions.besselix(l + 0.5, k)
end

function _prototype_overlap(coordinates::AbstractMatrix{<:Real}, kappa::AbstractVector{<:Real}, i::Int, j::Int)
    ki = Float64(kappa[i])
    kj = Float64(kappa[j])
    c = clamp(dot(view(coordinates, i, :), view(coordinates, j, :)), -1.0, 1.0)
    radius_squared = (ki - kj)^2 + 2.0 * ki * kj * (1.0 + c)
    radius = sqrt(max(radius_squared, 0.0))

    if radius < _angular_small_argument_cutoff()
        sinhc_series = 1.0 + radius_squared / 6.0 + (radius_squared^2) / 120.0
        return 4 * pi * exp(-(ki + kj)) * sinhc_series
    end

    tail = radius - (ki + kj)
    one_minus_tail = -expm1(-2 * radius)
    return 4 * pi * 0.5 * exp(tail) * (one_minus_tail / radius)
end

function _prototype_kinetic(coordinates::AbstractMatrix{<:Real}, kappa::AbstractVector{<:Real}, i::Int, j::Int)
    ki = Float64(kappa[i])
    kj = Float64(kappa[j])
    c = clamp(dot(view(coordinates, i, :), view(coordinates, j, :)), -1.0, 1.0)
    radius_squared = (ki - kj)^2 + 2.0 * ki * kj * (1.0 + c)
    radius = sqrt(max(radius_squared, 0.0))

    if radius < 0.1        # the series, because the differences below lose digits
        ecut = exp(-(ki + kj))
        z0 = 4 * pi * ecut * evalpoly(radius_squared, (1, 1 / 6, 1 / 120, 1 / 5040, 1 / 362880))
        z1 = 4 * pi * ecut * evalpoly(radius_squared, (1 / 3, 1 / 30, 1 / 840, 1 / 45360))
        psi = 4 * pi * ecut * evalpoly(radius_squared, (1 / 15, 1 / 210, 1 / 7560, 1 / 498960))
        ua = ki + kj * c
        va = kj + ki * c
        return 0.5 * (ki * kj * (c * (z0 - z1) - (ua * va) * psi))
    end

    tail = radius - (ki + kj)
    scale = 0.5 * exp(tail)
    one_minus_tail = -expm1(-2 * radius)
    exp_minus_two_radius = 1 - one_minus_tail
    term1 = scale * (1 + exp_minus_two_radius)
    term2 = scale * (one_minus_tail / radius)
    z0 = 4 * pi * term2
    z1 = 4 * pi * (term1 - term2) / (radius^2)
    z2 = 4 * pi * (term2 - 2 * (term1 - term2) / (radius^2))
    psi = (z2 - z1) / (radius^2)
    ua = ki + kj * c
    va = kj + ki * c
    return 0.5 * (ki * kj * (c * (z0 - z1) - (ua * va) * psi))
end

function _kappa_from_nearest_neighbor(coordinates::AbstractMatrix{<:Real}; beta::Real = 2.0, eps::Real = 1.0e-12)
    npoints = size(coordinates, 1)
    dots = Matrix{Float64}(coordinates * transpose(coordinates))
    for i in 1:npoints
        dots[i, i] = -Inf
    end
    cmax = [maximum(view(dots, i, :)) for i in 1:npoints]
    theta_nn = acos.(clamp.(cmax, -1.0, 1.0))
    kappa = (Float64(beta)^2) ./ (theta_nn .^ 2 .+ Float64(eps))
    return kappa, theta_nn
end

function _prototype_overlap_matrix(coordinates::AbstractMatrix{<:Real}, kappa::AbstractVector{<:Real})
    npoints = length(kappa)
    overlap = Matrix{Float64}(undef, npoints, npoints)
    for j in 1:npoints, i in 1:j
        value = _prototype_overlap(coordinates, kappa, i, j)
        overlap[i, j] = value
        overlap[j, i] = value
    end
    return overlap
end

function _prototype_kinetic_matrix(coordinates::AbstractMatrix{<:Real}, kappa::AbstractVector{<:Real})
    npoints = length(kappa)
    kinetic = Matrix{Float64}(undef, npoints, npoints)
    for j in 1:npoints, i in 1:j
        value = _prototype_kinetic(coordinates, kappa, i, j)
        kinetic[i, j] = value
        kinetic[j, i] = value
    end
    return kinetic
end

function _symmetric_inverse_square_root(overlap::AbstractMatrix{<:Real}; tau::Real = 1.0e-12)
    values, vectors = eigen(Symmetric(Matrix{Float64}(overlap)))
    cutoff = tau * max(1.0, last(values))
    first(values) >= cutoff || throw(ArgumentError(
        "these functions are nearly dependent: their overlap has an eigenvalue of $(first(values)), below $cutoff"))
    return vectors * Diagonal(1.0 ./ sqrt.(values)) * transpose(vectors)
end

function _choose_l_inject(npoints::Int)
    ny = 0
    l_keep = 0
    for l in 0:200
        ny_new = ny + (2 * l + 1)
        if 2 * ny_new <= npoints
            ny = ny_new
            l_keep = l
        else
            break
        end
    end
    return l_keep
end

function _ylm_prototype_coupling(
    coordinates::AbstractMatrix{<:Real},
    kappa::AbstractVector{<:Real},
    orthonormalizer::AbstractMatrix{<:Real},
    channels::YlmChannelSet,
)
    npoints = length(kappa)
    nchannels = length(channels)
    ylm_to_prototype = zeros(Float64, nchannels, npoints)

    for row in eachindex(channels.channel_data), j in 1:npoints
        channel = channels[row]
        ylm_to_prototype[row, j] =
            4 * pi * _scaled_spherical_besseli(channel.l, Float64(kappa[j])) *
            _real_spherical_harmonic(channel, view(coordinates, j, :))
    end

    all(isfinite, ylm_to_prototype) ||
        throw(ArgumentError("nonfinite spherical-harmonic prototype coupling"))
    return ylm_to_prototype, ylm_to_prototype * orthonormalizer
end

function _grand_from_injected_coupling(coupling::AbstractMatrix{<:Real}; tau::Real = 1.0e-12, whiten::Symbol = :svd)
    nchannels, npoints = size(coupling)

    if whiten == :chol
        complement_overlap = Symmetric(Matrix(I, npoints, npoints) .- transpose(coupling) * coupling)
        eigen_data = eigen(complement_overlap)
        cutoff = Float64(tau) * max(1.0, maximum(eigen_data.values))
        keep = findall(i -> eigen_data.values[i] > cutoff, eachindex(eigen_data.values))
        complement_transform = eigen_data.vectors[:, keep] * Diagonal(1.0 ./ sqrt.(eigen_data.values[keep]))
    elseif whiten == :svd
        factor = svd(coupling; full = true)
        delta = ones(Float64, npoints)
        for i in eachindex(factor.S)
            delta[i] = max(1 - factor.S[i]^2, 0.0)
        end
        cutoff = Float64(tau) * max(1.0, maximum(delta))
        keep = findall(i -> delta[i] > cutoff, 1:npoints)
        complement_transform = factor.V[:, keep] * Diagonal(1.0 ./ sqrt.(delta[keep]))
    else
        throw(ArgumentError("unsupported whitening mode $(repr(whiten)); expected :svd or :chol"))
    end

    complement_count = size(complement_transform, 2)
    grand_transform = [
        Matrix(I, nchannels, nchannels)   -coupling * complement_transform;
        zeros(Float64, npoints, nchannels) complement_transform;
    ]
    return grand_transform, complement_transform, complement_count
end

function _orthogonal_complement(keep::AbstractMatrix{<:Real}, ambient::AbstractMatrix{<:Real})
    size(keep, 1) == size(ambient, 1) ||
        throw(ArgumentError("orthogonal complement requires matching row counts"))

    nrows = size(ambient, 1)
    nkeep = size(keep, 2)
    if nkeep == 0
        factor = qr(Matrix{Float64}(ambient))
        return Matrix(factor.Q)[:, 1:size(ambient, 2)]
    end

    keep_augmented = Matrix(I, nrows, nrows)
    keep_augmented[:, 1:nkeep] = keep
    keep_span = Matrix(qr(keep_augmented).Q)[:, 1:nkeep]
    ambient_residual = ambient - keep_span * (transpose(keep_span) * ambient)
    nret = size(ambient, 2) - nkeep
    factor = svd(ambient_residual)
    return factor.U[:, 1:nret]
end

function _put_in_orbitals(seed::AbstractMatrix{<:Real}, exact_orbitals::AbstractMatrix{<:Real})
    other_orbitals = _orthogonal_complement(exact_orbitals, seed)
    scaffold = hcat(exact_orbitals, other_orbitals)
    projected = scaffold * (transpose(scaffold) * seed)
    norm_square = Symmetric(transpose(projected) * projected)
    return projected * inv(sqrt(norm_square))
end

function _dominant_column_index(values::AbstractVector{<:Real})
    best_index = 1
    best_value = abs(Float64(values[1]))
    for i in 2:length(values)
        trial = abs(Float64(values[i]))
        if trial > best_value + 1.0e-15
            best_index = i
            best_value = trial
        elseif abs(trial - best_value) <= 1.0e-15 && i < best_index
            best_index = i
        end
    end
    return best_index
end

function _canonicalize_grand_orbitals(
    grand_coefficients::AbstractMatrix{<:Real},
    injected_count::Int,
)
    grand = Matrix{Float64}(grand_coefficients)
    nambient, norbitals = size(grand)
    injected_count <= norbitals ||
        throw(ArgumentError("canonical grand orbital split requires injected_count <= norbitals"))

    exact = copy(grand[:, 1:injected_count])
    exact_signs = ones(Float64, injected_count)
    for i in 1:injected_count
        exact[i, i] < 0.0 && (exact[:, i] .*= -1.0; exact_signs[i] = -1.0)
    end

    mixed_count = norbitals - injected_count
    mixed = zeros(Float64, nambient, mixed_count)
    dominant_indices = Int[]
    dominant_values = Float64[]
    mixed_signs = Float64[]

    if mixed_count > 0
        # Preserve the seed-order mixed complement produced by `_put_in_orbitals`
        # so downstream density-density benchmarks keep the historical working
        # basis. The explicit gauge layer here only fixes per-vector signs.
        mixed .= grand[:, injected_count+1:end]
        dominant_indices = Vector{Int}(undef, mixed_count)
        dominant_values = Vector{Float64}(undef, mixed_count)
        mixed_signs = ones(Float64, mixed_count)
        for j in 1:mixed_count
            dominant_index = _dominant_column_index(view(mixed, :, j))
            dominant_value = mixed[dominant_index, j]
            if dominant_value < 0.0
                mixed[:, j] .*= -1.0
                dominant_value = -dominant_value
                mixed_signs[j] = -1.0
            end
            dominant_indices[j] = dominant_index
            dominant_values[j] = dominant_value
        end
    end

    canonical = hcat(exact, mixed)
    metadata = (
        gauge_version = _SHELL_LOCAL_ANGULAR_PROFILE_GAUGE_VERSION,
        mixed_orientation_strategy = :seed_order,
        exact_signs = exact_signs,
        mixed_dominant_grand_indices = dominant_indices,
        mixed_dominant_grand_values = dominant_values,
        mixed_signs = mixed_signs,
    )
    return canonical, metadata
end

function _kinetic_eigenvalue(channel::YlmChannel)
    return 0.5 * channel.l * (channel.l + 1)
end

function _shell_local_raw_overlap(
    ylm_to_prototype::AbstractMatrix{<:Real},
    prototype_overlap::AbstractMatrix{<:Real},
)
    ny = size(ylm_to_prototype, 1)
    npoints = size(prototype_overlap, 1)
    overlap = zeros(Float64, ny + npoints, ny + npoints)
    overlap[1:ny, 1:ny] .= Matrix(I, ny, ny)
    overlap[1:ny, ny+1:end] .= ylm_to_prototype
    overlap[ny+1:end, 1:ny] .= transpose(ylm_to_prototype)
    overlap[ny+1:end, ny+1:end] .= prototype_overlap
    return overlap
end

function _shell_local_raw_kinetic(
    channels::YlmChannelSet,
    ylm_to_prototype::AbstractMatrix{<:Real},
    prototype_kinetic::AbstractMatrix{<:Real},
)
    ny = length(channels)
    npoints = size(prototype_kinetic, 1)
    kinetic = zeros(Float64, ny + npoints, ny + npoints)
    for i in 1:ny
        eigenvalue = _kinetic_eigenvalue(channels[i])
        kinetic[i, i] = eigenvalue
        kinetic[i, ny+1:end] .= eigenvalue .* view(ylm_to_prototype, i, :)
    end
    kinetic[ny+1:end, 1:ny] .= transpose(kinetic[1:ny, ny+1:end])
    kinetic[ny+1:end, ny+1:end] .= prototype_kinetic
    return kinetic
end

function _shell_local_point_set_checksum(point_set::SpherePointSet)
    return _angular_digest_float_matrix(point_set.coordinates)
end

function _shell_local_profile_key(
    point_set::SpherePointSet;
    beta::Real,
    l_inject::Union{Int,Symbol},
    tau::Real,
    whiten::Symbol,
)
    resolved_l_inject =
        l_inject === :auto ? _choose_l_inject(point_set.cardinality) : Int(l_inject)
    resolved_l_inject >= 0 || throw(ArgumentError("l_inject must be >= 0"))
    return ShellLocalAngularProfileKey(
        point_set.provenance.source_tag,
        _shell_local_point_set_checksum(point_set),
        point_set.order,
        Float64(beta),
        resolved_l_inject,
        Float64(tau),
        whiten,
        _SHELL_LOCAL_ANGULAR_PROFILE_GAUGE_VERSION,
    )
end

function _exact_profile_labels(channels::YlmChannelSet)
    return ["exact_l$(channel.l)_m$(channel.m)" for channel in channels.channel_data]
end

function _mixed_profile_labels(mixed_count::Int)
    return ["mixed_$(i)" for i in 1:mixed_count]
end

function _build_shell_local_angular_profile_uncached(
    point_set::SpherePointSet;
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
)
    key = _shell_local_profile_key(
        point_set;
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    )
    prototype_count = point_set.cardinality
    shell_weights = fill(4 * pi / prototype_count, prototype_count)
    coordinates = point_set.coordinates
    kappa, theta_nn = _kappa_from_nearest_neighbor(coordinates; beta = key.beta)
    prototype_overlap = _prototype_overlap_matrix(coordinates, kappa)
    prototype_kinetic = _prototype_kinetic_matrix(coordinates, kappa)
    prototype_orthonormalizer =
        _symmetric_inverse_square_root(prototype_overlap; tau = key.tau)

    injected_channels = ylm_channels(key.l_inject)
    injected_count = length(injected_channels)
    injected_count < prototype_count ||
        throw(
            ArgumentError(
                "shell-local injection requires injected_count < prototype_count; got $(injected_count) and $(prototype_count)",
            ),
        )

    ylm_to_prototype, ylm_to_orthogonalized =
        _ylm_prototype_coupling(
            coordinates,
            kappa,
            prototype_orthonormalizer,
            injected_channels,
        )
    # If a combination of the harmonics vanishes at all points, the functions below would not be orthonormal.
    minimum(svdvals(ylm_to_orthogonalized)) > 1.0e-3 || throw(ArgumentError(
        "these $prototype_count points cannot tell the harmonics up to l = $(key.l_inject) apart. Take a smaller `l_inject` or other points"))
    raw_to_grand, complement_transform, complement_count =
        _grand_from_injected_coupling(ylm_to_orthogonalized; tau = key.tau, whiten = key.whiten)

    exact_orbitals =
        vcat(
            Matrix(I, injected_count, injected_count),
            zeros(Float64, complement_count, injected_count),
        )
    seed_complement =
        Symmetric(
            Matrix(I, prototype_count, prototype_count) .-
            transpose(ylm_to_orthogonalized) * ylm_to_orthogonalized,
        )
    seed =
        vcat(
            ylm_to_orthogonalized,
            transpose(complement_transform) * seed_complement,
        )
    grand_coefficients_raw = _put_in_orbitals(seed, exact_orbitals)
    grand_coefficients, gauge_metadata =
        _canonicalize_grand_orbitals(grand_coefficients_raw, injected_count)

    raw_coefficients_ylm_phi = raw_to_grand * grand_coefficients
    ylm_coefficients = raw_coefficients_ylm_phi[1:injected_count, :]
    phi_coefficients = raw_coefficients_ylm_phi[injected_count+1:end, :]
    prototype_coefficients = prototype_orthonormalizer * phi_coefficients

    raw_overlap = _shell_local_raw_overlap(ylm_to_prototype, prototype_overlap)
    raw_kinetic =
        _shell_local_raw_kinetic(
            injected_channels,
            ylm_to_prototype,
            prototype_kinetic,
        )
    raw_coefficients = vcat(ylm_coefficients, prototype_coefficients)

    final_overlap = transpose(raw_coefficients) * raw_overlap * raw_coefficients
    final_overlap = 0.5 .* (final_overlap .+ transpose(final_overlap))
    final_kinetic = transpose(raw_coefficients) * raw_kinetic * raw_coefficients
    final_kinetic = 0.5 .* (final_kinetic .+ transpose(final_kinetic))
    injected_overlap = raw_overlap[1:injected_count, :] * raw_coefficients
    injected_kinetic = injected_overlap * final_kinetic * transpose(injected_overlap)
    injected_kinetic = 0.5 .* (injected_kinetic .+ transpose(injected_kinetic))

    basis = ShellLocalInjectedAngularBasis(
        point_set,
        key.beta,
        shell_weights,
        theta_nn,
        kappa,
        key.l_inject,
        injected_channels,
        prototype_count,
        injected_count,
        complement_count,
        prototype_count,
        prototype_overlap,
        prototype_kinetic,
        prototype_orthonormalizer,
        ylm_to_prototype,
        raw_to_grand,
        grand_coefficients,
        ylm_coefficients,
        prototype_coefficients,
        final_overlap,
        final_kinetic,
        injected_overlap,
        injected_kinetic,
    )

    return _wrap_shell_local_angular_profile(key, basis, gauge_metadata)
end

function _wrap_shell_local_angular_profile(
    key::ShellLocalAngularProfileKey,
    basis::ShellLocalInjectedAngularBasis,
    gauge_metadata::NamedTuple,
)
    exact_labels = _exact_profile_labels(basis.injected_channels)
    mixed_count = basis.final_count - basis.injected_count
    mixed_labels = _mixed_profile_labels(mixed_count)
    labels = vcat(exact_labels, mixed_labels)
    block_kinds = vcat(
        fill(:exact, basis.injected_count),
        fill(:mixed, mixed_count),
    )

    diagnostics = (
        shell = shell_local_injected_angular_diagnostics(basis),
        final_overlap_checksum = _angular_digest_float_matrix(basis.final_overlap),
        final_kinetic_checksum = _angular_digest_float_matrix(basis.final_kinetic),
        grand_coefficients_checksum = _angular_digest_float_matrix(basis.grand_coefficients),
        label_checksum = _angular_digest_strings(labels),
        exact_count = basis.injected_count,
        mixed_count = mixed_count,
    )
    profile_id = bytes2hex(
        SHA.sha1(
            join(
                (
                    key.point_set_source_tag,
                    key.point_set_checksum,
                    string(key.order),
                    bitstring(key.beta),
                    string(key.l_inject),
                    bitstring(key.tau),
                    string(key.whiten),
                    string(key.gauge_version),
                    diagnostics.final_overlap_checksum,
                    diagnostics.grand_coefficients_checksum,
                ),
                "\n",
            ),
        ),
    )

    return ShellLocalAngularProfile(
        key,
        basis,
        labels,
        block_kinds,
        exact_labels,
        mixed_labels,
        gauge_metadata,
        diagnostics,
        profile_id,
    )
end

"""
    shell_local_angular_profile(n; beta = 2.0, l_inject = :auto)
    shell_local_angular_profile(point_set; beta = 2.0, l_inject = :auto)

Angular gausslets: n localized functions on the sphere, one for each point of the library's set
[`sphere_point_set(n)`](@ref sphere_point_set) or of your own [`SpherePointSet`](@ref). The result is a [`ShellLocalAngularProfile`](@ref).

Each function begins as exp(κ (cos θ − 1)), where θ is the angle to its point. Then the spherical harmonics up to l = `l_inject` are put in
exactly, and the functions are made orthonormal while they change as little as possible.

- `beta` sets the width: κ = `beta`²/θ₁² with the angle θ₁ to the nearest other point. A larger number makes the functions narrower.
- `l_inject = :auto` takes at most half as many harmonics as there are points.
- `tau` and `whiten` (`:svd` or `:chol`) say how nearly dependent combinations of functions are found and removed. The usual values need no
  change.

For the most accurate interaction take [`coiflet_angular_profile`](@ref).
"""
function shell_local_angular_profile(
    order::Int;
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
)
    return shell_local_angular_profile(
        sphere_point_set(order);
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    )
end

function shell_local_angular_profile(
    point_set::SpherePointSet;
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
)
    key = _shell_local_profile_key(
        point_set;
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    )
    return _cached_shell_local_angular!(_shell_local_angular_profile_cache, key) do
        _build_shell_local_angular_profile_uncached(
            point_set;
            beta = beta,
            l_inject = key.l_inject,
            tau = tau,
            whiten = whiten,
        )
    end
end

"""
    adjacent_shell_local_angular_profile_overlap(first, second)
    adjacent_shell_local_angular_profile_overlap(n₁, n₂; beta = 2.0, l_inject = :auto)

The overlaps `∫ φ_α ψ_β dΩ` between the functions φ of one [`ShellLocalAngularProfile`](@ref) and ψ of another. With them orbitals can be
taken from one to the other. The matrix `result.overlap` has one row per function of the first and one column per function of the second.
Two numbers stand for the bases that [`shell_local_angular_profile`](@ref) makes from them.
"""
function adjacent_shell_local_angular_profile_overlap(
    source::ShellLocalAngularProfile,
    target::ShellLocalAngularProfile,
)
    cache_key = (source.profile_id, target.profile_id)
    return _cached_shell_local_angular!(_shell_local_angular_profile_overlap_cache, cache_key) do
        overlap = _shell_local_overlap(source.basis, target.basis)
        singular_values = svdvals(overlap)
        diagnostics = (
            overlap_checksum = _angular_digest_float_matrix(overlap),
            inf_norm = opnorm(overlap, Inf),
            frobenius_norm = norm(overlap),
            min_singular_value = minimum(singular_values),
            max_singular_value = maximum(singular_values),
            exact_block_inf_norm =
                opnorm(overlap[1:source.basis.injected_count, 1:target.basis.injected_count], Inf),
        )
        ShellLocalAngularProfileOverlap(
            source.profile_id,
            target.profile_id,
            copy(source.labels),
            copy(target.labels),
            overlap,
            source.basis.injected_count,
            source.basis.final_count - source.basis.injected_count,
            target.basis.injected_count,
            target.basis.final_count - target.basis.injected_count,
            true,
            diagnostics,
        )
    end
end

function adjacent_shell_local_angular_profile_overlap(
    source_order::Int,
    target_order::Int;
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
)
    source = shell_local_angular_profile(
        source_order;
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    )
    target = shell_local_angular_profile(
        target_order;
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    )
    return adjacent_shell_local_angular_profile_overlap(source, target)
end

"""
    build_shell_local_injected_angular_basis(n; kwargs...)
    build_shell_local_injected_angular_basis(point_set; kwargs...)

`shell_local_angular_profile(…).basis`. Use [`shell_local_angular_profile`](@ref): all calls take its result.
"""
function build_shell_local_injected_angular_basis(
    order::Int;
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
)
    return build_shell_local_injected_angular_basis(
        sphere_point_set(order);
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    )
end

function build_shell_local_injected_angular_basis(
    point_set::SpherePointSet;
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
)
    return shell_local_angular_profile(
        point_set;
        beta = beta,
        l_inject = l_inject,
        tau = tau,
        whiten = whiten,
    ).basis
end

"""
    shell_local_injected_angular_diagnostics(profile.basis)

How exact an angular basis is. `profile` is the result of [`shell_local_angular_profile`](@ref) or [`coiflet_angular_profile`](@ref).
`overlap_error` says how far the functions are from orthonormal, `injected_exactness_error` how far they are
from describing the harmonics up to `l_inject` exactly, and `injected_kinetic_error` how far the kinetic energies of these harmonics are
from l(l+1)/2.
"""
function shell_local_injected_angular_diagnostics(shell::ShellLocalInjectedAngularBasis)
    identity_final = Matrix(I, shell.final_count, shell.final_count)
    identity_injected = Matrix(I, shell.injected_count, shell.injected_count)
    expected_kinetic = Diagonal([_kinetic_eigenvalue(channel) for channel in shell.injected_channels])
    injected_gram = shell.injected_overlap * transpose(shell.injected_overlap)

    return (
        order = shell.point_set.order,
        cardinality = shell.point_set.cardinality,
        l_inject = shell.l_inject,
        prototype_count = shell.prototype_count,
        injected_count = shell.injected_count,
        whitened_complement_count = shell.whitened_complement_count,
        final_count = shell.final_count,
        overlap_error = opnorm(shell.final_overlap - identity_final, Inf),
        injected_exactness_error = opnorm(injected_gram - identity_injected, Inf),
        injected_kinetic_error = opnorm(shell.injected_kinetic - expected_kinetic, Inf),
        injected_kinetic_eigenvalues = eigvals(Symmetric(shell.injected_kinetic)),
        expected_injected_kinetic_eigenvalues = diag(expected_kinetic),
        nn_ratio = shell.point_set.nn_ratio,
        nearest_neighbor_angles = copy(shell.theta_nn),
        kappa = copy(shell.kappa),
    )
end

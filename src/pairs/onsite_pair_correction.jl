# The on-site pair correction. Two electrons on one gausslet cannot avoid each other within it, so a pair of electrons comes out too high.
# The correction lowers V_ii by λ_i |b_i|. The shape b_i follows from V and the integrals of the gausslets, and the few strengths λ from
# the energies of a few pairs. A pair energy is what two electrons gain when they may move freely while all others stay in their orbitals.

const _ONSITE_CONSTANT = 32 * (sqrt(2.0) - 1) / (3pi)

"""
    onsite_shift(V, weights; gausslets)

The change of `V_ii` for the strength λ = 1, in hartree: `b_i = -κ / (w_i² V_ii³)` with `κ = 32(√2 - 1)/(3π)`. `weights` holds the integrals
`w_i` of the functions, from [`integral_weights`](@ref), and V is [already divided by them](@ref "Is V divided by the integrals?").
`gausslets` are the numbers of the gausslets, from [`gausslet_range`](@ref). The other functions get 0, because the formula does not hold for added Gaussians.
For a gausslet `w_i² V_ii³` is of the order of 10, whatever its size is. If it is 0.001 or less the call stops, because hardly any gausslet is like that. This finds most mistakes in `gausslets`,
but not all of them: a wide added Gaussian can have a larger value. So always take the numbers from [`gausslet_range`](@ref).
"""
function onsite_shift(V::AbstractMatrix{<:Real}, weights::AbstractVector{<:Real}; gausslets)
    size(V) == (length(weights), length(weights)) || throw(DimensionMismatch("V is $(size(V)), but there are $(length(weights)) weights"))
    b = zeros(length(weights))
    for i in gausslets
        V[i, i] > 0 && isfinite(V[i, i]) && isfinite(weights[i]) && weights[i] != 0 ||
            throw(ArgumentError("function $i has V_ii = $(V[i, i]) and the integral $(weights[i]), so it is no gausslet with a repulsion"))
        # The size of a gausslet does not matter here. Very flat ones, on a narrow shell far from the nucleus, had 0.09. Among the Gaussians that cc-pVTZ to
        # cc-pV6Z add to LiH and H₂ the smallest was below 1e-4, so this finds a range that holds all of them. With STO-3G, or with few Gaussians, it may not.
        weights[i]^2 * V[i, i]^3 > 1.0e-3 || throw(ArgumentError("function $i has V_ii = $(V[i, i]) and the integral $(weights[i]), which do not fit together for a gausslet. " *
            "Take the numbers of the gausslets from `gausslet_range`, without the added Gaussians, and V and the integrals of the same basis in the same order"))
        b[i] = -_ONSITE_CONSTANT / (weights[i]^2 * V[i, i]^3)
    end
    return b
end

"""
    symmetric_sites(centers; mirror = false, tol = 1e-6)

A number for each function, equal for functions that the symmetry of a linear molecule takes into each other: the rotations by 90° about the
z axis and the reflections that keep it. `mirror = true` adds the reflection of z, for two equal atoms at −R/2 and R/2. `centers` has a row
(x, y, z) for each function, as [`centers`](@ref) gives them. Coordinates count as equal if they differ by less than `tol`.

Two kinds of functions get one number without being equal. Far out, the basis of two unlike atoms treats x and y differently, because the corners of its layers belong to the
pieces at the x sides, and hardly any electrons are there. And in a Cartesian basis of one atom the added Gaussians have the place of the gausslet on the nucleus. In beryllium
this changes the pair energies by about 0.1 µHa.
"""
function symmetric_sites(centers::AbstractMatrix{<:Real}; mirror::Bool = false, tol::Real = 1.0e-6)
    size(centers, 2) == 3 || throw(DimensionMismatch("centers needs three columns: x, y and z"))
    across = sort(abs.(centers[:, 1:2]); dims = 2)
    keys = hcat(across, mirror ? abs.(centers[:, 3]) : centers[:, 3])
    numbers = mapslices(column -> _clusters(column, tol), keys; dims = 1)
    seen = Dict{NTuple{3,Int},Int}()
    return [get!(seen, Tuple(row), length(seen) + 1) for row in eachrow(numbers)]
end

# Equal numbers for values that a chain of steps below tol connects.
function _clusters(values, tol)
    order = sortperm(values)
    numbers = similar(order)
    numbers[order[1]] = 1
    for (before, i) in zip(order, order[2:end])
        numbers[i] = numbers[before] + (values[i] - values[before] > tol)
    end
    return numbers
end

"""
    group_fractions(occupations; sites = nothing)

How much each group of electrons counts on each function, a matrix with a row for each function and a column for each group. Its rows add
up to 1, or are 0 where no electron is. `occupations` has the same shape: the number of electrons, both spins together, that a group has on a function. With `sites` it is first
averaged over the functions with the same number, as [`symmetric_sites`](@ref) gives them. For an atom take the number of the radial shell.

The strength on function i is then `λ_i = Σ_a f[i, a] λ_a`, or `f * λ`.
"""
function group_fractions(occupations::AbstractMatrix{<:Real}; sites = nothing)
    all(x -> isfinite(x) && x >= 0, occupations) || throw(ArgumentError("occupations must be numbers of electrons, 0 or more"))
    averaged = Matrix{Float64}(occupations)
    if sites !== nothing
        length(sites) == size(occupations, 1) || throw(DimensionMismatch("sites needs one number for each function"))
        for members in values(_members(sites))
            averaged[members, :] .= sum(occupations[members, :]; dims = 1) ./ length(members)
        end
    end
    total = sum(averaged; dims = 2)
    return averaged ./ ifelse.(total .> 0, total, 1.0)      # where no electron is, there is nothing to correct
end

function _members(sites)
    members = Dict{eltype(sites),Vector{Int}}()
    for (i, site) in pairs(sites)
        push!(get!(members, site, Int[]), i)
    end
    return members
end

"""
    OnsitePairCorrection

The result of [`onsite_pair_correction`](@ref):

- `interaction`: V with the corrected diagonal;
- `shifts`: what was added to `V_ii`;
- `set_to_zero`: the functions whose corrected `V_ii` would be negative. It is 0 there.
"""
struct OnsitePairCorrection
    interaction::Matrix{Float64}
    shifts::Vector{Float64}
    set_to_zero::Vector{Int}
end

Base.show(io::IO, c::OnsitePairCorrection) = print(io, "OnsitePairCorrection(", length(c.shifts), " functions, ",
    count(!iszero, c.shifts), " corrected, ", length(c.set_to_zero), " of them set to zero)")

"""
    onsite_pair_correction(V, shifts)

V with `V_ii + d_i` on the diagonal, as an [`OnsitePairCorrection`](@ref). `shifts` holds the `d_i`, usually `(f * λ) .* b` with f from
[`group_fractions`](@ref) and b from [`onsite_shift`](@ref).

Far from the nuclei the gausslets are wide and `V_ii` is small. There `V_ii + d_i` can come out negative, and two electrons would be bound
where there is no nucleus. So it is set to 0 there. For the same reason the call stops if V has a negative element in such a row.
"""
function onsite_pair_correction(V::AbstractMatrix{<:Real}, shifts::AbstractVector{<:Real})
    size(V) == (length(shifts), length(shifts)) || throw(DimensionMismatch("V is $(size(V)), but there are $(length(shifts)) shifts"))
    all(isfinite, shifts) || throw(ArgumentError("the shifts must be finite numbers"))
    _check_symmetric("V", V)
    corrected, added = Matrix{Float64}(V), Vector{Float64}(shifts)
    negative = [i for i in eachindex(added) if added[i] < 0 && V[i, i] + added[i] < 0]
    for i in negative
        lowest, j = findmin(view(V, :, i))
        lowest > -1.0e-6 || throw(ArgumentError("V[$j, $i] = $lowest is negative. V must be a repulsion, or two electrons are bound far from the nuclei"))
        added[i] = -V[i, i]
    end
    for i in eachindex(added)
        corrected[i, i] = i in negative ? 0.0 : V[i, i] + added[i]
    end
    return OnsitePairCorrection(corrected, added, negative)
end

"""
    localize_orbitals(positions, orbitals)

Rotates occupied orbitals of one spin among each other until each is as compact as it can be (Foster and Boys): the sum of their squared distances between two
points of the same orbital is smallest. `orbitals` holds them in its orthonormal columns. `positions` holds the matrices of x, y and z, as
[`position_matrices`](@ref) returns them. Leave out the orbitals that shall stay as they are, such as those of the core.

The energies of single pairs depend on this choice. A triple bond becomes three equal bent bonds. For an atom take [`atomic_hybrids`](@ref) instead, because
an atom has equally compact orbitals in many directions.

The search starts from `starts` different rotations and returns the best result. Each search ends when a round over all pairs of orbitals gains less than `tol`.
"""
function localize_orbitals(positions, orbitals::AbstractMatrix{<:Real}; starts::Integer = 10, tol::Real = 1.0e-10, maxiter::Integer = 5000)
    _check_localization(positions, orbitals)
    n = size(orbitals, 2)
    n < 2 && return Matrix{Float64}(orbitals)
    axes = [orbitals' * matrix * orbitals for matrix in positions]
    found = [_localizing_rotation(axes, Matrix(qr([sin(start + 3i + 7j^2) for i in 1:n, j in 1:n]).Q), tol, maxiter) for start in 1:starts]
    return orbitals * found[argmax(last.(found))][1]
end

function _check_localization(positions, orbitals)
    all(matrix -> size(matrix) == (size(orbitals, 1), size(orbitals, 1)), positions) ||
        throw(DimensionMismatch("the position matrices are $(join(size.(collect(positions)), ", ")), but the orbitals have $(size(orbitals, 1)) elements"))
    norm(orbitals' * orbitals - I) < 1.0e-6 || throw(ArgumentError("the orbitals must be orthonormal columns"))
end

function _localizing_rotation(axes, U, tol, maxiter)
    # The total spread is smallest where the sum of the squared centers of the orbitals is largest.
    centers(u) = [dot(u, axis, u) for axis in axes]
    for _ in 1:maxiter
        gain = 0.0
        for a in 1:size(U, 2)-1, b in a+1:size(U, 2)
            x, y = U[:, a], U[:, b]
            half, across = (centers(x) .- centers(y)) ./ 2, [dot(x, axis, y) for axis in axes]
            # With the angle t the sum is a constant + even cos 4t + odd sin 4t.
            even, odd = sum(abs2, half) - sum(abs2, across), 2 * dot(half, across)
            angle = atan(odd, even) / 4
            U[:, a], U[:, b] = cos(angle) .* x .+ sin(angle) .* y, cos(angle) .* y .- sin(angle) .* x
            gain += hypot(even, odd) - even
        end
        # Not the angles: some orbitals, such as those of a bond of π type, can turn together at almost no cost.
        gain < tol && return (U, sum(sum(abs2, centers(u)) for u in eachcol(U)))
    end
    throw(ErrorException("the orbitals are not localized after $maxiter rounds"))
end

"""
    atomic_hybrids(positions, orbitals)

The hybrids of the valence orbitals of an atom to which the references of [`atomic_pair_energies`](@ref) belong. `orbitals` holds in orthonormal columns the 2s
orbital first, and then one, two or three 2p orbitals. The result has as many columns: two sp hybrids along the p orbital, three sp² hybrids in the plane
of the two, or four sp³ hybrids along (1, 1, 1), (1, −1, −1), (−1, 1, −1) and (−1, −1, 1). `positions` holds the matrices of x, y and z ([`position_matrices`](@ref)).

In O and F the energies depend on the angles between the hybrids of the two spins. So the p orbitals must lie along x, y and z, for example a single one of
the other spin along z.
"""
function atomic_hybrids(positions, orbitals::AbstractMatrix{<:Real})
    _check_localization(positions, orbitals)
    n = size(orbitals, 2)
    n <= 1 && return Matrix{Float64}(orbitals)
    n <= 4 || throw(ArgumentError("a 2s orbital and one to three 2p orbitals make hybrids, but there are $n orbitals"))
    s, p = orbitals[:, 1], orbitals[:, 2:end]
    U, sizes, W = svd([dot(s, matrix, p[:, k]) for matrix in positions, k in 1:n-1])
    # From B to Ne the sizes are 0.5 bohr or more. Between 1s and 2s they are 0.
    sizes[end] > max(0.8 * sizes[1], 0.1) || throw(ArgumentError("the first orbital must be the 2s orbital of the atom, and the others its 2p orbitals"))
    if n == 2
        frame, directions = U .* sign(U[argmax(abs.(U))]), [1.0; -1.0;;]
    elseif n == 3               # in the plane of the two p orbitals, the first hybrid along x, or along y if x is not in the plane
        first_axis = U * U' * (norm(U[1, :]) > 0.1 ? [1.0, 0, 0] : [0, 1.0, 0])
        first_axis /= norm(first_axis)
        second_axis = cross(cross(U[:, 1], U[:, 2]), first_axis)
        second_axis *= sign(second_axis[argmax(abs.(second_axis))])
        frame, directions = hcat(first_axis, second_axis), [cosd(120k) * (j == 1) + sind(120k) * (j == 2) for k in 0:2, j in 1:2]
    else
        frame, directions = Matrix(1.0I, 3, 3), [1.0 1 1; 1 -1 -1; -1 1 -1; -1 -1 1] ./ sqrt(3)
    end
    along = p * W * (U' * frame)            # the p orbitals along the axes of the frame
    return s * fill(1 / sqrt(n), 1, n) + sqrt((n - 1) / n) .* along * directions'
end

# Two electrons that move freely while the others stay in their orbitals. The amplitude x[i, j] says that the first electron is on function i
# and the second on j. H x = f₁x + x f₂ + P₁(V .* x)P₂, where f holds the field of the frozen electrons and P keeps the two out of their
# orbitals. For equal orbitals of both spins x stays symmetric (parity 1), and for two electrons of one spin it is antisymmetric (-1).
struct _Pair
    parity::Int
    frozen::NTuple{2,Matrix{Float64}}
    fields::NTuple{2,Matrix{Float64}}
    levels::NTuple{2,Vector{Float64}}
    states::NTuple{2,Matrix{Float64}}
    start::Matrix{Float64}
    start_energy::Float64
end

function _pair(h, V, orbitals, (s, a), (t, c))
    others(spin) = orbitals[spin][:, [k for k in axes(orbitals[spin], 2) if (spin, k) != (s, a) && (spin, k) != (t, c)]]
    remaining = (others(1), others(2))
    field = V * vec(sum(abs2, remaining[1]; dims = 2) + sum(abs2, remaining[2]; dims = 2))
    function leg(spin)
        C = remaining[spin]
        f = h + Diagonal(field) - V .* (C * C')
        f -= C * (C' * f)
        f -= (f * C) * C'
        f += 1.0e3 .* (C * C')                      # far above everything that the pair needs
        states = eigen!(Symmetric((f + f') / 2))
        return (f + f') / 2, states.values, states.vectors
    end
    one = leg(s)
    same_orbitals = s != t && a == c && size(orbitals[1]) == size(orbitals[2]) && orbitals[1] ≈ orbitals[2]
    two = s == t || same_orbitals ? one : leg(t)
    p, q = orbitals[s][:, a], orbitals[t][:, c]
    start = s == t ? (p * q' - q * p') / sqrt(2) : p * q'
    pair = _Pair(s == t ? -1 : same_orbitals ? 1 : 0, (remaining[s], remaining[t]), (one[1], two[1]), (one[2], two[2]), (one[3], two[3]), start, 0.0)
    energy = dot(start, _apply(pair, V, start))
    return _Pair(pair.parity, pair.frozen, pair.fields, pair.levels, pair.states, start, energy)
end

function _project(pair, x)
    A, B = pair.frozen
    x = x - A * (A' * x)
    return x - (x * B) * B'
end

_keep_parity(pair, x) = pair.parity == 0 ? x : (x + pair.parity * x') / 2

function _apply(pair, V, x)
    y = pair.fields[1] * x
    y = pair.parity == 0 ? y + x * pair.fields[2] : y + pair.parity * y'
    return y + _project(pair, V .* x)
end

# The lowest state that the pair reaches from `start`, with Davidson's method. It needs no approximation beyond the given functions.
function _solve(pair, V; start = pair.start, tol, maxiter)
    x = _keep_parity(pair, _project(pair, start))
    x /= norm(x)
    space, images = [x], [_apply(pair, V, x)]
    residual, mix = Inf, [1.0]
    for _ in 1:maxiter
        small = [dot(p, q) for p in space, q in images]
        values, vectors = eigen(Symmetric((small + small') / 2))
        before = [mix; zeros(length(space) - length(mix))]
        energy, mix = values[1], vectors[:, 1]
        x, image = sum(mix .* space), sum(mix .* images)
        r = image - energy * x
        residual = norm(r)
        residual < tol && return (; energy, amplitude = x)
        gaps = pair.levels[1] .+ pair.levels[2]' .- energy
        gaps = ifelse.(abs.(gaps) .< 0.02, 0.02, gaps)
        U, W = pair.states
        divided = U * ((U' * r * W) ./ gaps) * W'
        if length(space) == 16
            # Go on with the three lowest states, because the next ones can be close, and with the state of the step before, as the method of conjugate
            # gradients does. Without that one a loosely bound pair such as H⁻ can need many more steps.
            kept = Matrix(qr([vectors[:, 1:3] before]).Q)
            space, images = [[sum(column .* set) for column in eachcol(kept)] for set in (space, images)]
            mix = kept' * mix
        end
        # The first step also takes the residual itself. For a special start the division by the gaps can keep two parts of the start in the same ratio, and then
        # a lower state that holds them in another one would stay hidden. Later the residual is used if its division by the gaps gives nothing new.
        known = length(space)
        for next in (divided, r)
            1 < known < length(space) && break
            size_before = norm(next)
            for _ in 1:2                            # twice, because a small rest holds more of the rounding
                next = _keep_parity(pair, _project(pair, next))
                for p in space
                    next -= dot(p, next) * p
                end
            end
            norm(next) > 1.0e-10 * size_before || continue
            next /= norm(next)
            push!(space, next)
            push!(images, _apply(pair, V, next))
        end
    end
    throw(ErrorException("a pair of electrons is not converged after $maxiter steps: the residual is $residual, and tol = $tol"))
end

_double_occupancy(pair, x) = pair.parity == -1 ? zeros(size(x, 1)) : abs2.(diag(x))

"""
    PairEnergies

The result of [`pair_energies`](@ref), in hartree:

- `opposite[a, c]`: the pair of the a-th orbital with spin up and the c-th with spin down;
- `up[a, c]` and `down[a, c]` with a < c: the pairs with parallel spins. The other entries are 0.
"""
struct PairEnergies
    opposite::Matrix{Float64}
    up::Matrix{Float64}
    down::Matrix{Float64}
end

Base.show(io::IO, p::PairEnergies) = print(io, "PairEnergies(opposite spins ", sum(p.opposite), " Ha, parallel spins ",
    sum(p.up) + sum(p.down), " Ha)")

function _check_symmetric(name, A)
    eltype(A) <: Real && all(isfinite, A) || throw(ArgumentError("$name must hold finite real numbers"))
    issymmetric(A) || eltype(A) <: AbstractFloat && maximum(abs, A - A') <= 1.0e-10 * maximum(abs, A) || throw(ArgumentError("$name must be symmetric"))
end

# How far the Fock matrices lead out of the occupied orbitals, beyond a rotation among them. In a pair energy that counts as a gain that belongs to Hartree-Fock.
function _outside_hartree_fock((F_up, F_down), up, down)
    beyond(X, C) = X - C * (C' * X)
    free = max(norm(beyond(F_up * up, up)), norm(beyond(F_down * down, down)))
    few, F_few, many, F_many = size(up, 2) < size(down, 2) ? (up, F_up, down, F_down) : (down, F_down, up, F_up)
    norm(beyond(few, many)) < 1.0e-6 || return free
    # Restricted open shells: both spins share the closed orbitals, so only the mean of the two matrices has to vanish between those and the empty ones.
    open_shell = beyond(many, few)
    shared = max(norm(beyond((F_few + F_many) * few, many)) / 2, norm(beyond(F_many * open_shell, many)), norm(open_shell' * F_few * few))
    return min(free, shared)
end

function _check_pair_input(h, V, up, down)
    n = size(h, 1)
    size(h) == (n, n) == size(V) || throw(DimensionMismatch("h is $(size(h)) and V is $(size(V))"))
    _check_symmetric("h", h)
    _check_symmetric("V", V)
    for C in (up, down)
        eltype(C) <: Real || throw(ArgumentError("the orbitals must be real"))
        size(C, 1) == n || throw(DimensionMismatch("the orbitals have $(size(C, 1)) coefficients, but there are $n functions"))
        norm(C' * C - I) < 1.0e-6 || throw(ArgumentError("the orbitals of one spin must be orthonormal"))
    end
    # Orbitals from a file can be rounded. The closest orthonormal ones differ from them by no more than that.
    orbitals = map(C -> isempty(C) ? Matrix{Float64}(C) : (parts = svd(Matrix{Float64}(C)); parts.U * parts.Vt), (up, down))
    outside = _outside_hartree_fock(_spin_fock(h, V, orbitals...), orbitals...)
    outside < 0.01 || @warn "The orbitals are not the Hartree–Fock orbitals of h and V: the Fock matrices lead out of them by $(round(outside; sigdigits = 3)) Ha. " *
        "So the pair energies also hold what is missing in Hartree–Fock. Are h, V and both sets of orbitals in the same basis and order?"
    return orbitals
end

"""
    pair_energies(h, V, up, down; corrected = V, tol = 1e-8, maxiter = 200)

The energy that each pair of electrons gains when the two may move freely in all functions of the basis while the others stay in their orbitals
(independent electron pairs, IEPA). h and V are real matrices in hartree. `up` and `down` hold the occupied Hartree–Fock orbitals of the two spins, one in each column. They may be localized, but all of them
must belong to the functions of h and V, in the same order. If they are not a restricted or unrestricted solution of Hartree–Fock for h and V to within 0.01 hartree there is a warning.
The result is a [`PairEnergies`](@ref).

The search starts with the two electrons in their Hartree–Fock orbitals and goes to the lowest state that it reaches from there. It does not look for a lower state that has
nothing in common with this one, such as a state of another symmetry.

`corrected` is the V of an [`onsite_pair_correction`](@ref), or another symmetric matrix for the same purpose. It acts between the two electrons of the pair only. The field of the others
and the energy from which the gain is counted keep V.

`tol` is the residual in hartree at which the search for a state stops. The energy is then closer than that to an exact one, usually by far. This does not prove that the state is
the lowest. It can be a higher one, above all if two states are close together, if the Hartree–Fock orbitals have little in common with the lowest state, or if the correction is so
strong that it changes the whole state. A smaller `tol` is a first check.
"""
function pair_energies(h, V, up, down; corrected = V, tol::Real = 1.0e-8, maxiter::Integer = 200)
    orbitals = _check_pair_input(h, V, up, down)
    size(corrected) == size(V) || throw(DimensionMismatch("corrected is $(size(corrected)) and V is $(size(V))"))
    _check_symmetric("corrected", corrected)
    energy(one, two) = (pair = _pair(h, V, orbitals, one, two); _solve(pair, corrected; tol, maxiter).energy - pair.start_energy)
    nup, ndn = size(up, 2), size(down, 2)
    mirror = nup == ndn && orbitals[1] ≈ orbitals[2]
    opposite, parallel = zeros(nup, ndn), (zeros(nup, nup), zeros(ndn, ndn))
    for a in 1:nup, c in 1:ndn
        opposite[a, c] = mirror && c < a ? opposite[c, a] : energy((1, a), (2, c))
    end
    for spin in 1:2, c in axes(parallel[spin], 1), a in 1:(c - 1)
        parallel[spin][a, c] = mirror && spin == 2 ? parallel[1][a, c] : energy((spin, a), (spin, c))
    end
    return PairEnergies(opposite, parallel...)
end

"""
    missing_pair_energy(reference, energies)

What the pairs of `energies` still lack in all, compared with those of `reference`: the constant C that is added to the total energy. Both are
[`PairEnergies`](@ref) with the orbitals in the same order. For an atom `reference` can also be the result of [`atomic_pair_energies`](@ref).
"""
missing_pair_energy(reference::PairEnergies, energies::PairEnergies) =
    sum(sum(getfield(reference, name) - getfield(energies, name)) for name in fieldnames(PairEnergies))
function missing_pair_energy(atom::NamedTuple, energies::PairEnergies)
    counted(opposite) = sum(pair.count for pair in atom.pairs if (pair.spins == :opposite) == opposite; init = 0)
    nup, ndn = size(energies.opposite)
    theirs, ours = (counted(true), counted(false)), (nup * ndn, nup * (nup - 1) ÷ 2 + ndn * (ndn - 1) ÷ 2)
    theirs == ours || throw(DimensionMismatch("the atom has $(theirs[1]) pairs with opposite and $(theirs[2]) with parallel spins, " *
        "but `energies` has $(ours[1]) and $(ours[2])"))
    return atom.opposite + atom.parallel - sum(sum, (energies.opposite, energies.up, energies.down))
end

_others(group) = get(group, :others, (up = Int[], down = Int[]))

"""
    fit_onsite_pair_correction(h, V, up, down, weights; groups, references, gausslets, sites = nothing,
                               start = ones(length(groups)), tol = 1e-8)

The strengths λ for which chosen pairs have given energies.

- h, V and the occupied orbitals `up` and `down` are those of [`pair_energies`](@ref), and `weights` and `gausslets` those of
  [`onsite_shift`](@ref).
- `groups` lists the groups of electrons, for example `[(up = [1], down = [1]), (up = [2], down = [2])]` for a core and a bond. The numbers are columns
  of `up` and `down`, and each orbital belongs to one group. Groups that the symmetry makes equal get one λ: put them together in a list, such as the two cores
  of Be₂. An electron without a partner of the other spin takes the λ of another group: `(up = [1], down = [1], others = (up = [2], down = Int[]))` for the
  lithium atom, whose 2s electron takes the λ of the core. The pairs of the `others` are not counted.
- `references` holds for each group the sum of the energies, in hartree, that its pairs with opposite spins should have. For equal groups it is the sum over all of them.
  They are negative, and they belong to certain orbitals. For those of [`atomic_pair_energies`](@ref) from B to Ne the valence orbitals must be the hybrids of
  [`atomic_hybrids`](@ref). With other orbitals the strengths come out wrong, and nothing warns.
- `sites` is explained at [`group_fractions`](@ref).
- `tol` is the largest error of a sum in hartree at which the fit stops. A last check from the Hartree–Fock orbitals allows the same error once more for each pair.

The result has the fields `lambdas`, `correction` (an [`OnsitePairCorrection`](@ref)), and `kept`: how much of the uncorrected pair the corrected one still holds
(the squared overlap of the two states), the smallest value over all fitted pairs. If it is below 0.9 the correction is too strong for this basis, and the call stops. A negative λ means that a group already has too
low an energy without the correction. That is a sign of wrong references or groups, so there is a warning. There is another one if other strengths would give nearly the same energies, for example because two groups have the same share on all gausslets.
"""
function fit_onsite_pair_correction(h, V, up, down, weights; groups, references, gausslets, sites = nothing,
        start = ones(length(groups)), tol::Real = 1.0e-8, maxiter::Integer = 20)
    orbitals = _check_pair_input(h, V, up, down)
    sets = [group isa AbstractVector ? collect(group) : [group] for group in groups]
    length(sets) == length(references) == length(start) ||
        throw(DimensionMismatch("groups, references and start need one entry for each λ"))
    all(<(0), references) || throw(ArgumentError("the references are $references, but pair energies are negative"))
    for (spin, name) in ((1, :up), (2, :down))
        used = [k for set in sets for group in set for part in (group, _others(group)) for k in getfield(part, name)]
        sort(used) == collect(axes(orbitals[spin], 2)) ||
            throw(ArgumentError("the groups name the orbitals $used of spin $name, but each of the $(size(orbitals[spin], 2)) must stand in one group"))
    end
    all(set -> any(group -> !isempty(group.up) && !isempty(group.down), set), sets) || throw(ArgumentError(
        "a group has no pair with opposite spins, so its λ cannot be found. Name its electrons as `others` of another group"))

    b = onsite_shift(V, weights; gausslets)
    occupation(set) = sum(sum(abs2, orbitals[spin][:, getfield(part, name)]; dims = 2)
        for group in set for part in (group, _others(group)) for (spin, name) in ((1, :up), (2, :down)))
    fractions = group_fractions(reduce(hcat, vec.(occupation.(sets))); sites)
    problems = [[_pair(h, V, orbitals, (1, a), (2, c)) for group in set for a in group.up for c in group.down] for set in sets]
    accuracy = clamp(tol, 1.0e-9, 1.0e-6)           # the residual: an energy is never farther than that from an exact one, and rounding limits it
    solve(pair, corrected, x) = _solve(pair, corrected; start = x, tol = accuracy, maxiter = 200)
    plain = [[solve(pair, V, pair.start).amplitude for pair in set] for set in problems]
    amplitudes = deepcopy(plain)

    lambdas = Vector{Float64}(start)
    for _ in 1:maxiter
        correction = onsite_pair_correction(V, (fractions * lambdas) .* b)
        moving = b .* fractions
        moving[correction.set_to_zero, :] .= 0
        sums, slopes = zeros(length(sets)), zeros(length(sets), length(sets))
        for (a, set) in pairs(problems), (k, pair) in pairs(set)
            result = solve(pair, correction.interaction, amplitudes[a][k])
            amplitudes[a][k] = result.amplitude
            sums[a] += result.energy - pair.start_energy
            slopes[a, :] += moving' * _double_occupancy(pair, result.amplitude)
        end
        errors = sums - references
        if maximum(abs, errors) < tol
            # Each step began with the state of the last one. Another state can be lower by now, so the pairs start once more from their Hartree-Fock orbitals.
            fresh = [[solve(pair, correction.interaction, pair.start) for pair in set] for set in problems]
            again = [sum(result.energy - pair.start_energy for (result, pair) in zip(results, set)) for (results, set) in zip(fresh, problems)]
            all(abs.(again - references) .<= tol .+ accuracy .* length.(problems)) || throw(ErrorException("with λ = $lambdas the pairs reach the references " *
                "$references Ha, but not if they start from their Hartree–Fock orbitals: then the sums are $again Ha. Perhaps a pair has a second state close by. " *
                "The correction is too strong for this basis, or a reference energy is wrong"))
            kept = minimum(dot(x, result.amplitude)^2 for (one, two) in zip(plain, fresh) for (x, result) in zip(one, two))
            kept > 0.9 || throw(ErrorException("with λ = $lambdas a corrected pair holds only $kept of the uncorrected one. " *
                "The correction is too strong for this basis, or a reference energy is wrong"))
            cond(slopes) < 1.0e8 || @warn "The strengths λ = $lambdas may be poorly determined: other values give nearly the same " *
                "pair energies. Groups that have the same share on every gausslet belong together in one list"
            all(>=(0), lambdas) || @warn "A strength of the pair correction is negative: λ = $lambdas. Do the references belong to the groups, and in the right order?"
            return (; lambdas, correction, kept)
        end
        iszero(det(slopes)) && break          # with a start far too large every V_ii is 0, and λ changes nothing
        lambdas -= slopes \ errors
        all(isfinite, lambdas) || break
    end
    throw(ErrorException("the fit of λ did not come within $tol Ha of the reference energies. The last values were $lambdas. " *
        "Are the references in hartree, and do they belong to these orbitals?"))
end

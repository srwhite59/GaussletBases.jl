# Atoms from lithium to neon in the bases of *Electron correlation beyond CCSD(T)* and of *On-site pair corrections*. Radial gausslets times aligned angular
# gausslets of moderate spacing miss a part of the occupied orbitals with the norm 1e-3. So the basis also gets these few orbitals from a finer
# Hartree-Fock calculation. What the radial gausslets already describe is taken out of them first.

"""
    AtomicHartreeFock

The result of [`atomic_hartree_fock`](@ref):

- `charge`: the charge Z of the nucleus, and `energy`: the Hartree–Fock energy in hartree;
- `up` and `down`: the occupied orbitals of the two spins, in columns. All radial functions of the first harmonic come first, then those of the next;
- `up_energies` and `down_energies`: the energies of the orbitals;
- `radial` and `channels`: the radial functions, and the harmonics (l, m), which are those of [`real_spherical_harmonic`](@ref).
"""
struct AtomicHartreeFock
    charge::Float64
    energy::Float64
    up::Matrix{Float64}
    down::Matrix{Float64}
    up_energies::Vector{Float64}
    down_energies::Vector{Float64}
    radial::RadialBasis
    channels::Vector{YlmChannel}
end

Base.show(io::IO, hf::AtomicHartreeFock) = print(io, "AtomicHartreeFock(Z = ", hf.charge, ", ", size(hf.up, 2), " + ", size(hf.down, 2),
    " electrons, energy ", hf.energy, " Ha)")

_partly_filled_p(n) = 2 < n < 5       # the number of electrons of one spin

"""
    atomic_hartree_fock(Z; nup, ndn, lmax = 5, radial = a fine basis)

The unrestricted Hartree–Fock state of an atom or ion up to neon, with `nup` electrons of one spin and `ndn` of the other, not more than `nup`, in a fine basis of radial
gausslets times spherical harmonics. The result is an [`AtomicHartreeFock`](@ref). [`atomic_gausslet_system`](@ref) starts from it.

With the usual `radial` (`s = 0.15` and the spacing 0.075/Z at the nucleus) the energies of neutral atoms and positive ions agree with the Hartree–Fock limits to a few
1e-9 Ha. It ends at 30 bohr, which can be too early for a negative ion: Li⁻ comes out 6.5e-6 Ha too high, and right with `rmax = 80`. He⁻ and Be⁻ are not bound in Hartree–Fock.
Then the box alone holds the last electron, its energy is positive, and the call warns. If a p shell is
partly filled, as in B, C, O and F, the state is round about the z axis: a single p electron of a spin is in `p_z`, and two are in `p_x` and `p_y`. The
orbitals then have parts with higher l, up to `lmax`, and the call takes half a minute. For all other atoms the s and p functions are enough, `lmax` does not matter,
and it takes seconds.

```julia
beryllium = atomic_hartree_fock(4; nup = 2, ndn = 2)
beryllium.energy                                    # -14.573023168 Ha
```
"""
function atomic_hartree_fock(Z::Real; nup::Integer, ndn::Integer, lmax::Integer = 5,
        radial::RadialBasis = build_paper_parity_radial_basis(; rmax = 30.0, mapping = AsinhMapping(c = 0.075 / Z, s = 0.15)))
    1 <= nup <= 5 && 0 <= ndn <= nup || throw(ArgumentError("only the shells 1s, 2s and 2p can be filled, with 1 to 5 electrons up and not more down"))
    _partly_filled_p(nup) && _partly_filled_p(ndn) && throw(ArgumentError("the p shell may be partly filled for one spin only, as in the ground states of B, C, O and F"))
    open_shell = _partly_filled_p(nup) || _partly_filled_p(ndn)
    open_shell && lmax < 3 && throw(ArgumentError("an atom with a partly filled p shell needs lmax = 3 or more"))
    grid, n = radial_quadrature(radial), length(radial)
    solve(channels; start...) = begin
        operators = atomic_ida_operators(atomic_operators(radial, grid; Z, lmax = channels.lmax), channels)
        result = uhf_scf(operators; nalpha = Int(nup), nbeta = Int(ndn), start...)
        result.converged || throw(ErrorException("the Hartree-Fock calculation of the atom did not converge in $(result.iterations) steps"))
        result
    end
    channels = ylm_channels(max(nup, ndn) > 2 ? 1 : 0)
    result = solve(channels)
    if open_shell
        # Start again with the single p electron, or the hole, in m = 0. Then the atom is round about z, and no harmonics with |m| > 1 occur.
        spin = _partly_filled_p(nup) ? result.density_alpha : result.density_beta
        filling = [sum(spin[a * n + i, b * n + i] for i in 1:n) for a in 1:3, b in 1:3]
        values, axes = eigen(Symmetric(filling))
        order = values[2] < 0.5 ? [1, 3, 2] : [2, 1, 3]
        turn = kron(cat(1.0, axes[:, order]'; dims = (1, 2)), I(n))
        channels = YlmChannelSet(Int(lmax), [c for c in ylm_channels(Int(lmax)) if abs(c.m) <= 1])
        result = solve(channels; start = map((result.density_alpha, result.density_beta)) do density
            cat(turn * density * turn', zeros((length(channels) - 4) * n, (length(channels) - 4) * n); dims = (1, 2))
        end)
    end
    real_ones = _to_real_harmonics(channels.channel_data)
    orbitals = map(((result.fock_alpha, nup), (result.fock_beta, ndn))) do (fock, count)
        fock = kron(real_ones, I(n)) * fock * kron(real_ones, I(n))'
        sines = repeat([c.m < 0 for c in channels]; inner = n)
        norm(fock[sines, .!sines], Inf) < 1.0e-4 || throw(ErrorException("the Hartree-Fock orbitals of the atom are not real"))
        fock[sines .!= sines'] .= 0
        states = eigen(Symmetric(fock))
        states.vectors[:, 1:count], states.values[1:count]
    end
    nup == ndn && norm(result.density_alpha - result.density_beta) < 1.0e-6 && (orbitals = (orbitals[1], orbitals[1]))
    (up, up_energies), (down, down_energies) = orbitals
    highest = maximum([up_energies; down_energies])
    highest < 0 || @warn "An occupied orbital has the energy $(round(highest; digits = 6)) Ha, above 0. The atom does not bind this electron in Hartree-Fock, only the end of the basis holds it."
    return AtomicHartreeFock(Z, result.energy, up, down, up_energies, down_energies, radial, channels.channel_data)
end

# The solver counts with complex harmonics. For m > 0, Y_lm + (-1)^m Y_l,-m is √2 times the real harmonic with cos(mφ), and the difference is i√2 times the
# one with sin(mφ). A real orbital has only one of the two kinds, so the factor i does not matter.
_to_real_harmonics(channels) = [real.l != complex.l || abs(real.m) != abs(complex.m) ? 0.0 : real.m == 0 ? 1.0 :
    (complex.m > 0 ? 1 : sign(real.m) * (-1)^real.m) / sqrt(2) for real in channels, complex in channels]

# The radial part of an orbital such as "2p" as coefficients of the radial functions, with norm 1. An s orbital is the mean of the two spins, if both have it.
# A p orbital is that of spin up, because in B to F the other spin has fewer of them. Of an orbital with several l only the main one counts.
function _radial_part(hf::AtomicHartreeFock, name::AbstractString)
    known = Dict("1s" => (1, 0), "2s" => (2, 0), "2p" => (1, 1))
    haskey(known, name) || throw(ArgumentError("orbitals can hold \"1s\", \"2s\" and \"2p\", but not \"$name\""))
    number, l = known[name]
    up, down = map((hf.up, hf.down)) do C
        found = Vector{Float64}[]
        for orbital in eachcol(C)
            parts = eachcol(reshape(orbital, length(hf.radial), :))[[c.l == l for c in hf.channels]]
            sum(part -> sum(abs2, part), parts; init = 0.0) > 0.5 && push!(found, argmax(norm, parts))
        end
        length(found) >= number ? found[number] : nothing
    end
    isnothing(up) && throw(ArgumentError("the atom has no $name electron with spin up"))
    l == 0 && !isnothing(down) && (up = up + sign(dot(up, down)) * down)
    return up / norm(up), l
end

"""
    AtomicGaussletSystem

The result of [`atomic_gausslet_system`](@ref):

- `one_body` and `interaction`: the matrices h and V, without a correction, for orthonormal functions;
- `shells`: for each function the number of its radial function. [`group_fractions`](@ref) and [`fit_onsite_pair_correction`](@ref) take it as `sites`;
- `up` and `down`: the orbitals of the finer calculation in this basis, and `reference`: that calculation;
- `integrals` and `positions`: what [`integral_weights`](@ref) and [`centers`](@ref) return;
- `harmonics`: for each shell the integrals of its angular functions with the harmonics up to l = 2 (or `lmax` of the reference). A row belongs to each harmonic;
- `gausslets`: the number of gausslets. They come first, and after them the orbitals that were added.
"""
struct AtomicGaussletSystem
    one_body::Matrix{Float64}
    interaction::Matrix{Float64}
    integrals::Vector{Float64}
    positions::Matrix{Float64}
    shells::Vector{Int}
    gausslets::Int
    up::Matrix{Float64}
    down::Matrix{Float64}
    harmonics::Vector{Matrix{Float64}}
    reference::AtomicHartreeFock
end

Base.show(io::IO, s::AtomicGaussletSystem) = print(io, "AtomicGaussletSystem(Z = ", s.reference.charge, ", ", s.gausslets, " gausslets and ",
    length(s.shells) - s.gausslets, " functions from orbitals)")

one_body_hamiltonian(system::AtomicGaussletSystem) = copy(system.one_body)

"""
    integral_weights(system::AtomicGaussletSystem)

The integral `∫ φ_i d³r` of each gausslet, as [`onsite_shift`](@ref) needs it. It contains the factor r² of the volume: for the function `χ_a(r)/r · φ_α(Ω)` it is
`∫ χ_a r dr ∫ φ_α dΩ`. The functions from orbitals get 0, because they enter V with their density and not with their integral.
"""
integral_weights(system::AtomicGaussletSystem) = copy(system.integrals)

"""
    gausslet_range(system::AtomicGaussletSystem)

The numbers of the gausslets of an atom. The functions after them come from orbitals.
"""
gausslet_range(system::AtomicGaussletSystem) = 1:system.gausslets

"""
    centers(system::AtomicGaussletSystem)

The point (x, y, z) at which each gausslet of an atom sits, one row for each. The functions from orbitals sit at the nucleus. In V a gausslet acts like a charge at
this point, so `Diagonal.(eachcol(centers(system)))` are the position matrices that go with V. [`localize_orbitals`](@ref) takes them.
"""
centers(system::AtomicGaussletSystem) = copy(system.positions)

_usual_sphere(r) = r <= 0.06 ? "Ih_12" : r <= 0.18 ? "Ih_32" : r <= 3.5 ? "McLaren_72" : "Ih_32"
_usual_radial(Z) = build_paper_parity_radial_basis(; rmax = 15.0, mapping = AsinhMapping(c = 1.6 / Z, s = 0.5))

"""
    atomic_gausslet_system(reference; radial, spheres, orbitals)

h and V of an atom in radial gausslets times [aligned angular gausslets](@ref coiflet_angular_profile), together with a few orbitals of a finer Hartree–Fock
calculation. `reference` is that calculation, from [`atomic_hartree_fock`](@ref), and the result is an [`AtomicGaussletSystem`](@ref). Go on with
[`match_hartree_fock`](@ref) and the [pair correction](@ref fit_onsite_pair_correction).

- `radial` is the basis of radial gausslets. The usual one has `c = 1.6/Z` and `s = 0.5` in [`AsinhMapping`](@ref) and ends at 15 bohr: 16 functions for Li and Be, 17 for B,
  C and N, and 18 for O, F and Ne.
- `spheres` holds a name of [`cubature_sphere_point_set_names`](@ref) for each radial function, or one name for all of them. The usual choice is 12 points for
  centers up to 0.06 bohr, 32 up to 0.18, 72 up to 3.5, and 32 beyond (`"Ih_12"`, `"Ih_32"`, `"McLaren_72"`). The papers call this basis 12/32/72.
- `orbitals` names the orbitals to add, among `"1s"`, `"2s"` and `"2p"`. The usual choice is all that are occupied, and `String[]` adds none.

An added orbital keeps its angular part, so a p orbital adds three functions. Of its radial part only what is orthogonal to the radial gausslets and to the other added
ones is used. All elements of h are exact integrals. In V an added function R(r)/r `Y_lm` stands for its density, `R² Y_lm²`, just as a gausslet stands for a point. Products of two
different functions are left out, as always in V.

```julia
beryllium = atomic_hartree_fock(4; nup = 2, ndn = 2)
system = atomic_gausslet_system(beryllium)                      # 834 functions
small = atomic_gausslet_system(beryllium; spheres = "Ih_12")    # 194 functions
```
"""
function atomic_gausslet_system(reference::AtomicHartreeFock; radial::RadialBasis = _usual_radial(reference.charge),
        spheres = _usual_sphere.(centers(radial)), orbitals = ["1s", "2s", "2p"][1:min(size(reference.up, 2), 3)])
    grid = radial_quadrature(radial)
    r, w = quadrature_points(grid), quadrature_weights(grid)
    names = spheres isa AbstractVector ? spheres : fill(spheres, length(radial))
    angular = build_atomic_shell_local_angular_assembly(centers(radial), coiflet_angular_profile.(names))
    gausslets = build_atomic_injected_angular_one_body_benchmark(atomic_operators(radial, grid; Z = reference.charge, lmax = 1), angular)
    chi, dchi = evaluate_basis(radial, r), evaluate_basis(radial, r; derivative = 1)
    fine, dfine = evaluate_basis(reference.radial, r), evaluate_basis(reference.radial, r; derivative = 1)

    # The radial parts R of the orbitals, and the l of each.
    R, dR, ls = zeros(length(r), 0), zeros(length(r), 0), Int[]
    for l in 0:1
        parts = [part for (part, own) in _radial_part.(Ref(reference), orbitals) if own == l]
        isempty(parts) && continue
        u, du = fine * reduce(hcat, parts), dfine * reduce(hcat, parts)
        for _ in 1:2                                    # the second time removes the rounding errors of the first
            inside = chi' * (w .* u)
            u, du = u - chi * inside, du - dchi * inside
        end
        left = Symmetric(u' * (w .* u))
        eigmin(left) > 1.0e-12 || throw(ArgumentError("the radial gausslets and the other orbitals already hold one of the orbitals with l = $l. Name fewer `orbitals`"))
        root = inv(sqrt(left))
        R, dR = [R u * root], [dR du * root]
        append!(ls, fill(l, length(parts)))
    end

    # From here on each orbital counts as one more shell. `harmonics` holds the integrals ∫ Y_lm φ dΩ of the angular functions of each shell.
    nshells, all_channels = length(radial), ylm_channels(max(2, maximum(c.l for c in reference.channels)))
    harmonics = [[reduce(vcat, [angular_moments(shell, l) for l in 0:all_channels.lmax]) for shell in angular.shells];
        [Float64[c == YlmChannel(l, m) for c in all_channels, m in (-l):l] for l in ls]]
    sizes = size.(harmonics, 2)
    ranges = [(stop - size + 1):stop for (stop, size) in zip(cumsum(sizes), sizes)]
    count, inner = sum(sizes), sum(sizes[1:nshells])

    # h. The harmonics are eigenfunctions of the angular part of the kinetic energy.
    h = zeros(count, count)
    h[1:inner, 1:inner] = gausslets.hamiltonian
    for (i, l) in enumerate(ls)
        field = l * (l + 1) ./ (2 .* r .^ 2) .- reference.charge ./ r
        row = vec((w .* dR[:, i])' * [dchi dR]) / 2 + vec((w .* field .* R[:, i])' * [chi R])
        for (b, range) in enumerate(ranges)
            block = row[b] .* (harmonics[nshells + i]' * harmonics[b])
            h[ranges[nshells + i], range], h[range, ranges[nshells + i]] = block, block'
        end
    end

    # V. The points of the sphere integrate Y_lm² Y_LM exactly for l up to 1.
    samples = _RadialMultipoleSamples(r, w, [chi R .^ 2], grid.panel_rule)
    sphere = cubature_sphere_point_set("Ih_32")
    values(l) = reduce(hcat, [real_spherical_harmonic(l, m, sphere.point_set.coordinates) for m in (-l):l])
    moments(shell, L) = shell <= nshells ? _scaled_shell_moment_block(angular.shell_interaction_moment_blocks[shell], L) :
        L <= 2ls[shell - nshells] ? values(L)' * (sphere.cubature_weights .* values(ls[shell - nshells]) .^ 2) : nothing
    V = _sum_over_multipoles(L -> _radial_multipole_from_samples(samples, L, IntegralDiagonal()), moments, ranges,
        maximum(maximum(keys(blocks)) for blocks in angular.shell_interaction_moment_blocks))

    used = [c.l^2 + c.l + 1 + c.m for c in reference.channels]
    project(C) = reduce(hcat, [begin
        overlaps = [chi R]' * (w .* (fine * reshape(orbital, :, length(used))))
        reduce(vcat, [Y[used, :]' * overlaps[a, :] for (a, Y) in enumerate(harmonics)])
    end for orbital in eachcol(C)]; init = zeros(count, 0))
    integrals = [(chi' * (w .* r))[a] .* sqrt(4pi) .* harmonics[a][1, :] for a in 1:nshells]
    # Y_1m is √3 Y_00 times -y/r, z/r and -x/r for m = -1, 0 and 1.
    positions = [centers(radial)[a] .* harmonics[a][[4, 2, 3], :]' .* [-1 -1 1] ./ (sqrt(3) .* harmonics[a][1, :]) for a in 1:nshells]
    return AtomicGaussletSystem(_symmetric(h), V, [reduce(vcat, integrals); zeros(count - inner)], [reduce(vcat, positions); zeros(count - inner, 3)],
        reduce(vcat, fill.(eachindex(sizes), sizes)), inner, project(reference.up), project(reference.down), harmonics, reference)
end

"""
    match_hartree_fock(system::AtomicGaussletSystem; energy = system.reference.energy)

The same for an atom from [`atomic_gausslet_system`](@ref): changes h so that the finer Hartree–Fock state is also the solution in this basis, with its energy.
If you know the Hartree–Fock limit better, give it as `energy`.

If the two spins have different orbitals, no X makes both exactly right. X is the mean of what each spin alone would need, and of that only the part that is the same
in all directions, for l up to 2. So it does not prefer a direction for a partly filled p shell. Then the orbitals in this basis differ a little from those of the finer
calculation, but the energy is still right.
"""
function match_hartree_fock(system::AtomicGaussletSystem; energy::Real = system.reference.energy)
    projected = ((system.up, system.reference.up_energies), (system.down, system.reference.down_energies))
    return _match_orbitals(system.one_body, system.interaction, 0.0, projected, energy, _spherical_change(system))
end

# With B the columns of the harmonics Y_lm of one l on a shell, the round part of the block between shells a and b is Σ_l tr(B_a' X B_b) / (2l + 1) B_a B_b'.
_spherical_change(system) = function (orbitals, residuals)
    parts = [_action_on(C, R) for (C, R) in zip(orbitals, residuals) if size(C, 2) > 0]
    mean, X = sum(parts) / length(parts), zeros(size(system.one_body))
    ranges = [searchsorted(system.shells, shell) for shell in eachindex(system.harmonics)]
    for (a, A) in zip(ranges, system.harmonics), (b, B) in zip(ranges, system.harmonics), l in 0:2
        left, right = A[(l^2 + 1):(l + 1)^2, :]', B[(l^2 + 1):(l + 1)^2, :]'
        X[a, b] += dot(left, mean[a, b] * right) / (2l + 1) .* (left * right')
    end
    return _symmetric(X)
end

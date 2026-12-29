# "HF-DMRG for long chains": the Hamiltonian of a hydrogen chain, and its energy per atom.
# The basis functions are psi_i = g_i(z) phi_i(x, y): a G10 gausslet of spacing 0.2 bohr times the transverse function of its plane.
# The library uses expansions of 1/r in Gaussians and bounds for distant terms. The first test computes H and V from the paper's
# equations, as plain sums over points. Two substitutions remove the singularities:
#  - 1/r at a nucleus: with u^2 = rho^2 + z^2, the element rho drho / r becomes du;
#  - the interaction is computed in Fourier space, where 1/r becomes 4 pi / k^2, with panels that shrink toward k = 0.

# Gauss-Legendre points and weights, 20 in each panel between two neighboring edges.
function _gauss_points(edges)
    x, U = eigen(SymTridiagonal(zeros(20), [k / sqrt(4k^2 - 1) for k in 1:19]))
    w = 2 .* U[1, :] .^ 2
    panels = zip(edges[1:end-1], edges[2:end])
    return [(a + b) / 2 + (b - a) / 2 * t for (a, b) in panels for t in x], [(b - a) / 2 * s for (a, b) in panels for s in w]
end

# The chain of the paper, its functions and nuclei, and the gausslet in the middle of the lattice.
function _paper_chain(atoms; R = 3.6, spacing = 0.2)
    chain = sliced_hydrogen_chain(atoms; R, spacing, phase = 0.0, left_padding = 2.0, alignment = :atom_centered,
        transverse_mode = :periodic_template, one_body_tolerance = 1.0e-8, interaction_tolerance = 1.0e-5)
    @test length(chain) == 18atoms + 3
    centers = spacing .* (-(9atoms + 1):(9atoms + 1))
    @test chain.longitudinal.centers ≈ centers
    return chain, centers, R .* (-(atoms - 1) / 2:(atoms - 1) / 2), build_basis(UniformBasisSpec(:G10; xmin = -2spacing, xmax = 2spacing, spacing))[3]
end

# The transverse functions. In the plane z the STO-6G 1s function of atom A is the sum over k of c_k exp(-a_k (z - z_A)^2) exp(-a_k rho^2).
# phi_i is the leading eigenfunction of the sum of |f_A><f_A| over a periodic row of atoms. In the span of the f_A it is an
# eigenvector of <f_A|f_B>. The columns of C hold the phi_i as sums of the six Gaussians.
const _STO6G_EXPONENTS = [35.52322122, 6.513143725, 1.822142904, 0.6259552659, 0.2430767471, 0.1001124280]

function _transverse_functions(centers, nucleus, R)
    a = _STO6G_EXPONENTS
    c = [0.00916359628, 0.04936149294, 0.16853830490, 0.37056279970, 0.41649152980, 0.13033408410] .* a .^ 0.75
    S = [pi / (p + q) for p in a, q in a]
    C = zeros(6, length(centers))
    for (i, z) in enumerate(centers)
        nearest = nucleus + R * round((z - nucleus) / R)
        atoms = [c[k] * exp(-a[k] * (z - nearest - n * R)^2) for k in 1:6, n in -6:6]
        phi = atoms * eigen(Symmetric(atoms' * S * atoms)).vectors[:, end]
        C[:, i] = phi ./ (sqrt(phi' * S * phi) * sign(sum(phi)))
    end
    return C, S
end

# V_ij = (2/pi) int dp cos(p (z_i - z_j)) (g(p)/w)^2 int s ds n_i(s) n_j(s) / (s^2 + p^2) for the functions at `centers`. Here g(p) is the
# Fourier transform of the gausslet and n_i(s) that of phi_i^2.
function _chain_interaction(centers, C, gausslet)
    a = _STO6G_EXPONENTS
    x, wx = _gauss_points(-4.0:0.1:4.0)
    g = value.(Ref(gausslet), x)
    w = sum(wx .* g)
    s, ws = _gauss_points([0.0; 2.0 .^ (-30:0.5:-1); 1.0:1.0:100.0])
    n = zeros(length(s), length(centers))
    for i in eachindex(centers), k in 1:6, l in 1:6
        n[:, i] .+= C[k, i] * C[l, i] * pi / (a[k] + a[l]) .* exp.(-s .^ 2 ./ (4 * (a[k] + a[l])))
    end
    p, wp = _gauss_points([0.0; 2.0 .^ (-30:-1); 1.0:0.5:60.0])
    V = zeros(length(centers), length(centers))
    for q in eachindex(p)
        gp = sum(wx .* g .* cos.(p[q] .* x)) / w
        abs(gp) < 1.0e-9 && continue
        across = n' * (ws .* s ./ (s .^ 2 .+ p[q]^2) .* n)
        V .+= (2 / pi) * wp[q] * gp^2 .* across .* cos.(p[q] .* (centers .- centers'))
    end
    return V
end

@testset "HF-DMRG chains: H and V of two atoms" begin
    chain, centers, nuclei, gausslet = _paper_chain(2)
    a = _STO6G_EXPONENTS
    C, S = _transverse_functions(centers, nuclei[1], 3.6)

    # H: kinetic energy along z and across, and the attraction to the nuclei. The nuclei are ends of panels in z.
    z, wz = _gauss_points(-12.0:0.1:12.0)
    G = [value(gausslet, t - s) for t in z, s in centers]
    dG = [derivative(gausslet, t - s) for t in z, s in centers]
    T = [2pi * p * q / (p + q)^2 for p in a, q in a]
    H = 0.5 .* (dG' * (wz .* dG)) .* (C' * S * C) .+ (G' * (wz .* G)) .* (C' * T * C)
    u, wu = _gauss_points([0.0; 2.0 .^ (-6:4)])
    for nucleus in nuclei, p in eachindex(z)
        d = z[p] - nucleus
        # u runs from |d| on: rho^2 = u^2 - d^2 with u = |d| + t.
        phi = exp.(-(u .^ 2 .+ 2abs(d) .* u) .* a') * C
        attraction = phi' * (2pi .* wu .* phi)
        H .-= wz[p] .* attraction .* (G[p, :] .* G[p, :]')
    end
    @test maximum(abs, H - Matrix(sliced_h1(chain))) < 1.0e-9
    @test maximum(abs, _chain_interaction(centers, C, gausslet) - Matrix(sliced_vee(chain))) < 1.0e-9
end

# From 20 bohr on the library takes 1/d + q2/d^3 + q4/d^5. The next term is below 1e-7 hartree. The paper does not mention this formula, but
# its Hamiltonians were made with it.
@testset "HF-DMRG chains: V over long distances" begin
    chain, centers, nuclei, gausslet = _paper_chain(8)
    some = [1, 10, 19, 25, 110, 116, 123, 131, 139, 147]
    distances = abs.(centers[some] .- centers[some]')
    C, _ = _transverse_functions(centers[some], nuclei[1], 3.6)
    difference = abs.(_chain_interaction(centers[some], C, gausslet) - Matrix(sliced_vee(chain))[some, some])
    @test count(distances .>= 20) >= 20
    @test maximum(difference[distances .< 20]) < 1.0e-9
    @test maximum(difference[distances .>= 20]) < 1.0e-7
end

# The paper gives -16347.012280 Ha for 34,000 atoms, evaluated with the interaction as it stands, without compression. Each atom added in
# the middle of a chain adds the same energy, so two short chains predict this value. Their ends still disturb the middle a little: 60 and
# 100 atoms give 0.011 mHa less than the paper, 40 and 60 atoms 0.045 mHa less, 100 and 200 atoms 0.005 mHa less.
@testset "HF-DMRG chains: energy of 34,000 atoms" begin
    energies = map((60, 100)) do atoms
        chain, z, nuclei, _ = _paper_chain(atoms)
        # The spins alternate from atom to atom.
        start(first) = Matrix(qr(exp.(-abs.(z .- nuclei[first:2:end]'))).Q)[:, 1:atoms÷2]
        unrestricted_hartree_fock(Matrix(sliced_h1(chain)), Matrix(sliced_vee(chain)), start(1), start(2)) + chain.nuclear_repulsion
    end
    per_atom = (energies[2] - energies[1]) / 40
    @test energies[2] + (34_000 - 100) * per_atom ≈ -16347.012280 atol = 2.0e-5 rtol = 0
end

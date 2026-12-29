# "Angular Gausslets": the diagnostics of its Appendix (locality and Coulomb integrals), the kinetic energies of Fig. KE32, and
# the Hartree-Fock energies of Ne.

# Real spherical harmonics Y_lm(n) for l = 0:lmax, one column for each (l, m) with m = -l:l, from the recursion for
# normalized Legendre functions. `directions` has one unit vector in each row.
function _harmonics(lmax, directions)
    x, y, z = eachcol(directions)
    Y = zeros(length(z), (lmax + 1)^2)
    column(l, m) = l * (l + 1) + m + 1
    c, s = ones(length(z)), zeros(length(z))               # sin(theta)^m cos(m phi), sin(theta)^m sin(m phi)
    top = 1 / sqrt(4pi)                                    # normalized P_mm / sin(theta)^m
    for m in 0:lmax
        older, P = zeros(length(z)), fill(top, length(z))
        for l in m:lmax
            if l > m
                a = sqrt((4l^2 - 1) / (l^2 - m^2))
                b = l == m + 1 ? 0.0 : sqrt(((l - 1)^2 - m^2) / (4 * (l - 1)^2 - 1))
                older, P = P, a .* (z .* P .- b .* older)
            end
            m == 0 ? (Y[:, column(l, 0)] = P) : (Y[:, column(l, m)] = sqrt(2) .* P .* c; Y[:, column(l, -m)] = sqrt(2) .* P .* s)
        end
        c, s = c .* x .- s .* y, s .* x .+ c .* y
        top *= sqrt((2m + 3) / (2m + 2))
    end
    return Y
end

# Points and weights on the unit sphere: Gauss-Legendre in cos(theta), equal steps in phi. Exact up to degree 2n - 1.
function _sphere_rule(n)
    z, U = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))
    phi = (0:2n-1) .* (pi / n)
    directions = reduce(vcat, [sqrt(1 - z[i]^2) * cos(f) sqrt(1 - z[i]^2) * sin(f) z[i]] for f in phi for i in 1:n)
    return directions, repeat(2 .* U[1, :] .^ 2 .* (pi / n), 2n)
end

@testset "Angular Gausslets: locality and Coulomb integrals" begin
    directions, weights = _sphere_rule(64)
    lmax = 40
    Y = _harmonics(lmax, directions)
    @test maximum(abs, Y' * (weights .* Y) - I) < 1.0e-11
    degree = [l for l in 0:lmax for _ in -l:l]

    # Table on locality: w_max/w_min, largest shift of the dipole (degrees), mean and standard deviation of c_1, eps_2, eps_3.
    # Table on Coulomb integrals: root mean square error of (mu nu|kappa lambda) for all harmonics with l <= L0, L0 = 1, 2, ...
    # Its largest single errors are not tested, because they change when the points are turned as a whole, and the library's sets of
    # 15 and 32 points are turned against those of the paper. For 15 and 32 points "Angular Gausslets Revisited" prints a third digit.
    published = (
        (15, 1, (1.293, 1.245, 1.0057, 0.0328, 3.90e-2, 1.06e-1), (1.80e-3,), 0.004),
        (32, 3, (1.012, 0.0, 0.99997, 0.00213, 2.18e-3, 3.66e-3), (5.98e-7, 2.60e-4, 6.69e-3), 0.004),
        (51, 4, (1.095, 0.845, 1.00003, 0.00207, 7.07e-3, 1.03e-2), (5.5e-5, 1.7e-4, 9.2e-4, 4.3e-3), 0.03))
    for (N, injected, locality, coulomb, digits) in published
        basis = build_shell_local_injected_angular_basis(N)
        @test basis.l_inject == injected
        F = evaluate_angular_basis(basis, directions)
        @test F' * (weights .* F) ≈ I atol = 1.0e-10
        moments = F' * (weights .* Y)                      # integral of function a times Y_lm
        w = moments[:, 1] .* sqrt(4pi)                     # integral of function a

        points = basis.point_set.coordinates
        dipole = F' * (weights .* directions)
        c1 = [dot(points[a, :], dipole[a, :]) / w[a] for a in 1:N]     # the table has this component, not the length of the dipole
        shift = [acosd(clamp(dot(points[a, :], dipole[a, :]) / (sign(w[a]) * norm(dipole[a, :])), -1, 1)) for a in 1:N]
        deviation = moments ./ w - _harmonics(lmax, points)
        rms(l) = maximum(norm(deviation[a, degree .== l]) / sqrt(2l + 1) for a in 1:N)
        found = (maximum(abs, w) / minimum(abs, w), maximum(shift), sum(c1) / N, norm(c1 .- sum(c1) / N) / sqrt(N - 1), rms(2), rms(3))
        @test found[1] ≈ locality[1] atol = 6.0e-4
        @test found[2] ≈ locality[2] atol = 6.0e-4
        @test found[3] ≈ locality[3] atol = 6.0e-5
        @test found[4] ≈ locality[4] atol = 6.0e-5
        @test found[5] ≈ locality[5] rtol = 3.0e-3
        @test found[6] ≈ locality[6] rtol = 5.0e-3

        # V_ab on the unit sphere is the double integral of phi_a phi_b / |n - n'|, divided by w_a w_b.
        kernel = [4pi / (2l + 1) for l in degree]
        V = (moments .* kernel') * moments' ./ (w * w')
        for (L0, published_error) in enumerate(coulomb)
            n0 = (L0 + 1)^2
            low = Y[:, 1:n0]
            products = [low[p, i] * low[p, j] for p in axes(low, 1), i in 1:n0, j in 1:n0]
            products = reshape(products, :, n0^2)
            gaunt = products' * (weights .* Y[:, 1:(2L0 + 1)^2])
            exact = (gaunt .* kernel[1:(2L0 + 1)^2]') * gaunt'
            pairs = reshape([moments[a, i] * moments[a, j] for a in 1:N, i in 1:n0, j in 1:n0], N, :)
            difference = pairs' * V * pairs - exact
            @test norm(difference) / n0^2 ≈ published_error rtol = digits
        end
    end
end

@testset "Angular Gausslets: kinetic energies with 32 points" begin
    basis = build_shell_local_injected_angular_basis(32)
    exact = [l * (l + 1) / 2 for l in 0:3 for _ in -l:l]
    @test eigvals(Symmetric(basis.final_kinetic))[1:16] ≈ exact atol = 1.0e-10
end

@testset "Angular Gausslets: Hartree-Fock energies of Ne" begin
    # 46 radial functions (s = 0.2, c = s/(2Z), 30 bohr) with N angular functions on every shell. The energies are from a separate program
    # with radial and angular integrals and a solver of its own. The values behind the paper's figure, -128.5137765, -128.5355978 and
    # -128.5471009, are 1.4 to 2 microhartree higher, which the figure does not show: the paper's program took the radial integrals as sums
    # over a grid, and stopped the Hartree-Fock iteration a little above the minimum.
    Z, s = 10, 0.2
    radial = build_basis(radial_boundary_prototype(:paper_parity_g10_k6_x2);
        mapping = AsinhMapping(c = s / (2Z), s = s), rmax = 30.0, rmax_count_policy = :legacy_strict_trim)
    @test length(radial) == 46
    operators = atomic_operators(radial, radial_quadrature(radial); Z, lmax = 6)
    for (N, energy) in ((10, -128.513777934857), (15, -128.535599418185), (32, -128.547102675167))
        atom = build_atomic_injected_angular_hfdmrg_payload(operators; shell_orders = fill(N, 46), nelec = 10, nup = 5, ndn = 5)
        result = closed_shell_hartree_fock(Matrix(atom.hamiltonian), Matrix(atom.interaction), 5)
        @test result.energy ≈ energy atol = 2.0e-9 rtol = 0
    end
end

# Numerical lessons

This page gives the reasons for rules 17 to 25, 31 and 32 of `AGENTS.md`, and other lessons that
cost wrong numbers or lost time in 2026. "As of December 2026" marks a place where the code still
breaks the rule. Change the entry together with the code. "Reported" marks a number from 2026 that
nobody has confirmed since. All times were measured once.

- *w* is the integral of a basis function over all space. ``V_{ij}`` is the two-index interaction,
  after the division by ``w_i w_j``.
- The *parent grid* is the full product of the one-dimensional distorted gausslets in x, y and z.
- A *block* is the set of final functions made from the parent functions of one region: the core, a
  shell or a slab. A *slab* is a thin flat region between two atoms or at the end of a box.
- *d* is the grid spacing at a nucleus, and ``n_s`` the number of functions along the edge of a
  shell. Projected q-shells (PQS) have ``q = n_s``, White–Lindsey shells (WL) ``q = n_s - 2``.
- A *matched Gaussian* stands for a residual Gaussian in the interaction. The squares of the two have
  the same center and the same width along each axis.

## Radial and angular bases

- **Integrate the radial Coulomb kernel panel by panel.** The integrand has a kink at ``r = r'``. A
  sum over grid points ignores it, and the error falls only as 1/n² with the number of points.
  `radial_quadrature` makes Gauss–Legendre panels, and `_radial_panel_kernel_matrix` integrates up
  to the kink. Version 0.2.1 summed over points. Its Hartree–Fock energies are too high by up to
  8 µHa in a fine basis, and by more in a small one.
- **A uniform grid does not suit functions on the half line.** For functions that vanish smoothly at both
  ends its error falls exponentially. Functions that start at ``r = 0`` make it fall only by four for
  each halving of the spacing. `_panel_grid` ends a panel at 0 and follows the local width.
- **Let the library make the radial grid.** As of December 2026 your own grid has no panels and gets
  the old sum. One interaction element was 2 percent too large at L = 0 and 120 percent at L = 6,
  but Hartree–Fock energies moved by only 0.1 to 7 µHa. A good energy does not prove a good grid.
- **Do not form ``r^L`` and ``r^{-L-1}`` over the whole grid.** They leave the range of double
  precision. In older code their product became zero from about L = 17 on, without a message.
  `_integral_diagonal_kernel_matrix` uses ratios of neighboring points.
- **Combine the Gaussians into radial functions before you integrate 1/r².** A radial function
  vanishes at r = 0, but a single Gaussian does not. Its integral diverges, and the cancellation
  costs 10⁻⁵ of the value, or more with points nearer the origin. See `centrifugal_matrix`.
- **Carry the sum over L to the end.** Products of angular gausslets contain all L up to a high
  limit, which is 34 for 50 functions on a shell. The default `interaction_lmax = :auto` goes that
  far, and `interaction_truncated` tells whether the sum was cut. Older code stopped earlier
  without a message. An atom's energy can then be wrong by 0.1 mHa or more.
- **Normalize spherical harmonics inside the recurrence.** The textbook formula multiplies a huge
  polynomial by a tiny ratio of factorials. From l = 89 on the ratio is zero, and functions with
  large m vanish without a message. `_normalized_associated_legendre` is right up to l = 256.
- **Keep one sign convention for real harmonics and write it into every file (rule 25).**
  `real_spherical_harmonic` keeps the Condon–Shortley sign, so m = 1 stands for −x and m = −1 for
  −y. `atomic_ida_operators` uses complex harmonics, which give another two-index interaction for
  m ≠ 0. The files written from it say so (`meta/manifest/interaction/harmonics`), and there the
  sign of a harmonic does not matter. Files of contact integrals name their harmonics too. When a
  file changes its meaning, rename the format, or older programs misread it.
- **Functions with a fixed ``Y_{lm}`` need the full angular coupling.** A two-index interaction
  keeps only terms diagonal in the angular functions. That suits functions localized on the sphere.
  For ``Y_{lm}`` it removes s–p exchange and all angular correlation. He then has −2.87895 Ha, with
  or without p. The full coupling gives −2.90040 Ha with p, and −2.90263 Ha with d. In Ne the
  Hartree–Fock energy comes out 1.84 Ha too high without the exchange between different harmonics.
  The solvers use the full coupling (`_ida_two_body_matrix`, `exchange_matrix`). The files of
  `fullida_dense_export.jl` and `sliced_ham_export.jl` can only hold the reduced form, and say so.
- **Test each direction, not only the sum.** From April to November 2026 the angular matrices of x²
  and y² had one coefficient wrong by √2, while x² + y² + z² was right. A ``p_x`` orbital then had
  the shares 0.683, 0.117 and 0.200 along x, y and z instead of 3/5, 1/5 and 1/5. See
  `_cartesian_quadratic_components`.
- **Equal overlaps do not mean equal functions.** A radial basis with all lengths doubled has the
  same overlap matrix to 10⁻¹⁵, but r² of its first function is 0.68 instead of 0.17 bohr². Later
  operators must use the function values stored with the Hamiltonian, not a rebuilt basis.
- **Give a stored result a key that names everything it depends on.** Two reviews of 2026 stopped
  such errors before use. Stored angular matrices were found by the points alone, so the same points
  with other weights gave the old matrices, with an error of 0.022. Now the key holds the weights
  too (`ShellLocalAngularProfileKey`). And stored tables of one-dimensional integrals were reused
  without a comparison of the centers and exponents of their Gaussians.
- **Injected harmonics are a subspace, not the first few functions.** Of 12 functions on a shell,
  each has a squared overlap of 1/12 with ``Y_{00}``. Project with `injected_overlap`.

## Cartesian blocks and shells

- **Keep each block in its own region (rule 17).** Parent functions are orthonormal and belong to
  one region each, so blocks are orthogonal without any work. `_realize_shell` orthogonalizes inside
  one shell only. A nonzero overlap between blocks is an indexing error, and the code stops when
  regions share a function. Kinetic energy, nuclear attraction and V do connect blocks. An early
  version projected each shell against all earlier blocks. The overlaps it removed were below 10⁻¹³,
  but one outer shell of Be₂ then covered 4,225 parent functions and took 460 MB (reported).
- **Make every w positive.** V is divided by w on each side. `_canonicalize!` flips the sign of a
  function where needed, and `_terminal_ida_final_weights` stops if a w is not positive. With mixed
  signs one self-repulsion came out as 18 Ha (reported).
- **Use w when you fit polynomials.** On an orthonormal gausslet the polynomial f has the
  coefficient ``w_i f(x_i)``. `_nested_ordinary_retained_span` uses this. An option of version 0.2.1,
  Chebyshev polynomials of a mapped coordinate, left out w. In a small model it lost up to 9 percent
  of a constant function. It is gone, but the comparison for He that judged such polynomials worse
  proves nothing.
- **Make a box equally deep in all directions, in bohr.** The end of the box must be as far from the
  outer nucleus as the side is from the axis. Equal numbers of grid layers are not equal distances.
  `raw_terminal_geometry` adds the missing layers as slabs, but only for a bond along z.
- **Contract the slabs.** Each layer keeps ``n_s \times n_s`` functions. When slabs were kept whole,
  two of them held 2,500 of the 4,291 functions of a Cr₂ basis (reported).
- **Give a long shell more functions along the bond.** A shell around two atoms starts from
  ``n_s \times n_s \times L`` products. L follows from the angular resolution seen from the nuclei.
  PQS and WL need the same L when you compare them.
- **Put the nucleus on a grid point.** So the edge of the core has an odd number of functions,
  ``n_s + 1`` for even ``n_s``. The older atomic bases took ``n_s - 1`` without a message, and a run
  recorded with 1,493 functions had 1,007. The present bases accept even ``n_s``.
- **Measure lattice and box from the nuclei.** Until December 2026 both started at the origin. H₂ at
  R = 4 bohr had 1,253 functions when centered, but 1,221 when moved by 2 bohr along its axis, and
  its Hartree–Fock energy was 1.3 mHa higher. Set `xmax_parallel` to R/2 plus the padding. The
  driver script pads by 10 bohr. Diffuse atoms such as Be may need 20 (reported).
- **Give each nucleus its own spacing (rule 24).** The papers use ``d = 1.2/[Z(n_s-1)]`` bohr, which
  at ``n_s = 5`` is 0.30 for H, 0.075 for Be and 0.030 for Ne. LiH at q = 3 needs 0.2 at Li and 0.6
  at H. A larger ``n_s`` at the same d belongs to a different series. New series use ``1.2/(Z n_s)``
  at even ``n_s``, where the core has ``n_s + 1`` functions on an edge. The defaults do so since
  December 2026. Published rows at even ``n_s`` used ``1.2/[Z(n_s-1)]``, so to repeat them give d.
  The builders give each nucleus its own default. `core_spacing` takes one d for all nuclei or a list with one for each. The 0.3 in `bin/cartesian_ham_builder.jl` fits only H at ``n_s = 5``. The default spacing
  far outside is 10 bohr, but 2.8 bohr for chains and in the PQS paper.
- **Keep the overlaps in the kinetic energy.** In a product basis ``T_x`` comes with ``S_y`` and
  ``S_z``. A function that is gone since December 2026 replaced S by the identity, although its
  functions were not orthonormal. For He⁺ with 9 functions on each axis, three ways that should
  agree gave −1.818, −1.832 and −1.866 Ha. The first is right.

## The interaction

- **Contract V with the integrals w and never rotate it (rule 18).** ``V_{ij}`` acts on charges, not
  on orbital coefficients. For contracted functions f, multiply V on each side by
  ``C_{if} w_i/w_f``. A constant V then stays constant. A rotation of two functions by 45 degrees
  would turn the constant 1 into 2 and 0 on the diagonal. `assemble_terminal_ida_interaction!` and
  `_terminal_mwg_fixed_residual` do this right. Until December 2026 an older nested basis omitted w
  between gausslets and residual Gaussians (with `:mwg`). The coupling was several times too large, and
  the energy of C changed by 2.7 mHa. That construction has been removed.
- **Know whether a matrix is already divided by w.** Mistakes with w entered the code three times
  in 2026. Of the one-dimensional tables, `pair_factor_terms_raw` is not divided and
  `pair_factor_terms` is. In memory a finished matrix carries no label. The files say it, and
  the reference has a table: [Is V divided by the integrals?](../reference/interaction.md#Is-V-divided-by-the-integrals?)
- **To put given orbitals into the basis exactly, replace functions and do not append.** Let A be
  the overlap of the new basis with the old one. The transformation ``W = A(A^T A)^{-1/2}`` brings
  each function as close as possible to one old function. Transform only the one-electron matrices
  with W. V keeps its values and the order of its sites. See
  `protected_localized_inherited_site_transform`. Replace only what the basis already represents
  well. In Cr₂, compact Gaussians in place of basis functions cost 120 mHa of one-electron energy,
  but only 0.25 mHa as residual Gaussians (reported).
- **Matched Gaussians repel each other too little at short range.** The interaction uses the
  Gaussian itself as the density, not its square. That density is wider by √2, and its
  self-repulsion is 0.71 of the exact one. Report the number of electrons in residual Gaussians. It
  was 0.005 in C₂ at ``n_s = 5`` and 0.015 in LiH at q = 3.
- **A low one-electron level in the residual Gaussians is not an error.** In Cr₂ the lowest lies at
  −7.27 Ha, from 5.74 Ha of kinetic energy and −6.50 Ha from each nucleus. A larger threshold left
  one at −7.16 Ha. The danger is the weak repulsion. Unscreened Hartree–Fock put 3.8 electrons into
  these functions. They gained 30.2 Ha of one-electron energy and paid 20.4 Ha of repulsion (all
  reported). Screening with a reference density cures this.

## Residual Gaussians

- **Choose them on each atom, merge them once, then take centers and widths (rule 21).** The matched
  Gaussians depend on the functions, not only on the space that they span. See
  `owner_residual_gaussian_block`, `_terminal_residual_finalizer` and `moment_matched_gaussians`.
- **Make them orthogonal in one way only (rule 21).** As of December 2026
  `owner_residual_gaussian_block` uses ``S^{-1/2}`` if all Gaussians of an atom pass the threshold,
  and eigenvectors of S otherwise. The second way lowers the energy by 2.61 mHa for C₂ at
  ``n_s = 5``, and by 2.18, 1.60 and 0.02 mHa for LiH at q = 3, 4 and 5. C₂ at ``n_s = 7`` keeps 50
  Gaussians at R = 2.35 bohr and 48 at 3.00, so a curve jumps. Neither way is always better.
  Eigenvectors of equal eigenvalues are also not unique. Rounding turned x and y partners in C₂ by 17 degrees. `separate_equal_directions!`
  makes them px and py. Its limit for "equal" is absolute, because rounding errors do not shrink with the eigenvalue: with a limit relative to the
  largest eigenvalue, 99 of 102 atoms at q = 6 to 8 still gave other functions after a change of 10⁻¹³ in the overlaps.
- **Leave out functions until no tiny overlap eigenvalue remains, or stop (rule 23).** A raised
  eigenvalue hides a function that is not normalized. Until December 2026 four older functions
  raised them without a word. The prototypes on the stored point sets have none below 0.003.
  Report the threshold. The default `residual_occupation_cutoff` went from 10⁻⁶ to 10⁻⁸ in September
  2026. For C₂ at ``n_s = 5`` this moved the Hartree–Fock error from −4.47 to −1.87 mHa, because all
  functions passed and the code changed to ``S^{-1/2}``.
- **Small residual overlaps are differences of numbers near 1.** At an eigenvalue of 10⁻⁸ half of
  the 16 digits are lost. So `_terminal_residual_finalizer` uses function values on one-dimensional
  grids, QR and SVD. The grid must be fine enough for the narrowest Gaussian: with 8 points per
  panel the overlaps in uncontracted cc-pV5Z of Ne were wrong by 1.4 × 10⁻⁸, with 12 points by
  2 × 10⁻¹³. With matrices alone, `finalize_residual_gaussian_transform` forms
  ``D = T_G + X T_A`` and keeps ``D^T D``. Do not multiply it out.
- **The list of Gaussians matters, not only its span.** Two files for He span the same space, with
  ten and five primitives in the contracted s function. The energies at q = 4 differ by 0.29 mHa.
- **A Gaussian sum in three dimensions is a sum of products (rule 20).** Until December 2026 the
  overlap between two bases multiplied three sums for a contracted Gaussian. Functions orthogonal to
  all gausslets then had overlaps of up to 11.6 with them. The check of the transfer between bases
  missed this, because it compared the overlap with itself. The orthogonality is the better check.
- **Read every line of a file or stop.** Until December 2026 the reader of Gaussian basis sets skipped
  lines that it did not expect. So cc-pVDZ of B, C, O, F and Ne kept one s function of three, and
  the last shell of the file was lost. `_legacy_basis_shells` now stops at such a line. An energy in
  the Gaussians alone, compared with PySCF, checks the whole set.

## Gaussian expansions of 1/r

- **Use one expansion in a Hamiltonian and know its range (rule 22).** All builders take 135 terms by
  default. Until December 2026 the Cartesian builder took 45. With 45 terms the nucleus attracts a
  1s² pair too weakly, by 0.02 mHa in C, 0.16 mHa in Ne and 5.4 mHa in Cr. With 135 it is
  5 × 10⁻⁹ Ha in Cr. `_mwg_axis_pairs` refuses a mixture. The table shows their range.
- **Avoid differences of large numbers in Gaussian integrals.** Two charge densities with exponents
  ``b_1`` and ``b_2`` and a term of 1/r with exponent z have the determinant
  ``b_1 b_2 + z(b_1 + b_2)``. The equivalent ``(b_1+z)(b_2+z) - z^2`` gave 0 instead of about 10⁹
  for b = 2 × 10⁻⁴ and z = 2.6 × 10¹². In exponents, use differences of centers. An older form gave
  8 × 10⁸⁶ instead of 1.13 for an integral 300 bohr from the origin. See `gaussian_pair_factor`.

| Relative error of 1/r at (bohr) | 45 terms, `:compact` | 135 terms, `:high` |
|:---|:---|:---|
| 0.0001 | 0.12 | 7 × 10⁻¹⁴ |
| 0.001 to 50 | at most 5.3 × 10⁻⁷ | at most 1.3 × 10⁻¹³ |
| 100 | 2 × 10⁻⁵ | 2 × 10⁻¹³ |
| 200 | 0.09 | 4 × 10⁻¹³ |
| 300 | 0.51 | 5 × 10⁻¹² |
| 1000 | 1.0 | 0.04 |

## Reference densities and screening

- **Take each reference quantity from its own source.** The determinant gives ``P^0`` and ``q^0``.
  The fitted density gives `E0_G`, which is ``(\rho_0|\rho_0)``, twice the ``E_H^0`` of the paper.
  The fitted potential gives only ``J_0``. The one-electron correction is
  ``J_0 - \mathrm{Diag}(Vq^0)``, and the constant is ``\frac12 q^0 V q^0 - E_H^0``. Neither the
  diagonal of ``J_0`` nor a row sum can replace ``Vq^0``.
- **Keep the tail fixed when you fit an atomic potential.** `fit_atomic_reference_potential` starts
  from the 45 terms, keeps the 5 broadest, refits the others and drops the 12 tightest. Such a fit
  cut the time for ``J_0`` of Ne from 116 to 1.4 s. With 15 fixed terms ``\mathrm{Tr}(P^0J_0)`` was
  wrong by 0.12 Ha. With 16 dropped terms the largest matrix error rose from 10⁻⁵ to 8 × 10⁻⁴ Ha
  (all reported). This fit stays when the Hamiltonian uses 135 terms (rule 22).
- **Do not read ``\mathrm{Tr}(P^0J_0)`` − `E0_G` as an energy error.** It is linear in the fit
  error, but the energy error is quadratic. Be₂ has −1.5 mHa and an energy error of 0.011 mHa. It
  comes from 7 broad widths that `AtomicDensityFitOptions` drops. Do not tune the fit to hide it.
- **A reference density must be spherical.** The fit reads the density along the x axis. Until December
  2026 nothing checked the other directions, and C got a self-repulsion of 60 Ha instead of 36 Ha.
  `_require_spherical_density` now stops for an open shell. Spread its electrons evenly over the
  orbitals of the shell, as the screening paper does.
- **A small residual does not prove a fit.** EGOI (exact Gaussian orbital integrals) changes V so
  that chosen integrals come out exactly. It has many more unknowns than conditions, for Cr₂ once
  120,435 against 21 (reported). Without a cutoff for small singular values one test changed V by
  507 and left a residual of 9 × 10⁻¹⁶. `_egoi_svd_delta_matrix` now has the cutoff. Look at the
  size of the change, and test orbitals that were not fitted. Compute the exact integrals with the
  same expansion of 1/r as V (rule 22).

## Hydrogen chains

- **Replace the Gaussian sum by multipoles at long range.** Every finite sum of Gaussians dies at
  some distance. `sliced_hydrogen_chain.jl` changes to a tail in powers of 1/R at 20 bohr or beyond,
  with a bound on the error. It stops if the tolerance cannot be met.
- **Use the true distance from a site to a nucleus.** The code once used the nearest site. With
  sites shifted by 0.08 bohr a diagonal element was wrong by −0.117 Ha. Tests without a shift did
  not see it. Compute near terms directly. A tail that is added and then subtracted loses digits.
- **Stop when the transverse function is not unique.** `_sliced_transverse_vector` takes the leading
  eigenvector of a density matrix. If two eigenvalues agree, the Hamiltonian is arbitrary.

## Speed

- **Build matrices from one-dimensional tables (rule 31).** A matrix element is a sum over the
  Gaussian terms of products of three table entries. Work on one pair of blocks at a time
  (`_terminal_gaussian_sum_action`), and never store a matrix over all pairs of parent functions.
  With such tables the gausslet–Gaussian blocks of Be took 9 s instead of 177 s (reported).
- **Estimate the cost first, and measure inner loops before and after a change (rule 31).** A
  correct reference routine took minutes and billions of allocations for a 625 × 625 matrix. Four
  elements summed at a time, with coefficients multiplied in beforehand, cut the nuclear matrices of
  a PQS basis from 5.0 to 2.7 s, and no bit changed (both reported).
- **Keep data that grow with the basis out of tuples (rule 32).** Julia compiles new code for every
  tuple length. A calculation of Be took 170 s in a fresh process and 0.5 s when repeated. With
  vectors instead of tuples the fresh run fell from 159 to 31 s (reported).

## How to compare

- **Compare energies in the same basis.** Compare PQS with WL without residual Gaussians first,
  because these hide the difference. Give the box, the spacings and the number of functions with
  every energy.
- **Use one parent grid along a curve.** A new number of grid points or residual Gaussians makes a
  step. So take the grid of the largest distance for all points, or choose the box from the largest
  distance plus the padding. Leave out a point where the number of functions changes.
- **Make sure the two sides are independent.** An H₂ energy called PQS agreed with WL to 3 × 10⁻¹²
  Ha, because it was made from the WL coefficients. That basis had 463 functions. The real PQS basis
  has 471, and its energy is 22 µHa lower (reported).
- **Never take the expected answer from the code under test.** From March to May 2026 the exchange
  between s and p shells was one third of the right value, and between s and d one fifth. The test
  had the same mistake in its reference. A comparison with PySCF found it.
- **Look for an error in this order.** How much of each Gaussian does the parent grid hold? How much
  does the contracted basis hold? Suspect the interaction only if both are good. A loss in the
  parent grid points to the spacings or the box, and a loss after it to the contraction.
- **Carry orbitals with the overlap alone (rule 19).** Between orthonormal bases,
  ``C_B = S_{BA} C_A``. The norm that is lost shows what B cannot represent. Check the rank before
  you orthogonalize, because QR fills lost directions with arbitrary functions.
  `_cartesian_finalize_transferred_coefficients` stops in that case.
- **Test convergence on the equation, not on the step.** A Hartree–Fock run with damping 1 − 10⁻⁹
  reported success after two steps, with an error of 0.066 in the density. `uhf_scf` now tests the
  undamped change, and the Lanczos solver the norm of ``Ax - \lambda x``.
- **Make the quick checks.** Every w is positive, and two normalized functions overlap by at most 1.
  A constant V stays constant under contraction. V between two shells has ``(L+1)^2`` nonzero
  singular values if the sum stops at L. A shift by part of a grid spacing hardly changes an energy.
  The number of functions is the one you expected, and no matrix depends on the number of electrons.
  Before a correction such as EGOI, V has no negative eigenvalue beyond rounding. An error in June
  2026 gave −6.79. One electron in an atom has the energy −Z²/2 once and −Z²/8 four times. In March
  2026 a kinetic matrix that was cut at low l gave extra states close to 1s. The density of the 1s
  orbital of He⁺ repels itself with 5Z/8 = 1.25 Ha. This check found an error that gave He −2.046
  instead of −2.394 Ha in a small basis (reported). For two equal atoms the basis must go into itself
  when the atoms are exchanged. An H₂ basis of March 2026 did not, and only a picture showed it.

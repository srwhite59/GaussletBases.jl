This note explains code that has no comments yet. It goes when the comments are written.

# Residual Gaussians

Take a Gaussian on a nucleus and project the gausslets out of it. What is left, made orthonormal, is a residual Gaussian
(Qiu and White 2021). It adds what the gausslets miss, mainly close to the nucleus. This note follows the code step by
step. For the method, read [Residual Gaussians](../../algorithms/residual_gaussian_extension.md). An older code
for it is on the page [The construction of Qiu and White](../../algorithms/qiu_white_residual_gaussian_route.md).

`residual_basis.jl`, `mwg_interaction.jl` and `augmented_operators.jl` are in
`src/cartesian/cartesian_residual_gaussians/`. The files `pqs_terminal_*.jl` are in
`src/cartesian/cartesian_final_basis_realization/`. All other files named here are in `src/cartesian/`.

## Symbols and words

- **G**: the orthonormal gausslets of the nested basis. See [Shells and the final basis](shells_and_final_basis.md).
- **A**: the added Gaussians. Each one is a contracted Cartesian Gaussian on a nucleus. The code calls the set the
  *supplement* and each member a *candidate*.
- **X** = ⟨G|A⟩ and **S** = ⟨A|A⟩: their overlaps, `X` and `S_AA` in the code.
- **R** = G T\_G + A T\_A: the residual Gaussians. The code stores the matrices `T_G` and `T_A`.
- **λ**: an eigenvalue of the overlap matrix of one atom's Gaussians after the projection. The code calls it *residual
  occupation*. It is not a number of electrons.
- *Owner*: the atom to which a Gaussian belongs. *Augmented*: for the basis of G and R together.
- *Site* i: a function G\_i of the parent lattice (the basis before contraction). C\_if is its coefficient in gausslet f.
- **w**: the integral of a function. For a site w\_i = ∫ G\_i, for a gausslet w\_f = Σ\_i C\_if w\_i.
- *Ladder*: a series of bases with different n\_s for one molecule, all on one parent lattice
  (`build_protected_localized_ladder_bundle`, `cartesian_protected_ladder_bundle.jl`, not exported).

## Order of the work

`cartesian_residual_gto_mwg_system` (`cartesian_base_hamiltonian.jl`) does everything for one atom, or for two atoms on
the z axis. It first makes G and its matrices. Then it calls four functions of `pqs_terminal_residual_gto.jl`.
`pqs_terminal_residual_gto_augmentation` makes R (steps 1 to 4). `pqs_terminal_residual_gto_augmented_products` and
`pqs_terminal_residual_gto_augmented_unit_nuclear` make the one-electron matrices (step 5).
`pqs_terminal_residual_gto_augmented_vee` makes the interaction V (steps 6 and 7). The final basis lists G first, then
R. `cartesian_residual_gto_supplement_basis` takes the Gaussians from a named basis set for each nucleus, up to angular
momentum `lmax`, without the shells that `leave_out` names. With `keep_within` the call makes all matrices with the whole G
and at the end takes out the rows and columns of the gausslets that are too far away. So R is the same as without a cut.
A second method, for a row of atoms, takes the finished gausslet basis and the Gaussians themselves.

## Step 1. The overlaps

    X_fa = Σ_i C_if ⟨G_i|A_a⟩,    S_ab = ⟨A_a|A_b⟩.

The parent functions are sums of plain Gaussians, so the integrals are analytic. `_terminal_residual_mixed_overlap`
(`pqs_terminal_residual_gto.jl`) makes X. `_cartesian_supplement_cross_overlap` (`cartesian_cross_overlap.jl`) makes S.

## Step 2. The choice, atom by atom

`residual_candidate_owner` (`residual_basis.jl`) gives each Gaussian to the nucleus at exactly the same point. Let I be
the Gaussians of one atom. After the projection their overlap matrix is

    M = S_II − X_Iᵀ X_I = U λ Uᵀ.

A combination passes if λ > 1e-8 (`cutoff`). Other atoms do not enter here. A λ can be small for two reasons. The gausslets
already contain the combination, or the atom's own Gaussians nearly depend on each other. M does not tell the two apart. No
other rule drops a function.

If a λ fails, the call stops (`check_independence`, same file). It takes away one shell after the other, always the one without
which the fewest λ fail and the smallest becomes largest, until all λ pass, and names these shells for `leave_out`. Several shells often do equally well.
Among those that reach half of the best λ it takes a single Gaussian before a contracted function, a small shell before a large one, and the one that
helps its own angular momentum most. For a single atom with a usual set up to d functions and the usual
spacing it is always one s function, and this happens only at large q: with s and p functions for Li with cc-pV5Z from q = 7 on, for C, N, O and Ne with cc-pV6Z and for N, O, F and Ne
with cc-pV5Z from q = 8 on. With `lmax = 2` or 3 it begins one q earlier for Li and for cc-pV6Z, and also concerns B and C with cc-pV5Z at q = 8.
With f functions Li with cc-pV5Z needs s6 and p5 left out at q = 8. With g functions (`lmax = 4`) a combination can fail from q = 4 on.
`below_cutoff = :drop` goes on without the combination, as all versions before 0.4.0 did. If no λ of an atom passes, that atom then gets no
residual Gaussians, and the call warns. If no atom has any left, the call stops.

## Step 3. Two ways to make the functions of an atom orthonormal

- *First way, if every λ passes:* the coefficients of the new functions are T\_A0 = M^(−1/2), as in Qiu and White. Each
  function stays close to one Gaussian. The label `r1_3_17` means atom 1, function 3, Gaussian 17.
- *Second way, if at least one λ fails and `below_cutoff = :drop`:* they are T\_A0 = U λ^(−1/2), only with the columns that pass, the largest λ
  first. Each function mixes all Gaussians of the atom. Its label looks like `r1_mode3`.

In the second way one λ near the threshold decides the shape of every function of its atom. The space hardly changes, but V in
step 7 depends on the single functions. The energy can therefore jump along a bond, or from one n\_s to the next. This is why the
call stops instead. From the first
way to the second, Hartree–Fock energies changed by −2.18 mHa (LiH, n\_s = 3), −0.02 mHa (LiH, n\_s = 5) and −2.61 mHa
(C₂, n\_s = 5), and by about 0.02 mHa or less for He and Be. Neither way is always the more accurate one. The number of
functions can change along a bond too. C₂ at n\_s = 7 keeps 50 functions at 2.35 bohr and 48 at 3.00.

In the second way px, py and pz of an atom have equal λ, and so have px and py of two atoms on the z axis. The eigenvectors of equal λ are
any mixture, which rounding decides, and V differs for each mixture. So `separate_equal_directions!` (same file) turns them: the first function
gets all of the Gaussian that they contain most, the second all of the one that is left, and so on. These are pz, py and px. Of equally
large Gaussians the last one counts, which for x², y² and z² is z² in the sets of the library, so two d functions of an atom with equal λ become 2z² − x² − y² and x² − y², and x and y stay equivalent.
Two g functions (`lmax` ≥ 4) can single out x in place of z, but they are the same each time too. The older Qiu–White code uses the same
function. λ count as equal if they differ by less than 1e-10. This limit does not shrink with λ, because λ has the rounding errors of numbers
near 1, whatever its own size.

In a molecule s and pz of an atom mix, and how much changes with the distance R. For C₂ at n\_s = 5 from 2.30 to 2.40 bohr this is smooth, except
where the number of gausslets changes.

Both ways carry the
same name in the result (`orientation`) and in a file (`residual_basis_convention`). Only the labels show which way ran.
In the first way `residual_occupations` lists the λ in rising order, not function by function.

A *third way* exists only for the ladder, and only for two atoms. It first leaves out each Gaussian that reaches the
middle of the bond (`residual_gaussian_compactness_keep_mask`), that is, each one with

    Σ_k |c_k| exp(−ζ_k d²) / Σ_k |c_k| > 0.2.

Here c\_k and ζ\_k are the contraction coefficients and the exponents, and d is half the bond length. Then
`owner_ordered_mgs_residual_gaussian_block` takes the other Gaussians of each atom one by one, from narrow to wide. It
projects out the gausslets and, twice, the functions it has already accepted. It keeps a function if its squared norm is
still above the threshold.

## Step 4. The merge of the atoms

Functions on different atoms still overlap. One more inverse square root makes all of them orthonormal:

    S_m = T_A0ᵀ (S − XᵀX) T_A0,    T_A = T_A0 S_m^(−1/2),    T_G = −X T_A.

This step drops nothing. It stops if S\_m is nearly singular. Then `canonicalize_residual_signs!` makes the largest
element of each column of T\_A positive. Rounding matters, because S − XᵀX subtracts nearly equal numbers. Two versions
exist:

- *One atom, two atoms, a row of atoms:* `_terminal_residual_finalizer` (`pqs_terminal_residual_gto.jl`) uses the values
  of the functions at Gauss–Legendre points. It projects out the gausslets twice and takes S\_m^(−1/2) from a singular
  value decomposition, all with 12 points per interval. It tests the result with 16 points, and over a longer range.
- *The ladder, and the injected and parent functions below:* `finalize_residual_gaussian_transform`
  (`residual_basis.jl`) uses the formula. For ten hydrogen atoms this left an error of 1.3e-7, more than allowed.

## Step 5. One-electron matrices

    O_GR = O_GG T_G + O_GA T_A,
    O_RR = T_Gᵀ O_GG T_G + T_Gᵀ O_GA T_A + T_Aᵀ O_GAᵀ T_G + T_Aᵀ O_AA T_A.

O is a one-electron operator. O\_GG stays as it was (`transform_augmented_operator`, `augmented_operators.jl`). These
formulas are exact. The only approximation is the sum of Gaussians that stands for 1/r in the attraction by the nuclei.

## Step 6. Matched-width Gaussians and their centers

V does not use a residual Gaussian R\_m itself. A product of three 1D Gaussians takes its place, the *matched-width
Gaussian* (MWG) g\_m:

    x_m = ⟨R_m|x|R_m⟩,    σ_x² = ⟨R_m|x²|R_m⟩ − x_m²,    and the same for y and z,
    g_m ∝ exp(−(x − x_m)²/4σ_x² − (y − y_m)²/4σ_y² − (z − z_m)²/4σ_z²).

So g\_m² has the mean position and the three variances of R\_m², where R\_m comes from the merge in step 4. The mean
position is in general not a nucleus. `moment_matched_gaussians` (`mwg_interaction.jl`) returns centers and widths √2 σ.

## Step 7. The interaction

V between two gausslets stays as it was. All other elements use the MWGs, and here the integrals w enter:

    V_im = (1/(w_i w_m)) ∬ G_i(r) g_m(r') / |r − r'|,    w_m = ∫ g_m,
    V_fm = Σ_i C_if (w_i/w_f) V_im.

V between two residual Gaussians is the same double integral with two MWGs. 1/r is the same sum of 135 Gaussians
(`:high`, the default) or 45 (`:compact`) as for the gausslets. The functions are in `mwg_interaction.jl`.
`_terminal_mwg_fixed_residual` makes V\_fm, `_mwg_residual_residual` makes the block of two residual Gaussians, and
`assemble_residual_ida_interaction` puts V together. Three things are easy to miss:

- w\_m is the integral of g\_m, not of the residual Gaussian. The integral of a residual Gaussian can be near zero.
- V is already divided by the integrals. So it contracts with the factor w\_i/w\_f, unlike a one-electron matrix.
- In this formula the charge of R\_m is g\_m/w\_m, which is wider than g\_m². So a round Gaussian gets only 1/√2 ≈ 0.71 of
  its exact self-repulsion. This matters little while residual Gaussians hold few electrons (0.015 in LiH at n\_s = 3).

## Thresholds and checks

| Value | Name | What it does |
| :--- | :--- | :--- |
| 1e-8 | `residual_occupation_cutoff` | the smallest λ that passes; `cutoff` in the settings of the Gaussians |
| 1e-10 | the same | in bases that should keep every Gaussian: the "numerical-complete" ones in `cartesian_protected_ladder_bundle.jl`, and those with parent functions |
| 1e-6 | the same | in the private code for four hydrogens in a rectangle |
| 1e-12 | `tau_neg_abs`, `tau_neg_rel` | the code stops if a λ is more negative |
| 1e-12 | `tau_merge_abs`, `tau_merge_rel` | the code stops if the smallest eigenvalue of S\_m is not larger |
| 5e-8 | `identity_atol` | largest error of an element of the overlap matrix of R; the test allows twice this value |
| 1e-10 | `orthogonality_atol` | largest overlap of R with G |
| 1e-5 | no name | largest sum of these errors along a row or a column |
| 1e-12, 1e-8 | `candidate_overlap_atol`, `candidate_overlap_rtol` | only for injected and protected functions: drop combinations of Gaussians that nearly depend on each other |

For the `tau` values the limit is max(abs, rel · max(λ\_max, 1)), with the largest eigenvalue λ\_max. The first threshold
was 1e-8, then 5e-8, then 1e-6, and is 1e-8 again. The ladder reads it and the `tau` values from the file it starts
from. So a file from the time of 1e-6 still gives 1e-6. The reason for 1e-6 was Cr₂: combinations with λ from 1.3e-7 to
9.0e-7 made states with far too low one-electron energies. Dropping them did not remove all of these states.

The code also stops in these cases:

- A Gaussian is not exactly on one nucleus, or no atom has a residual Gaussian left.
- The errors of R change by more than a tenth of their limits from one set of points in step 4 to the next.
- Step 4 needs more than `memory_limit_gib` (16 GiB unless the caller says otherwise), together with what Julia holds
  already. Most of it is one array, with the values of all residual Gaussians on the grid. For Cr₂ with s, p and d
  functions at q = 5 this array takes 4.8 GiB.
- The blocks of G cover a site twice or not at all, or O\_GG in step 5 changed by more than 1e-10.
- A variance in step 6 is not positive, an integral w\_f is at most 1e-12, or G and the MWGs use different sums for 1/r.

## Injected functions (off by default)

*Injection* puts a wanted function into the basis in place of a gausslet direction, so the number of functions stays the
same. For orthonormal wanted functions Y:

    B = ⟨G|Y⟩,    F = [Y, G Q⊥],    Q⊥ = the orthonormal complement of B.

`build_injected_residual_gaussian_basis` (`residual_basis.jl`) runs if `residual_injection_cutoff` is above zero. It
makes the Gaussians of each atom orthonormal and injects the combinations with λ up to that cutoff, which G nearly
contains. The others become residual Gaussians of F. The one-electron matrices are exact. The code has no V for F, so it
makes no Hamiltonian and no file.

## Protected functions (ladder only)

A *protected* function is one that the basis contains exactly. Let E = [G, R] be the basis so far (the code calls it
`M`). `staged_protected_original_injection_geometry` (`residual_basis.jl`) collects the protected functions Z. First
come the occupied orbitals of reference atoms, if the caller gives them. Next comes the span of the Gaussians that the
third way accepted. Last come combinations of the other Gaussians that E represents well (singular value of ⟨E|Z⟩ at
least 0.95) and that matter (weight at least 0.003 in a model density with one electron in every Gaussian). The code
stops if there are none.

With B = ⟨E|Z⟩ the new basis is F = [Z, E Q⊥]. Its one-electron matrices are exact. But V belongs to the functions of E,
one by one, and those of F are different. So the code turns F back toward E:

    D = ⟨F|E⟩,    W = D (DᵀD)^(−1/2),    H_L = Wᵀ H_F W,    V_L = V_E.

The functions L = F W span the same space as F and lie as close to E as possible. V stays that of E. Do not rotate it
like a one-electron matrix. (`transform_protected_original_fixed_sector_one_body` and
`protected_localized_inherited_site_hamiltonian`, `augmented_operators.jl`.) Replacing directions is costly. In Cr₂ at a
fixed density it added 1.1 mHa (occupied orbitals), 120 mHa (narrow Gaussians) and 28.5 mHa (broad ones) to the error of
the one-electron energy. Added residual Gaussians alone left 0.25 mHa. So "numerical-complete" bases only add functions.

## Functions from the parent lattice

A *parent residual function* (PRF) is a combination of parent functions of one shell or slab that the contraction left
out. The caller chooses the shell and the combinations. `build_parent_residual_function_block`
(`pqs_terminal_basis_realization.jl`) projects out the gausslets of the shell and makes the rest orthonormal. Shells
share no sites, so a PRF is orthogonal to all of G. The one-electron matrices are exact. The integral of a PRF is near
zero, so the code never divides by it. It spreads the charge of each function over the sites instead:

    V_fr = Σ_ij C_if² D_jr² K_ij,    K_ij = erf(√β R_ij)/R_ij,    β = α_i α_j/(α_i + α_j),    α_i = (π/2) V_ii².

D holds the coefficients of the PRFs, R\_ij is the distance of two sites, and V\_ii is the element of V for one site. K is
the repulsion of two round Gaussian charges, and this α\_i makes K\_ii = V\_ii (`parent_gaussian_direct_blocks`,
`pqs_terminal_ida.jl`). In a test on Cr₂ the direct energy between PRFs and gausslets was off by 0.013 mHa with this
rule and by 1.07 mHa with MWGs, compared with V of the parent lattice itself. The test says nothing about exchange.

`build_parent_backed_injected_composition` (`pqs_terminal_basis_realization.jl`) replaces directions of G by wanted
combinations of the gausslets and PRFs of a shell. It turns the gausslets back toward the old ones and makes the PRFs
again. The space of both together stays the same. If residual Gaussians follow, every element of V with one of them uses
MWGs, for the PRFs too. The names of the calls start with `cartesian_parent_residual_` and `cartesian_parent_backed_`
(`cartesian_base_hamiltonian.jl`, not exported, only for PQS).

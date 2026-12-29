# Atomic and ordinary workflows

For the workflow pages that explain when to use these entry points, start with:

- [Current atomic branch](../explanations/current_atomic_branch.md)
- [Current ordinary branch](../explanations/current_ordinary_branch.md)
- [Example guide](../howto/example_guide.md)

## Small doctest

```jldoctest atomic_and_ordinary
julia> using GaussletBases

julia> rb = build_basis(RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.1, s = 0.2), xgaussian_count = 0));

julia> grid = radial_quadrature(rb; accuracy = :high);

julia> radial_ops = atomic_operators(rb, grid; Z = 1.0, lmax = 0);

julia> ida = atomic_ida_operators(radial_ops; lmax = 0);

julia> length(orbitals(ida)) == length(rb)
true
```

## Atomic channel inspection

```@docs
YlmChannel
YlmChannelSet
ylm_channels
channel_range
channel_overlap
channel_hamiltonian
```

## Atomic one-body and IDA layers

The current exchange helper uses the exchanged angular-sector rule described in
[Atomic IDA exchange angular-sector rule](../algorithms/atomic_ida_exchange_angular_sectors.md).

```@docs
AtomicOneBodyOperators
atomic_one_body_operators
AtomicIDAOperators
atomic_ida_operators
direct_matrix
exchange_matrix
fock_matrix
fock_matrix_alpha
fock_matrix_beta
density_matrix
uhf_energy
uhf_step
uhf_scf
```

## Atomic IDA inspection and tiny two-electron reference

Stored orbital and state records are read-only and retain their owner's construction order.
Gaunt tensors and angular kernels are rebuilt on demand, not cached dense large-`L` resources.
Overlap and Hamiltonian actions validate dimensions before applying stored dense matrices.
The fully reorthogonalized Lanczos reference accepts `krylovdim`, `maxiter`,
`tol`, and `v0`; it returns `value`, `vector`, `residual`, `iterations`, and
`converged` for the tiny one-up/one-down problem, not a production solver.

```@docs
AtomicOrbital
orbitals
radial_multipole
gaunt_coefficient
gaunt_tensor
angular_kernel
AtomicIDATwoElectronState
AtomicIDATwoElectronProblem
atomic_ida_two_electron_problem
two_electron_states
apply_overlap
apply_hamiltonian
ground_state_energy
lanczos_ground_state
```

## The functions of a Cartesian basis, and your own potential

A Cartesian basis, with or without residual Gaussians, gives the values of its functions at any points, their mean
positions, their integrals, and the matrices of x, y, z and of any potential U(x, y, z). So a new problem with one electron
needs no new code in the library:

```julia
system = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
basis = (; core_spacing = 0.3, radius = 10.0, q = 5)
functions = cartesian_base_working_basis(system; basis)
kinetic = cartesian_base_hamiltonian(system; basis).kinetic
H = kinetic + potential_matrix(functions, (x, y, z) -> (x^2 + y^2 + z^2) / 2)
```

The lowest eigenvalue of this H is 1.5010 Ha. The exact energy is 1.5 Ha.
[`42_your_own_potential.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/42_your_own_potential.jl)
also has a screened nucleus and an atom in an electric field.

`evaluate_basis`, `centers` and `integral_weights` work for these bases too. They are described with
[the one-dimensional bases](bases_and_mappings.md#Evaluation-and-introspection).

```@docs
position_matrices
potential_matrix
gausslet_range
```

## Expert Cartesian representation and transfer

Transfer is restricted to the representation families documented below.
For orthonormal final working bases, use cross overlap; self-overlaps are
construction/debug diagnostics, not generalized-overlap working data.
The transfer helper's documented cleanup is distinct from
[external GTO transfer](../manual/external_cartesian_gto_transfer.md), which
preserves raw projection and separates explicitly thresholded determinant preparation.

```@docs
CartesianBasisMetadata3D
CartesianBasisRepresentation3D
CartesianGaussianShellOrbitalRepresentation3D
CartesianGaussianShellSupplementRepresentation3D
CartesianBasisTransferDiagnostics
CartesianBasisProjector3D
CartesianOrbitalTransferResult
cross_overlap
basis_projector
transfer_orbitals
```

## Ordinary mapped and hybrid line

The public mapped PGDG backends use quadrature-free local-linear analytic
Gaussian proxy primitives. `:pgdg_experimental` exposes that proxy directly,
and `:pgdg_localized_experimental` applies overlap cleanup/localization to the
same primitive layer. Sampled log-fit and derivative-fit proxy helpers are
diagnostic/refinement tools, not public production backend fallbacks.

```@docs
MappedOrdinaryOneBody1D
LegacyAtomicGaussianShell
LegacyAtomicGaussianSupplement
LegacySGaussianData
legacy_atomic_gaussian_supplement
legacy_bond_aligned_diatomic_gaussian_supplement
legacy_bond_aligned_heteronuclear_gaussian_supplement
legacy_s_gaussian_data
mapped_ordinary_one_body_operators
mapped_cartesian_hydrogen_energy
ordinary_sho_hamiltonian
ordinary_sho_spectrum
CartesianProductOrbital3D
OrdinaryCartesianOrbital3D
OrdinaryCartesianOperators3D
ordinary_cartesian_product_operators
nested_cartesian_operators
ordinary_cartesian_qiu_white_operators
bond_aligned_diatomic_nested_fixed_source
bond_aligned_diatomic_nested_fixed_block
gto_overlap_matrix
gto_occupancy_matrix
gaussian_coulomb_pair_index
gaussian_coulomb_pair_matrix
EGOIDensityDensityCorrectionResult
StationaryFockCorrectionResult
HamiltonianCorrectionResult
OrdinaryProjectedHamiltonianCorrectionTarget
egoi_target_product_matrix
egoi_target_coulomb_matrix
egoi_density_density_correction
projected_orbital_density
density_density_restricted_fock
occupied_virtual_fock_residual
stationary_fock_one_body_correction
egoi_stationary_hamiltonian_correction
ordinary_cartesian_projected_gaussian_target
ordinary_cartesian_egoi_stationary_correction
GaussletBases.ordinary_cartesian_1s2_check
ordinary_cartesian_vee_expectation
```

For molecular Gaussian supplements, `max_width` is a primitive-level
core/locality cutoff: primitives wider than the cutoff are removed before
placing the supplement on each nucleus. A contracted shell disappears only when
no primitive remains after this filtering.

Atomic and bond-aligned diatomic legacy Gaussian supplements can expose
explicit Cartesian shell content through `lmax = 6` for ordinary-QW
paths and the public `gto_overlap_matrix` / `gto_occupancy_matrix` probe
helpers. The diatomic route remains a two-center bond-aligned placement
contract, but it uses the same deterministic Cartesian shell generator as the
atomic route. For molecular residual-Gaussian interaction construction,
`:mwg` is the preferred treatment and `:ggt_nearest` remains the fallback/debug
path.

For the one-center atomic full-parent nested fixed block and the atomic
supplement-bearing Qiu-White route on the full product grid, omitted
`gausslet_backend` is an explicit `:auto` policy that resolves to
`:pgdg_localized_experimental` on current frontends. The
`:numerical_reference` backend is still available as an explicit
validation/debug route.

Bond-aligned diatomic nested fixed-block frontends also expose a controlled
experimental shared-shell policy. The default remains
`shared_shell_layer_policy = :complete_rectangular`, preserving the existing
complete rectangular shared-shell construction. Passing
`shared_shell_layer_policy = :endcap_panel_owned` with explicit
`shared_shell_endcap_panel_q` and `shared_shell_endcap_panel_L` requests the
internal endcap/panel owned shared-shell layer. This opt-in path supports the
validation backend `gausslet_backend = :numerical_reference` and the analytic
PGDG backend `gausslet_backend = :pgdg_localized_experimental`; the default
complete-rectangular nested source frontend remains numerical-reference-only.
The `:endcap_panel_owned` path is validated for the old-standard H2 R = 4.0
operator and HF/ED reproduction (with residual Gaussians, which only version
0.2.1 adds to these blocks), but it is not a broad OPCU/high-order
production mode. See
[Cartesian nested endcap/panel shared-shell route](../algorithms/cartesian_nested_endcap_panel_shared_shell.md)
for the construction.

## Experimental sliced hydrogen-chain operators

These six exports form one experimental minimal hydrogen-chain producer. This
is not a general molecular Hamiltonian, solver, MPO, electron-sector framework,
or sliced-basis framework. `sliced_hydrogen_chain` returns a
`SlicedHydrogenChain`. Its stable fields and diagnostics are read-only consumer data.
Electronic H1 excludes the separate
`chain.nuclear_repulsion` scalar.

`sliced_h1` and `sliced_vee` return lazy, read-only matrix views. Both retain their chain owner.
They support `size`, scalar indexing, and `mul!` without owning an `N x N` dense matrix. H1 has
the represented structural half-bandwidth
reported by `sliced_h1_bandwidth`; entries beyond it are exactly zero in the
accepted representation, not necessarily in the physical continuum operator.
Vee is a two-index density-density interaction, not a four-index ERI tensor.
The concrete view types are private and non-contractual, and explicit `Matrix`
materialization is appropriate only for bounded diagnostics.

`sliced_row!` validates the row and caller-owned destination. It completely overwrites and returns
that destination and preserves zero allocation for a compatible buffer. H1 extraction is
band-limited; Vee extraction covers every column. Internal bands, Coulomb blocks, coefficients,
and work arrays remain non-contractual.

```@docs
SlicedHydrogenChain
sliced_hydrogen_chain
sliced_h1
sliced_h1_bandwidth
sliced_vee
sliced_row!
```

## Dense Gaussian Coulomb reference

`gaussian_coulomb_pair_matrix` builds a dense pure-Gaussian Coulomb reference
matrix `G[pq, rs] = (pq|rs)` for small Gaussian supplements and orbital lists.
It uses the same `CoulombGaussianExpansion` approximation used by the
Qiu-White/MWG machinery and analytic polynomial Gaussian moments; it does not
use numerical quadrature.

This is an `N^4` memory/work reference utility, not a production
large-system ERI backend. It is intended for small Gaussian references,
stationary-Fock/EGOI diagnostics, and residual-Gaussian interaction validation.
The implementation compresses repeated same-center and repeated two-center
pair-density terms before expanding to the public dense pair matrix, so
one-center and bond-aligned two-center reference checks are practical for
moderate diagnostic cases. The returned dense matrix still scales as `N^4`;
consumers that only need repeated Fock builds should avoid treating it as a
large-system production ERI store.
The flattened pair index is `(p - 1) * n + q`, exposed as
`gaussian_coulomb_pair_index(p, q, n)`.

## Shared EGOI and stationary-Fock corrections

The shared matrix-level correction layer provides small dense Hamiltonian
utilities for EGOI density-density corrections and stationary-Fock one-body
corrections. These routines are basis-agnostic: they operate on an orthonormal
working-basis one-body matrix `H`, a two-index density-density interaction
matrix `V`, target orbitals `Qtarget`, and an exact target pair-space Coulomb
matrix.

`egoi_density_density_correction` constructs a symmetric `ΔV` so the target
orbital pair products reproduce the requested exact pair-space Coulomb matrix,
using the smooth SVD regularization shared with the CR2 diagnostic prototype.
`density_density_restricted_fock` uses the repo density-density convention
`H + Diagonal(V * diag(D)) - 0.5 .* (D .* V)`, including the IDA-style
exchange-like term from the full projected density matrix `D`.
`stationary_fock_one_body_correction` QR-orthonormalizes the occupied target
columns in the Euclidean working-basis metric and constructs a symmetric `Δh`
that cancels the occupied-virtual Fock residual. This layer intentionally does
not expose a generalized metric-overlap API; final correction-stage working
bases are assumed orthonormal.

`ordinary_cartesian_projected_gaussian_target` and
`ordinary_cartesian_egoi_stationary_correction` are convenience adapters for
ordinary QW operator payloads. They use `gto_overlap_matrix` to project Gaussian
target columns, normalize those projected columns before correction, report the
raw projected Gram/column norms and normalized Gram for projection-quality
checks, `gaussian_coulomb_pair_matrix` to build the dense exact Gaussian target,
`assembled_one_body_hamiltonian` for the branch one-body matrix, and the operator
payload's stored density-density interaction. The result is a matrix-level
`HamiltonianCorrectionResult`, not a new `OrdinaryCartesianOperators3D` payload.

Large or cancellation-driven `Δh`/`ΔV` values are diagnostic red flags, not
validation by themselves. EGOI product matrices and their SVD scale with the
working-basis dimension times the target-pair count; dense Gaussian exact
targets remain `N^4` small-reference utilities rather than production
large-system ERI machinery.

## Hydrogenic core corrections

`apply_ordinary_cartesian_corrections` is a post-assembly correction for
`OrdinaryCartesianOperators3D`. The public path uses the projector one-body
reference correction to shift the lowest hydrogenic core eigenvalue to
`-Z^2/2`. ESOI is explicit opt-in through
`HydrogenicCoreProjectorCorrectionSpec(; include_esoi=true)` and calibrates the
same `1s^2` Coulomb scalar to `5Z/8`.

Because these are post-assembly matrix corrections, the returned operators keep
the total matrices authoritative and drop invalid decomposition sidecars:
`kinetic_one_body === nothing`, `nuclear_one_body_by_center === nothing`, and
`nuclear_term_storage == :total_only`. Internal diagnostic modes such as
`:local_exact` are not part of the public correction surface.

For branch or counterpoise calculations, use
`ordinary_cartesian_corrected_branch`. It assembles one branch one-body matrix
with explicit `nuclear_charges` or the charges stored on the operator payload,
applies one or more
`HydrogenicCoreBranchCorrectionSpec`s sequentially, and returns corrected
matrices rather than a new operator payload. The branch surface default
`orbital_selector = :localized_lowest` chooses a center-local subspace by
nearest carried nucleus and calibrates the projector shift on a center-isolated
reference branch by default. For example, a full dimer application branch
`[Z, Z]` calibrates the nucleus-A correction on `[Z, 0]` and the nucleus-B
correction on `[0, Z]`, then applies those projector deltas to the full branch.
Use `reference_nuclear_charges` only as an explicit override for debug or
embedding studies; an explicit reference must still carry `Z` at the corrected
center. Fragment branches should include corrections only for nuclei present in
that branch, so an atom-A branch `[Z, 0]` should not carry a nucleus-B
correction. `orbital_selector = :global_lowest` remains an explicit
debug/reference selector for single-correction calls. Multi-correction calls
require localized selectors and reject duplicate localized center indices.
Branch diagnostics report `branch_nuclear_charges`, `correction_count`,
`overlap_error`, optional `corrected_center_indices`, and a tuple of
per-correction diagnostics in `corrections`; the matrix deltas are available as
`one_body_delta` and `interaction_delta`.

The intended counterpoise pattern is to build one operator payload with
`nuclear_term_storage = :by_center`, then reuse it for the full branch and each
fragment branch. Ordinary bond-aligned basis/operator packets store
`nuclear_charges` alongside `nuclei`; omitted operator-construction charges use
those stored basis charges, and branch correction requires either explicit
branch charges or stored operator charges. For molecular Gaussian supplements,
use a finite `max_width` when the supplement is meant to remain a local/core
correction rather than a wide diffuse completion. For atomic QW residual
routes on the full product grid, `:mwg` is the preferred
matched-width residual interaction treatment; `:ggt_nearest` is retained as
fallback/debug. On the bond-aligned diatomic
molecular path, residual directions are constructed by supplement-owner group
and exported with atom-local residual labels/owner metadata; `:mwg` likewise
uses those exported centers and finite matched widths.

```julia
operators = ordinary_cartesian_qiu_white_operators(
    basis,
    supplement;
    nuclear_term_storage = :by_center,
    interaction_treatment = :mwg,
)
spec_a = HydrogenicCoreBranchCorrectionSpec(; Z = Z, nucleus = nuclei[1])
spec_b = HydrogenicCoreBranchCorrectionSpec(; Z = Z, nucleus = nuclei[2])

full = ordinary_cartesian_corrected_branch(
    operators;
    corrections = [spec_a, spec_b],
)
atom_a = ordinary_cartesian_corrected_branch(
    operators;
    nuclear_charges = [Z, 0.0],
    corrections = spec_a,
)
atom_b = ordinary_cartesian_corrected_branch(
    operators;
    nuclear_charges = [0.0, Z],
    corrections = spec_b,
)
```

```@docs
HydrogenicCoreProjectorCorrectionSpec
HydrogenicCoreBranchCorrectionSpec
OrdinaryCartesianCorrectionResult
OrdinaryCartesianBranchCorrectionResult
apply_ordinary_cartesian_corrections
ordinary_cartesian_corrected_branch
```

## Expert QW geometry and supplement construction

Use the documented geometry and supplement restrictions of each constructor.

```@docs
LegacyBondAlignedDiatomicGaussianSupplement
LegacyBondAlignedHeteronuclearGaussianSupplement
bond_aligned_homonuclear_qw_basis
bond_aligned_heteronuclear_qw_basis
assembled_one_body_hamiltonian
```

## Experimental chain and square geometry

These producer-side geometries remain experimental, not general molecular workflows.

```@docs
BondAlignedHomonuclearChainQWBasis3D
AxisAlignedHomonuclearSquareLatticeQWBasis3D
bond_aligned_homonuclear_chain_qw_basis
axis_aligned_homonuclear_square_lattice_qw_basis
```

## Expert atomic nesting and legacy profile

Full-parent and legacy-profile construction are separate expert routes,
not replacements for the standard PQS base facade. They give a nested basis
with its matrices, but no function of the library makes a Hamiltonian from it.

```@docs
build_one_center_atomic_full_parent_shell_sequence
one_center_atomic_full_parent_fixed_block
build_one_center_atomic_legacy_profile_shell_sequence
one_center_atomic_legacy_profile_fixed_block
```

## Expert compatibility diagnostic

This existing diagnostic carrier retains its compatibility classification
and separate future namespace decision.

```@docs
QWRGResidualSpaceDiagnostics
```

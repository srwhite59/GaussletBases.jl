# Projected q-shells (PQS)

Projected q-shells (PQS) are a Cartesian terminal-basis construction for
localized gausslet Hamiltonians. New users should still begin with the
[radial workflow](../tutorials/first_radial_workflow.md); this page is the
smallest current entrance to the bounded molecular PQS route.

## Geometry and workflow

| Geometry | Basis and operators | Transfer and availability |
|---|---|---|
| Origin-centered atom; equal-label/equal-charge z-axis diatomic | Public PQS or White-Lindsey base Hamiltonian; separate Gaussian-supplemented facade uses IDA and MWG | Existing Cartesian GTO overlap/import on a working or supplemented basis; available in v0.2.1 |
| Ordered finite open collinear nuclei | Public expert PQS working basis and complete IDA operators; Gaussian supplementation uses MWG for residual-containing blocks | Raw GTO overlap/import on the actual basis; collinear entrances and supplemented overload require development `main` |
| Uniform compact sliced H chain | Separate sliced approximation with one transverse function per slice; compact operators | `sliced_hydrogen_chain` is in v0.2.1; not the collinear PQS working-basis or transfer route |
| Centered planar H4 rectangle | Private matched PQS/White-Lindsey development fixtures with a shared parent; supplemented IDA/MWG checks | Signed probe projections are tested; no public general planar or arbitrary-position constructor |

Check parent spacing and extent (including diffuse tails), retained-space
capture and supplement selection, operator approximations (finite Coulomb
expansion, IDA and MWG), and solver convergence separately. A converged
solver or a successful finite-basis construction does not check the others.
These routes do not imply arbitrary rotations of a finite Cartesian grid.

## PQS and White-Lindsey shells

Both methods start from the same mapped three-dimensional parent basis and the
same physical assignment of parent rows to cores, shells, and slabs. They
differ in how each shell's retained functions are formed.

White-Lindsey shells use face, edge, and corner products of one-dimensional
contractions. PQS instead forms a filled source box, selects its boundary
product modes, restricts those modes to the rows owned by the physical shell,
and applies a symmetric Lowdin orthogonalization only within that shell.

The detailed constructions are documented in:

- [Cartesian PQS and IDA overview](../algorithms/cartesian_ida_overview.md)
- [PQS shell construction](../algorithms/pqs_shell_construction.md)
- [IDA Hamiltonian and counterpoise](../algorithms/ida_hamiltonian_and_counterpoise.md)

## Supported public construction

The public base-Hamiltonian facade currently accepts positive-charge,
origin-centered one-center atoms and equal-label/equal-charge homonuclear
diatomics with distinct centers on the Cartesian z axis. It constructs an
unsupplemented, uncorrected localized-IDA Hamiltonian; it does not run a solver.

This PQS-only H2+ construction uses the scientific local order `q = 4`:

```julia
using GaussletBases

system = (;
    atom_symbols = ["H", "H"],
    nuclear_charges = [1.0, 1.0],
    atom_locations = [(0.0, 0.0, -1.0), (0.0, 0.0, 1.0)],
    nup = 1,
    ndn = 0,
)
basis = (;
    q = 4,
    core_spacing = 0.6,
    xmax_parallel = 3.0,
    xmax_transverse = 2.0,
    tail_spacing = 2.8,
    nesting = :pqs,
)
ham = cartesian_base_hamiltonian(system; basis = basis)
h1 = one_body_hamiltonian(ham)
Vee = ham.electron_electron_ida
E_nn = nuclear_repulsion(ham)
```

Here `Vee` is the matrix called ``V_{ee}`` on the algorithm pages. The snippet
only constructs operator data; `h1`, `Vee`, and `E_nn` are not solver results.
For PQS, `q = ns`, so this is the PQS half of Example 39's matched `ns = 4`
fixture with identical physical and extent inputs. White-Lindsey instead uses
`q = ns - 2`.

[`examples/39_pqs_h2plus.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/39_pqs_h2plus.jl)
builds a small H2+ case with nuclei at `z = -1,+1` bohr. The PQS and
White-Lindsey calculations share every physical input and differ only in the
`nesting` choice. The example checks the stored geometry and one-electron
sector, the common 293-function dimension, finite symmetric one-body and IDA
interaction matrices, nuclear repulsion, and the lowest-eigenpair residual.

Run it from a checkout after instantiating the project:

```bash
julia --project=. examples/39_pqs_h2plus.jl
```

The printed one-body energies are a bounded construction smoke, not basis
convergence or publication evidence. SCF and correlated solvers, Gaussian
supplements, parent residual functions, screening, and paper-scale campaigns
remain consumer or external workflows.

## Expert finite collinear systems

This section requires development `main`, not the v0.2.1 tag.
`cartesian_collinear_working_basis(z, Z; ...)` accepts strictly ordered z-axis
positions and positive nuclear charges, subject to the existing mapping's
validity limits. Electrons remain three-dimensional; boundaries are finite/open.
Without `q`, all construction controls remain explicit; for example:

```julia
expansion = coulomb_gaussian_expansion()
z, Z = [-2.4, 0.0, 2.4], ones(3)
working = cartesian_collinear_working_basis(z, Z;
    core_spacing=0.6, transverse_spacing=0.45,
    padding_parallel=3.0, padding_transverse=6.0, core_side=3,
    angular_reference_count=5, outer_face_count=9,
    tail_spacing=2.8, angular_resolution_scale=1.4, expansion)
operators = cartesian_collinear_operators(working, z, Z; expansion)
```

This small construction returns complete `one_body` and `electron_electron_ida`
matrices plus `nuclear_repulsion`, not a reweightable/artifact Hamiltonian.
The opaque working handle supports existing GTO overlap and raw orbital import.
Check parent padding/spacing and retention separately. A scaled-q ladder
changes both; it is not an independent variation of the two. Angular reference
count is not a constant source q; outer count applies to both slab-face axes
and must fit each face. Truncation can introduce transverse asymmetry. These
controls are a tested fixture, not chemical accuracy or long-chain scaling
claims. Dense operators remain quadratic; no solver or periodic extension is
included. The compact sliced-chain approximation remains a separate capability.

For hydrogen, the scientific-q entrance resolves the standard source recipe:

```julia
q_z, q_Z = [-1.8, 0.0, 1.8], ones(3)
q_expansion = coulomb_gaussian_expansion()
q_working = cartesian_collinear_working_basis(q_z, q_Z; q=5, expansion=q_expansion)
```

Integer `q >= 3` sets both spacings to `1.2/(q-1)` bohr for odd `q` and
`1.2/q` for even `q`, odd core width to `q` (odd) or `q+1` (even), angular reference to `q`, and angular scale to 1.4.
Shell transverse orders are exactly `(q,q)`; longitudinal order remains the
existing all-nucleus selector's result, including its lower-band-limited
fallbacks. This is not a guarantee that both angular-band criteria succeed.
Tail spacing defaults to 2.8 and both paddings to 10 bohr. Outer-face count
starts at `q` but is a separate convergence control for both in-plane axes;
it must fit the source intervals. Padding, tail spacing and outer count may
be supplied explicitly. Neither these defaults nor successful construction
certifies diffuse convergence.
Supplying **both** spacings selects a fixed-parent comparison, not a standard
scaled-q ladder. Explicit core/reference/scale values must match the recipe.
Scientific q currently requires unit charges; mixed positive charges retain
the fully explicit expert entrance. Mapping rejection is unchanged.

### Gaussian-supplemented collinear systems

Continue the q-based example with a validated external orbital `packet`
whose Gaussian probes are centered on exactly the nuclei in `q_z`, at
`x = y = 0`. For a bundle on disk, load it with
`read_external_cartesian_gto_packet("state.toml")`. Use the same working
basis, nuclei and expansion as above:

```julia
system = cartesian_residual_gto_mwg_system(q_working, q_z, q_Z;
    supplement=packet.probes, expansion=q_expansion)
ham = system.hamiltonian
raw = import_external_gto_orbitals(system, packet)
```

The supplied ordered positions and positive charges define the potential and
candidate ownership independently of the construction geometry. Each candidate
must lie exactly on one supplied nucleus; contracted candidates are supported.
The result retains the actual terminal-plus-residual basis for cross overlaps
and raw import. `ham` contains complete `one_body`, `electron_electron_ida` and
`nuclear_repulsion`, not electron-sector, artifact or reweighting operations.
The existing atom/diatomic constructor keeps its `CartesianIDAHamiltonian` return.

The standard `residual_occupation_cutoff=1e-8` controls owner-local selection;
its Float64 value must be finite and nonnegative. Explicit `1e-10` selects more
tightly, while `1e-6` remains available for deliberate comparisons. These choices
do not change merge, metric or reference-recovery tolerances. Lower cutoffs must
still pass those checks; they do not guarantee a rank or accurate capture.
Nuclear contributions are accumulated without per-center final matrices.
Base IDA is unchanged; residual-containing interactions use integral-normalized
moment-matched Gaussians (MWG), not exact four-index Coulomb integrals. Raw import
does not clean up a determinant or repair capture loss. Small primitive tests
do not establish diffuse-space convergence or H-chain accuracy; converge the
supplement and parent/retained spaces for scientific calculations.
The private matched-rectangle fixture uses `1e-6` explicitly, not the
public collinear default.

For ordinary non-injected terminal bases, selected residual functions are
formed directly from the parent stencils and contracted Gaussians, including
Gaussian content outside the finite parent. Twice-reprojection and symmetric
Lowdin normalization precede checks on a fixed sequence of positive quadrature
grids and an enlarged tail region. If the rank, the overlap or the comparison of
the grids fails, the construction stops. It also stops if it would need more than
16 GiB of memory; the keyword `memory_limit_gib` raises this limit.
Owner selection and its cutoff are unchanged. Matrix-only and injected routes
retain their separate contracts. Different finalizers need not return bitwise
identical coefficients; exact one-body comparisons must represent the same
functions, including any changed base-space projection. This does not authorize
rotating an old IDA interaction array. These checks cost extra construction time
and do not establish full-HF accuracy, diffuse convergence, or Coulomb-expansion
accuracy; the existing finite expansion and MWG approximation remain in use.

## Matched H2+ comparison

[`examples/41_pqs_h2plus_table1.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/41_pqs_h2plus_table1.jl)
is the slower fixed public comparison intended for release validation. It
reconstructs one `21 x 21 x 29` parent and matched `1285`-function PQS and
White-Lindsey terminal spaces at the declared Table I parameters. The returned
rows report parent-state capture, electronic and total energies, contraction
error, and error relative to a caller-supplied independent total energy.

Run it explicitly when validating a candidate release:

```bash
julia --project=. examples/41_pqs_h2plus_table1.jl /tmp/pqs_h2plus_table1.tsv
```

The comparison fixes its construction parameters and exposes no scan or staged
producer objects. Its cross-platform acceptance uses declared physical
tolerances rather than raw-byte equality.

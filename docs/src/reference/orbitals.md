# Orbitals from elsewhere

How to bring orbitals into a gausslet basis, from Gaussians or from another gausslet basis.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples on this page continue one another.

## Overlaps

Two bases for helium, and their overlaps with the Gaussians of a set. Both bases have the same spacing at the nucleus, 0.3 bohr, so that the larger one
holds the orbitals of the smaller one. Without `core_spacing` the library takes 0.15 bohr for q = 5.

```jldoctest orbitals
julia> using GaussletBases, LinearAlgebra

julia> nuclei = (; atom_symbols = ["He"], nuclear_charges = [2.0], atom_locations = [(0.0, 0.0, 0.0)],
                   nup = 1, ndn = 1);

julia> helium(q) = cartesian_residual_gto_mwg_system(nuclei; basis = (; q, core_spacing = 0.3, radius = 6.0),
                                                     supplement = (; basis_by_center = ["cc-pVTZ"], lmax = 0));

julia> small, large = helium(3), helium(5);

julia> gaussians = legacy_atomic_gaussian_supplement("He", "cc-pVTZ"; lmax = 0);

julia> S = gto_overlap_matrix(small, gaussians);                  # a column for each Gaussian

julia> sum(abs2, S[:, 2:3]; dims = 1) ≈ [1 1]                     # the basis holds the two wide ones completely
true

julia> cross_overlap(large, small) ≈ cross_overlap(small, large)'        # a row for each function of the first
true
```

```@docs
gto_overlap_matrix
cross_overlap
```

## From PySCF

The manual page [Orbitals from PySCF](../manual/external_cartesian_gto_transfer.md) shows the whole way.

The fingerprints are hashes of the exact numbers in a file. They tell whether two files are the same, not whether a file is right. A wrong order or
normalization of the Gaussians shows in the overlap `S_GG`, which the import computes again. An exchange of directions that is the same in all shells of a
single atom, such as `d_xy` for `d_xz`, does not show there.

Orbitals in Gaussians from any other source go the same way. Write down the Gaussians, their overlap matrix, the coefficients and the numbers of
electrons. Here two electrons are in one normalized Gaussian:

```jldoctest orbitals
julia> shape = CartesianGaussianShellOrbitalRepresentation3D("1s", (0, 0, 0), (0.0, 0.0, 0.0), [0.6669], [1.0],
                                                             :axiswise_normalized_cartesian_gaussian);

julia> gaussian = CartesianGaussianShellSupplementRepresentation3D(:one_gaussian, [shape], (;));

julia> overlap = ones(1, 1);

julia> packet = ExternalGTOOrbitalPacket(gaussian, overlap,
                                         ExternalGTOOrbitalSpinBlock(:restricted, ones(1, 1), [2.0]));

julia> import_external_gto_orbitals(small, packet).alpha.orbital_captures ≈ [1]
true

julia> external_gto_ordering_fingerprint(gaussian; ao_labels = packet.ao_labels) == packet.ordering_fingerprint
true

julia> external_gto_overlap_fingerprint(overlap .+ 1e-15) == packet.S_GG_fingerprint       # rounding changes it
false
```

```@docs
read_external_cartesian_gto_packet
import_external_gto_orbitals
closest_external_gto_determinant
ExternalGTOOrbitalPacket
ExternalGTOOrbitalSpinBlock
ExternalGTOOrbitalImportResult
ExternalGTOOrbitalSpinImport
external_gto_ordering_fingerprint
external_gto_overlap_fingerprint
```

## From one Cartesian basis to another

Orbitals of a small basis are a good start for a calculation in a larger one, or at the next distance between the atoms. The section
[Orbitals from another basis](@ref) of the manual has an example. Both bases may come from `cartesian_base_working_basis`,
`cartesian_residual_gto_mwg_system` or `cartesian_collinear_working_basis`. For an atom on a full lattice made with
[`ordinary_cartesian_qiu_white_operators`](@ref) pass `basis_representation(operators)`.

```jldoctest orbitals
julia> orbital = eigvecs(Symmetric(one_body_hamiltonian(small.hamiltonian)))[:, 1];        # 1s of He⁺

julia> moved = transfer_orbitals(orbital, small, large);

julia> moved.diagnostics.kept_norm ≈ 1                            # nothing is lost
true

julia> c = normalize(moved.coefficients);                         # a single orbital comes back as it is projected

julia> isapprox(dot(c, one_body_hamiltonian(large.hamiltonian), c), -2; atol = 1e-3)       # the exact energy is -2 Ha
true

julia> projector = basis_projector(small, large);                 # for several sets of orbitals

julia> transfer_orbitals(orbital, projector).coefficients ≈ projector.matrix * orbital ≈ moved.coefficients
true
```

```@docs
basis_projector
transfer_orbitals
CartesianBasisRepresentation3D
CartesianBasisMetadata3D
```

## From radial functions to Cartesian Gaussians

An atomic orbital in radial functions is fitted by Gaussians. These can then be added to a Cartesian basis or projected onto it.

```jldoctest orbitals
julia> radial = build_basis(RadialBasisSpec(:G10; rmax = 12.0, mapping = AsinhMapping(c = 0.05, s = 0.2)));

julia> grid = radial_quadrature(radial);

julia> h = kinetic_matrix(radial, grid) + nuclear_matrix(radial, grid; Z = 2.0);

julia> exponents = [0.2 * 2.5^k for k in 0:8];

julia> fit = fit_radial_ylm_to_solid_harmonic_gto(radial, eigvecs(Symmetric(h))[:, 1], exponents; l = 0);

julia> adapter = radial_ylm_fit_cartesian_gto_adapter(fit);

julia> projected = project_radial_ylm_gto_adapter_to_cartesian(small, adapter).cartesian_coefficients;

julia> abs(dot(orbital, normalize(projected[:, 1]))) > 0.9999     # almost the 1s orbital of the smaller basis
true
```

```@docs
fit_radial_ylm_to_solid_harmonic_gto
radial_ylm_fit_cartesian_gto_adapter
project_radial_ylm_gto_adapter_to_cartesian
```

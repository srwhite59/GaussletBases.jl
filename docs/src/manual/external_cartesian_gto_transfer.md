# Orbitals from PySCF

[PySCF](https://pyscf.org) and GaussletBases can work together: PySCF finds the Hartree–Fock orbitals of a molecule in a Gaussian basis
set, and GaussletBases expresses them in its own basis. Such orbitals are a good start for a correlated method, and they show how much
of a known state your basis can describe.

## An example: H₂

**1. Hartree–Fock in PySCF.** Save the result in a checkpoint file:

```python
from pyscf import gto, scf

molecule = gto.M(atom="H 0 0 -0.7; H 0 0 0.7", unit="Bohr", basis="cc-pVQZ")
hartree_fock = scf.RHF(molecule)
hartree_fock.chkfile = "h2.chk"
print(hartree_fock.kernel())            # -1.1334590336 Ha
```

**2. Write the orbitals to a file for Julia.** The script belongs to GaussletBases. Julia says where it is:

```
using GaussletBases
joinpath(pkgdir(GaussletBases), "bin", "export_pyscf_cartesian_gto.py")
```

It reads the checkpoint and runs no calculation. Write its path in place of SCRIPT:

```bash
python SCRIPT --checkpoint h2.chk --output h2.toml
```

This makes two files that belong together, `h2.toml` with the description and `h2.f64` with the numbers.

**3. Read them into a gausslet basis.** The nuclei and the numbers of electrons must be the same as in PySCF. Take care, because
`import_external_gto_orbitals` only warns if PySCF had a nucleus where the basis has none of this charge, and it does not know the
numbers of electrons. `closest_external_gto_determinant` below checks both and stops:

```julia-repl
julia> using GaussletBases, LinearAlgebra

julia> nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
                   atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1);

julia> basis = (; q = 5);

julia> gaussians = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1);

julia> molecule = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = gaussians);

julia> packet = read_external_cartesian_gto_packet("h2.toml");

julia> projected = import_external_gto_orbitals(molecule, packet);

julia> projected.alpha.orbital_captures
1-element Vector{Float64}:
 0.9999958402218007
```

The orbital keeps 99.9996 percent of its density: 0.000008 of the two electrons are lost, because this basis cannot describe the rest.

`projected.alpha.imported_coefficients` holds the plain projection, one orbital in each column. Its columns are a little shorter than 1.
Most programs want orthonormal orbitals. This call returns the nearest ones:

```julia-repl
julia> start = closest_external_gto_determinant(molecule, packet;
                                                minimum_gram_eigenvalue = 0.999);

julia> c = start.alpha.coefficients[:, 1];

julia> h = one_body_hamiltonian(molecule.hamiltonian);

julia> V = molecule.hamiltonian.electron_electron_ida;

julia> 2dot(c, h, c) + dot(c .^ 2, V, c .^ 2) + nuclear_repulsion(molecule.hamiltonian)
-1.133165410049097
```

Hartree–Fock in the gausslet basis itself gives −1.1332476 Ha, only 0.08 mHa lower. So this is a good starting point.

`minimum_gram_eigenvalue` is your own condition: if some combination of the orbitals keeps less than this part of its density, the call
stops. The basis is then too coarse or its box too small for these orbitals, and making them orthonormal would only hide that.

## What you get

| Field | Content |
| :--- | :--- |
| `projected.alpha.imported_coefficients` | the projected orbitals: C = S C₀, with the overlaps S of your functions and PySCF's |
| `projected.alpha.orbital_captures` | the part of each orbital that the basis keeps |
| `projected.alpha.worst_orbital_capture` | the same for the worst combination of the orbitals |
| `projected.alpha.density_trace_loss` | how many electrons are lost |
| `start.alpha.coefficients` | the nearest orthonormal orbitals |
| `start.alpha.maximum_principal_angle_radians` | the largest angle by which they were turned |

With different orbitals for the two spins, `alpha` holds those with spin up and `beta` those with spin down. Otherwise `beta` is `nothing`.

`gto_overlap_matrix(molecule, packet.probes)` gives S itself. With it you can bring in other orbitals too, as long as they are made from
Gaussians: [`CartesianGaussianShellSupplementRepresentation3D`](@ref) describes any set of Gaussians.

## What works and what does not

- Real orbitals from ordinary Hartree–Fock for a molecule: RHF, or UHF with separate orbitals for the two spins.
- Restricted open-shell orbitals (ROHF), also with fractions of electrons, only for their density, as [`neutral_atom_screening`](@ref) needs it.
- No complex or spinor orbitals (GHF), no periodic systems and no effective core potentials. The script refuses them.
- **The file cannot show that the orbitals come from a different calculation**, such as density-functional theory or a changed Hamiltonian. You have to
  know that.
- `closest_external_gto_determinant` wants occupations of 2, or of 1 for each spin. Orbitals with other occupations can be projected, but no single
  determinant belongs to them.

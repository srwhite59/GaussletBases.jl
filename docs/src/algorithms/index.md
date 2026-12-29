# How it works

These pages explain how the bases and their matrices are made, with the formulas. You do not need them to use the library. You do if you want to change a
construction or make a new one.

**The present constructions**

- [How a Cartesian basis is built](cartesian_ida_overview.md): the whole way from a row of gausslets to V, in short
- [The shells](pqs_shell_construction.md): how the lattice around the nuclei is divided and contracted
- [Residual Gaussians](residual_gaussian_extension.md): how Gaussians are added
- [The Hamiltonian](ida_hamiltonian_and_counterpoise.md): what h and V mean, and one atom in the basis of a molecule
- [Matrices from one-dimensional tables](cartesian_low_dimensional_operator_assembly.md)
- [Radial functions and their integrals](radial_interval_sampled_build_and_extents.md)
- [The exchange matrix of an atom](atomic_ida_exchange_angular_sectors.md)

**Older constructions.** The library still contains them, and comments in the code name their steps. For new work use the ones above.

- [The construction of Qiu and White](qiu_white_residual_gaussian_route.md): residual Gaussians on a full lattice
- [Faces of a shell](cartesian_nested_face_construction.md)
- [Nested bases for one atom](cartesian_nested_atomic_nonrecursive_route.md)
- [Nested bases for two atoms: the boxes](cartesian_nested_diatomic_box_policy.md)
- [Nested bases for two atoms: end caps and panels](cartesian_nested_endcap_panel_shared_shell.md)
- [Maps for two atoms](cartesian_nested_diatomic_coordinate_distortion.md)

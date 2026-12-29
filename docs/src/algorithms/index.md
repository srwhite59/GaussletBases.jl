# Algorithms

These pages describe how the bases and the matrices are built, step by step. A page gives the input, the steps, the
formulas, what must hold at the end, and the functions that do it. If the code does something else than the page says,
the page says so.

A comment in the code can name a step of a page:

```julia
# Alg QW-RG step 4: Define residual Gaussians by orthogonalizing 3D GTOs
# to the full 3D gausslet space.
# See docs/src/algorithms/qiu_white_residual_gaussian_route.md.
```

## Current pages

- [Cartesian PQS and IDA overview](cartesian_ida_overview.md)
- [Cartesian low-dimensional operator assembly](cartesian_low_dimensional_operator_assembly.md)
- [PQS shell construction](pqs_shell_construction.md)
- [Residual-Gaussian extension](residual_gaussian_extension.md)
- [IDA Hamiltonian and counterpoise](ida_hamiltonian_and_counterpoise.md)
- [Qiu-White residual-Gaussian route](qiu_white_residual_gaussian_route.md)
- [Atomic IDA exchange angular-sector rule](atomic_ida_exchange_angular_sectors.md)
- [1D distorted-gausslet PGDG refinement hierarchy](distorted_gausslet_pgdg_refinement_hierarchy.md)
- [Cartesian nested face construction](cartesian_nested_face_construction.md)
- [Cartesian nested atomic nonrecursive route](cartesian_nested_atomic_nonrecursive_route.md)
- [Cartesian nested diatomic box policy](cartesian_nested_diatomic_box_policy.md)
- [Cartesian nested endcap/panel shared-shell route](cartesian_nested_endcap_panel_shared_shell.md)
- [Cartesian nested diatomic coordinate distortion](cartesian_nested_diatomic_coordinate_distortion.md)
- [Radial interval-sampled build and extents](radial_interval_sampled_build_and_extents.md)

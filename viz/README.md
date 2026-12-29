# Pictures of a basis

Three small programs draw the points at which the functions of a basis sit:

- `showpoints2d.jl` makes a picture file;
- `showpoints3d.jl` opens a window with the points in space, which you can turn with the mouse;
- `showpath3d.jl` does the same for a line that joins points, for example the order of the functions in a calculation.

They have packages of their own. Install these once, from the folder of the repository:

```bash
julia --project=viz -e 'using Pkg; Pkg.instantiate()'
```

## From a basis to a picture

This program writes the centers of a basis for H₂ to two files, one for space and one for the plane y = 0:

```julia
using GaussletBases

nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
            atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1)
basis = (; q = 5, core_spacing = 0.3, xmax_parallel = 10.7, xmax_transverse = 10.0)
gaussians = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1)
molecule = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = gaussians)

places, gausslets = centers(molecule), gausslet_range(molecule)       # one place in each row, in bohr
group(i) = i in gausslets ? "gausslet_product" : "residual_gaussian"

open("h2_points.dat", "w") do file
    for i in axes(places, 1)
        println(file, join(places[i, :], " "), " point function ", group(i), " 1 ", i)
    end
    for (name, (x, y, z)) in zip("AB", nuclei.atom_locations)
        println(file, x, " ", y, " ", z, " nucleus H nucleus 1 ", name)
    end
end

open("h2_plane.dat", "w") do file
    println(file, "# projection_axes = z x")
    println(file, "# total_count = ", size(places, 1), "\n# selected_count = ", count(y -> abs(y) < 0.05, places[:, 2]))
    for (number, name) in enumerate(["gausslet_product", "residual_gaussian"])
        println(file, "# dataset ", number, " role=point group_kind=", name, " label=", name)
        for i in axes(places, 1)
            group(i) == name && abs(places[i, 2]) < 0.05 && println(file, places[i, 3], " ", places[i, 1])
        end
        println(file, "@")
    end
    println(file, "# dataset 3 role=nucleus group_kind=nucleus label=A")
    foreach(((x, y, z),) -> println(file, z, " ", x), nuclei.atom_locations)
    println(file, "@")
end
```

Then draw them:

```bash
julia --project=viz viz/showpoints2d.jl h2_plane.dat h2_plane.png "H2, plane y = 0"
julia --project=viz viz/showpoints3d.jl h2_points.dat "H2"
```

`julia --project=viz viz/showpoints3d.jl --describe h2_points.dat` only prints what is in the file and opens no window.

## The files

All files are plain text, and all lengths are in bohr. A word in a file must not contain spaces.

**Points in space**, for `showpoints3d.jl` and `showpath3d.jl`. Each line is one point with eight entries:

    x y z role kind group_kind group_id label

`role` is `point` or `nucleus`. `group_kind` decides the color and the symbol. Known names are `gausslet_product`, `residual_gaussian`,
`nucleus`, `left_child`, `right_child`, `shared_shell_layer` and `shared_midpoint_slab`. Any other name gives gray points. `kind`, the
number `group_id` and `label` are for your own notes.

A file can also hold boxes, each on one line, and paths. A path begins with a line of its own, has three numbers on each following line,
and ends with `@`:

    # box label=lattice group_kind=parent_box group_id=1 x_range=-10:10 y_range=-10:10 z_range=-10.7:10.7
    # path label=order group_kind=ordering_path group_id=1
    0.0 0.0 -0.7
    0.0 0.0 0.7
    @

`showpath3d.jl` draws the first path and the nuclei.

**Points in a plane**, for `showpoints2d.jl`. The points stand in groups. Each group begins with a line like this one, has two numbers
on each following line, and ends with `@`:

    # dataset 1 role=point group_kind=gausslet_product label=gausslets

The picture calls the nuclei H if their groups have the labels A, or A and B. With another label it calls them "nuclei".

The line `# projection_axes = z x` names the axes, the horizontal one first. The picture also shows how many of all functions lie in the
plane, if the lines `# selected_count = …` and `# total_count = …` say so. Under the title stands `bond=z, plane: y=0.0`. For another
plane write the lines `# bond_axis = …`, `# plane_axis = …` and `# plane_value = …`.

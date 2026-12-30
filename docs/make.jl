# Builds the website: julia --project=docs docs/make.jl
# On GitHub, `deploydocs` publishes `main` under /dev/ and every version tag under
# its own number. The highest version is also /stable/. A branch is only built.
using Documenter
using GaussletBases

makedocs(
    sitename = "GaussletBases.jl",
    modules = [GaussletBases],
    checkdocs = :none,
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://srwhite59.github.io/GaussletBases.jl/stable/",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "First steps" => "first_steps.md",
        "Manual" => [
            "Atoms" => "manual/atoms.md",
            "Angular gausslets" => "manual/angular_gausslets.md",
            "Molecules and chains" => "manual/molecules.md",
            "Hartree screening" => "manual/reference_density_hartree_screening.md",
            "The pair correction" => "manual/pair_correction.md",
            "Orbitals from PySCF" => "manual/external_cartesian_gto_transfer.md",
        ],
        "The papers" => "papers.md",
        "Corrections to the papers" => "errata.md",
        "Examples" => "examples.md",
        "How it works" => [
            "Overview" => "algorithms/index.md",
            "Radial functions and their integrals" => "algorithms/radial_interval_sampled_build_and_extents.md",
            "The exchange matrix of an atom" => "algorithms/atomic_ida_exchange_angular_sectors.md",
            "How a Cartesian basis is built" => "algorithms/cartesian_ida_overview.md",
            "The shells" => "algorithms/pqs_shell_construction.md",
            "Residual Gaussians" => "algorithms/residual_gaussian_extension.md",
            "Matrices from one-dimensional tables" => "algorithms/cartesian_low_dimensional_operator_assembly.md",
            "The Hamiltonian" => "algorithms/ida_hamiltonian_and_counterpoise.md",
            hide("Faces of a shell" => "algorithms/cartesian_nested_face_construction.md"),
            hide("Nested bases for one atom" => "algorithms/cartesian_nested_atomic_nonrecursive_route.md"),
            hide("Nested bases for two atoms: the boxes" => "algorithms/cartesian_nested_diatomic_box_policy.md"),
            hide("Nested bases for two atoms: end caps and panels" => "algorithms/cartesian_nested_endcap_panel_shared_shell.md"),
            hide("Maps for two atoms" => "algorithms/cartesian_nested_diatomic_coordinate_distortion.md"),
            hide("The construction of Qiu and White" => "algorithms/qiu_white_residual_gaussian_route.md"),
        ],
        "Reference" => [
            "All names" => "reference/index.md",
            "Functions in one dimension" => "reference/one_dimension.md",
            "Atoms" => "reference/atoms.md",
            "Angular gausslets" => "reference/angular_gausslets.md",
            "Molecules and chains" => "reference/molecules.md",
            "The repulsion V" => "reference/interaction.md",
            "Orbitals" => "reference/orbitals.md",
            "Corrections" => "reference/corrections.md",
            "Files" => "reference/files.md",
            "Older functions" => "reference/older.md",
        ],
        "For developers" => [
            "Overview" => "developer/index.md",
            "How the code is organized" => "developer/code_organization.md",
            "Numerical lessons" => "developer/numerical_lessons.md",
            hide("Shells and the final basis" => "developer/notes/shells_and_final_basis.md"),
            hide("Residual Gaussians" => "developer/notes/residual_gaussians.md"),
            hide("Reference densities" => "developer/notes/reference_densities.md"),
            hide("Files" => "developer/notes/file_formats.md"),
        ],
    ],
)

deploydocs(
    repo = "github.com/srwhite59/GaussletBases.jl.git",
    devbranch = "main",
    versions = ["stable" => "v^", "v#.#", "dev" => "dev"],
)

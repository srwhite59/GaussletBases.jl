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
        "Manual" => [
            "Overview" => "manual/index.md",
            "First radial workflow" => "tutorials/first_radial_workflow.md",
            "Recommended atomic setup" => "howto/recommended_atomic_setup.md",
            "Projected q-shells (PQS)" => "manual/projected_q_shells.md",
            "Reference-density Hartree screening" => "manual/reference_density_hartree_screening.md",
            "External Cartesian GTO transfer" => "manual/external_cartesian_gto_transfer.md",
        ],
        "Algorithms" => [
            "Overview" => "algorithms/index.md",
            "Cartesian PQS and IDA overview" => "algorithms/cartesian_ida_overview.md",
            "PQS shell construction" => "algorithms/pqs_shell_construction.md",
            "IDA Hamiltonian and counterpoise" => "algorithms/ida_hamiltonian_and_counterpoise.md",
        ],
        "Examples" => "examples/index.md",
        "Reference" => "reference/index.md",
        "For developers" => [
            "Overview" => "developer/index.md",
            "How the code is organized" => "developer/code_organization.md",
            "Numerical lessons" => "developer/numerical_lessons.md",
            hide("Shells and the final basis" => "developer/notes/shells_and_final_basis.md"),
            hide("Residual Gaussians" => "developer/notes/residual_gaussians.md"),
            hide("Reference densities" => "developer/notes/reference_densities.md"),
            hide("Files" => "developer/notes/file_formats.md"),
        ],
        hide("Qiu-White residual-Gaussian route" => "algorithms/qiu_white_residual_gaussian_route.md"),
        hide("Cartesian low-dimensional operator assembly" => "algorithms/cartesian_low_dimensional_operator_assembly.md"),
        hide("Residual-Gaussian extension" => "algorithms/residual_gaussian_extension.md"),
        hide("Atomic IDA exchange angular-sector rule" => "algorithms/atomic_ida_exchange_angular_sectors.md"),
        hide("1D distorted-gausslet PGDG refinement hierarchy" => "algorithms/distorted_gausslet_pgdg_refinement_hierarchy.md"),
        hide("Cartesian nested face construction" => "algorithms/cartesian_nested_face_construction.md"),
        hide("Cartesian nested atomic nonrecursive route" => "algorithms/cartesian_nested_atomic_nonrecursive_route.md"),
        hide("Cartesian nested diatomic box policy" => "algorithms/cartesian_nested_diatomic_box_policy.md"),
        hide("Cartesian nested endcap/panel shared-shell route" => "algorithms/cartesian_nested_endcap_panel_shared_shell.md"),
        hide("Cartesian nested diatomic coordinate distortion" => "algorithms/cartesian_nested_diatomic_coordinate_distortion.md"),
        hide("Radial interval-sampled build and extents" => "algorithms/radial_interval_sampled_build_and_extents.md"),
        hide("Visualization utilities" => "howto/visualization.md"),
        hide("Current atomic branch" => "explanations/current_atomic_branch.md"),
        hide("Angular research track" => "explanations/angular_research_track.md"),
        hide("Current ordinary branch" => "explanations/current_ordinary_branch.md"),
        hide("Example guide" => "howto/example_guide.md"),
        hide("Bases and mappings" => "reference/bases_and_mappings.md"),
        hide("Operators and diagnostics" => "reference/operators_and_diagnostics.md"),
        hide("Atomic and ordinary workflows" => "reference/atomic_and_ordinary.md"),
        hide("Export layer" => "reference/export.md"),
    ],
)

deploydocs(
    repo = "github.com/srwhite59/GaussletBases.jl.git",
    devbranch = "main",
    versions = ["stable" => "v^", "v#.#", "dev" => "dev"],
)

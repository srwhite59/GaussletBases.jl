# For developers

These pages are for people and agents who change the library. The [manual](../index.md) is for those who use it.

| Document | What it says |
| :--- | :--- |
| [Goals](https://github.com/srwhite59/GaussletBases.jl/blob/main/GOALS.md) | what the library is for, and what belongs in it |
| [Rules](https://github.com/srwhite59/GaussletBases.jl/blob/main/AGENTS.md) | how a change is made, checked and released |
| [How the code is organized](code_organization.md) | a map of the source, the words it uses, and where to change what |
| [Numerical lessons](numerical_lessons.md) | what can go wrong with the numbers, and why the rules say what they say |
| [Changelog](https://github.com/srwhite59/GaussletBases.jl/blob/main/CHANGELOG.md) | what changed from version to version, and which numbers moved |

Four notes explain parts of the code that have no comments yet. Each one goes when its comments are written.

- [Shells and the final basis](notes/shells_and_final_basis.md): how a box around the nuclei becomes a set of nested gausslets.
- [Residual Gaussians](notes/residual_gaussians.md): how atomic Gaussians are added to a nested basis.
- [Reference densities](notes/reference_densities.md): how the density of an atom is stored and fitted for Hartree screening.
- [Files](notes/file_formats.md): what the files hold that the library writes and reads.

## The tests

This runs the whole suite:

    GAUSSLETBASES_SLOW_TESTS=1 julia --project=. -e 'using Pkg; Pkg.test()'

Without the first variable, the longer cases of `core`, `misc`, `ida`, `radial`, `cartesian`, `examples`, `published_atoms` and
`published_molecules` are left out, and a message says so. To run some of the groups, name them:

    GAUSSLETBASES_TEST_GROUPS=core,radial julia --project=. -e 'using Pkg; Pkg.test()'

| Group | What it tests | Seconds |
| :--- | :--- | :--- |
| `core` | functions of one variable, maps, integrals of Gaussians, the Gaussian sum for 1/r | 52 |
| `radial` | radial gausslets and their matrices | 115 |
| `ida` | atoms in spherical harmonics, Hartree–Fock, files, hydrogen chains | 89 |
| `angular_public` | the public calls for angular gausslets | 46 |
| `cartesian` | nested bases, their Hamiltonians, residual Gaussians, orbitals from PySCF | 276 |
| `misc` | the choice of residual Gaussians, the Gaussian basis sets, how objects print, the pair correction and its atoms | 183 |
| `docs` | the reference lists every public name. The programs in the README, the manual and the descriptions run and print the numbers in the text | 190 |
| `examples` | the example programs run | 227 |
| `pqs_release` | energies of H₂⁺ from the paper on projected q-shells | 66 |
| `screening_release` | the correction of Hartree screening, for a made-up density | 10 |
| `angular` | everything about angular gausslets | 250 |
| `published_atoms` | the numbers of the four papers on atoms, and the atoms of the pair correction. The Hartree–Fock limits of open shells are longer cases | 437 |
| `published_molecules` | the numbers of the three papers on molecules and chains, and bases for LiH and Be₂. C₂ and Be₂ are longer cases | 660 |

The times are for a Mac Studio with Julia 1.13.6, with the longer cases and with compilation. GitHub needs two to five times as
long. It runs every group for each branch, without the longer cases. Once a week it runs everything, with the newest Julia
(`published_atoms` with the oldest one that the library supports).

The Python programs (the export from PySCF and `diatomic.py`) have their own tests, which take about three minutes. They need PySCF, h5py and basis-set-exchange:

    python test/python_programs.py

GitHub runs them for each branch, too.

## Working on the source

The installation takes about a minute, because it makes the usual calls once and keeps their compiled code
(`src/precompile_workload.jl`). So the first molecule of a program takes 8 seconds instead of 32. In a working copy whose source
changes often this minute comes back after every change. Switch it off there with a file `LocalPreferences.toml`:

    [GaussletBases]
    precompile_workload = false

It must stand next to the `Project.toml` of the environment that you start Julia with: in the folder of the library for
`--project=.`, or in the folder of your own program.

## Working on the pages and descriptions

- Every program in the README, on a page of the manual and in a description must run, by itself or after the pages before it in the menu.
  The group `docs` runs them all, except those on the page about PySCF. If a program on a page prints a number, the text gives it, and
  the test compares the two.
- Julia's Markdown reads underscores in running text as italics, and GitHub does not. So names and formulas stand in backticks, or have a
  backslash before each underscore.
- In a table write `:---` under the heads. With `---` Julia moves the columns to the right.
- The lines of a list item after the first one must be indented as far as its text.
- Program lines of more than 95 characters do not fit on the website.

## Older documents

Until December 2026 the library kept its design notes, logs and plans here. Git still has them, for example at the commit
[`ca45967`](https://github.com/srwhite59/GaussletBases.jl/tree/ca45967b2/docs).

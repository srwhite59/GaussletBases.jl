# The goals of GaussletBases

*Set by Steven White on December 28, 2026. The rules for work on the library are in `AGENTS.md`.*

**GaussletBases.jl is the home of gausslet bases: every construction that has proved itself, the Hamiltonians that go with it, and the corrections that make small bases accurate.**

1. **For whom.** Steven White's research, his agents, and anyone who wants to get going with gausslets, above all to do something new. A quantum chemist gets from the installation to a useful energy without help.
2. **What belongs in it.** Everything tied to the bases: the functions, the bases for atoms and molecules, their Hamiltonians, Hartree screening, Hartree–Fock matching and the on-site pair correction. A new development is tried outside and comes in when it has proved itself.
3. **What does not.** HF-DMRG, and methods far beyond Hartree–Fock such as full CI, coupled cluster and DMRG. They get Hamiltonians ready to use. The library's own solvers stay small, for a construction or a test: Hartree–Fock and two electrons.
4. **Which molecules.** In the end general molecules, with nuclei anywhere. Today it does atoms and nuclei on a line, but not even water. The papers have made much smaller bases useful, step by step: with projected q-shells, screening, Hartree–Fock matching and the pair correction. The next step may be the generalized gausslets. Other agents develop such steps, and the library takes in each one that succeeds. Cr₂ remains a goal of its own.
5. **Pieces for new ideas.** Every basis gives its user the positions, the integrals w, the values at chosen points, the overlaps with Gaussians, and the parts of its Hamiltonian.
6. **Right numbers.** No wrong number without a message. Every error found is repaired, tests guard the published numbers, a small errata page corrects published papers, and each new paper names the release it used.
7. **High quality without bloat.** One way to do each thing. An old way leaves when its replacement works. A second agent checks every change. The library keeps up with new versions of Julia.

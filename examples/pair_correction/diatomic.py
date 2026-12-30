"""CCSD(T) for a closed-shell diatomic molecule in gausslets, with the on-site pair correction from its atoms.

    python diatomic.py Li H 3.015 --q 3 --folder lih

Hartree-Fock calculations with Gaussians (PySCF) for the molecule and its atoms come first. Then diatomic.jl makes the corrected Hamiltonian in gausslets.
At last PySCF computes the correlation energy with and without the correction: MP2 in all functions, and CCSD(T) in the natural orbitals of MP2
with the largest occupations. With --pairs, Julia also prints the pair energies, and with --only-pairs the program stops after them.

The bond length is in bohr. The molecule must be a closed shell of two atoms from H to Ne. Needs PySCF, h5py, basis-set-exchange and Julia with GaussletBases.
The files of an earlier run in the same folder are replaced.
"""
import argparse
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
from pyscf import ao2mo, cc, gto, scf
from pyscf.scf import atom_hf

here = Path(__file__).resolve().parent
exporter = here.parents[1] / "bin" / "export_pyscf_cartesian_gto.py"
sets = {"H": "cc-pV6Z", "He": "cc-pV6Z", "Be": "cc-pV6Z"} | {symbol: "cc-pV5Z" for symbol in ("Li", "B", "C", "N", "O", "F", "Ne")}
# The unpaired electrons, all with spin up, and the p orbitals of the electrons with spin up and with spin down. The pair energies of the atoms belong to these states.
unpaired = {"H": 1, "He": 0, "Li": 1, "Be": 0, "B": 1, "C": 2, "N": 3, "O": 2, "F": 1, "Ne": 0}
p_orbitals = {"B": ("z", ""), "C": ("xy", ""), "N": ("xyz", ""), "O": ("xyz", "z"), "F": ("xyz", "xy")}


def large(symbol, highest=4):
    """The Gaussians of the set, each by itself, up to g functions, and for each angular momentum one that reaches farther out."""
    shells = [shell for shell in gto.uncontract(gto.basis.load(sets[symbol], symbol)) if shell[0] <= highest]
    for l in sorted({shell[0] for shell in shells}):
        exponents = sorted({shell[1][0] for shell in shells if shell[0] == l})
        shells.append([l, [exponents[0] ** 2 / exponents[1] if len(exponents) > 1 else exponents[0] / 3, 1.0]])
    return shells


def save(name, folder, mol, energy, levels, orbitals, occupations, kind="Hartree-Fock energy"):
    for ending in (".toml", ".f64"):                 # the two files that the exporter writes, from an earlier run
        (folder / (name + ending)).unlink(missing_ok=True)
    with tempfile.TemporaryDirectory() as scratch:
        checkpoint = scratch + "/scf.chk"
        scf.chkfile.dump_scf(mol, checkpoint, energy, levels, orbitals, occupations)
        subprocess.run([sys.executable, exporter, "--checkpoint", checkpoint, "--output", folder / (name + ".toml")], check=True)
    print(f"{name}: {kind} {energy:.8f} Ha", flush=True)


def solve(name, folder, method, occupied=None, **molecule):
    field = method(gto.M(unit="Bohr", verbose=0, **molecule))
    field.conv_tol = 1e-11
    if occupied:
        field.irrep_nelec = occupied
    field.kernel(field.get_init_guess(key="1e") if molecule.get("charge") else None)
    if not field.converged:
        sys.exit(f"Hartree-Fock for {name} did not converge")
    save(name, folder, field.mol, field.e_tot, field.mo_energy, field.mo_coeff, field.mo_occ)


def references(folder, symbols, distance):
    solve("molecule", folder, scf.RHF, atom=[[symbols[0], (0, 0, -distance / 2)], [symbols[1], (0, 0, distance / 2)]], basis={s: large(s) for s in symbols})
    for symbol in set(symbols):
        small = [shell for shell in gto.basis.load(sets[symbol], symbol) if shell[0] < 2]           # the Gaussians that the gausslets get, too
        neutral = dict(atom=[[symbol, (0, 0, 0)]], basis={symbol: small}, spin=unpaired[symbol])
        if symbol in p_orbitals:                                                                # an average over all directions, so that its density is a sphere
            atom = gto.M(verbose=0, **neutral)
            save(symbol + "_neutral", folder, atom, *atom_hf.get_atm_nrhf(atom)[symbol], kind="energy of the average over all directions")
        else:
            solve(symbol + "_neutral", folder, scf.ROHF, **neutral)
        if symbol == "H":                                                                       # a hydrogen atom has no pair, so the pair of the ion counts
            solve("H_reference", folder, scf.RHF, atom=[["H", (0, 0, 0)]], charge=-1, basis={"H": [[0, [0.00012 * 1.75**k, 1.0]] for k in range(43)]})
        else:
            method = scf.UHF if unpaired[symbol] else scf.RHF
            kinds = {"x": "B3u", "y": "B2u", "z": "B1u"}
            occupied = {kinds[axis]: tuple(int(axis in spin) for spin in p_orbitals[symbol]) for axis in "xyz"} if symbol in p_orbitals else None
            solve(symbol + "_reference", folder, method, occupied, atom=[[symbol, (0, 0, 0)]], spin=unpaired[symbol], basis={symbol: large(symbol, 2)},
                  symmetry="D2h" if occupied else False)


def pair_densities(left, right):
    """The products of two sets of orbitals on each function, as a matrix (functions, pairs)."""
    return np.einsum("ki,ka->kia", left, right, optimize=True).reshape(len(left), -1)


def hartree_fock(h, V, constant, orbitals):
    """Restricted Hartree-Fock with a repulsion that is a matrix: (ij|kl) = V[i, k] if i = j and k = l."""
    P, errors, focks, energy = 2 * orbitals @ orbitals.T, [], [], 0.0
    for _ in range(100):
        F = h + np.diag(V @ np.diag(P)) - 0.5 * V * P
        last, energy = energy, 0.5 * np.sum(P * (h + F)) + constant
        errors, focks = (errors + [F @ P - P @ F])[-8:], (focks + [F])[-8:]
        if abs(energy - last) < 1e-11 and np.abs(errors[-1]).max() < 1e-8:
            return energy, *np.linalg.eigh(F)
        n = len(errors)
        B = np.zeros((n + 1, n + 1))
        B[:n, :n] = [[np.sum(a * b) for a in errors] for b in errors]
        B[n, :n] = B[:n, n] = 1.0
        weights = np.linalg.lstsq(B, np.eye(n + 1)[n], rcond=None)[0][:n]
        C = np.linalg.eigh(sum(w * f for w, f in zip(weights, focks)))[1][:, :orbitals.shape[1]]
        P = 2 * C @ C.T
    sys.exit("Hartree-Fock in the gausslets did not converge")


def mp2(V, levels, occupied, virtual):
    """The MP2 energy and the density matrix of the virtual orbitals."""
    no, nv = occupied.shape[1], virtual.shape[1]
    products = pair_densities(occupied, virtual)
    integrals = (products.T @ (V @ products)).reshape(no, nv, no, nv)
    gap = levels[:no, None] - levels[None, no:]
    energy, density = 0.0, np.zeros((nv, nv))
    for i in range(no):
        for j in range(no):
            K = integrals[i, :, j, :]
            T = K / (gap[i][:, None] + gap[j][None, :])
            energy += np.sum(T * (2 * K - K.T))
            density += 2 * T @ (2 * T - T.T).T
    return energy, (density + density.T) / 2


def correlation(h, V, constant, start, orbitals):
    """Hartree-Fock and MP2 in all functions, and CCSD(T) in `orbitals` orbitals plus the MP2 energy that those leave out."""
    reference, levels, C = hartree_fock(h, V, constant, start)
    no = start.shape[1]
    full, density = mp2(V, levels, C[:, :no], C[:, no:])
    occupations, rotation = np.linalg.eigh(density)
    virtual = C[:, no:] @ rotation[:, ::-1][:, : orbitals - no]
    chosen = np.hstack([C[:, :no], virtual])
    F = virtual.T @ ((C * levels) @ C.T) @ virtual
    e, U = np.linalg.eigh(F)
    small, _ = mp2(V, np.concatenate([levels[:no], e]), C[:, :no], virtual @ U)
    n = chosen.shape[1]
    row, column = np.tril_indices(n)
    products = chosen[:, row] * chosen[:, column]
    molecule = gto.M(verbose=0)
    molecule.nelectron, molecule.incore_anyway = 2 * no, True
    field = scf.RHF(molecule)
    field.get_hcore, field.get_ovlp = lambda *_: chosen.T @ h @ chosen, lambda *_: np.eye(n)
    field._eri = ao2mo.restore(8, products.T @ (V @ products), n)
    field.energy_nuc, field.conv_tol = lambda *_: constant, 1e-11
    field.kernel(np.diag([2.0] * no + [0.0] * (n - no)))
    solver = cc.CCSD(field)
    solver.conv_tol, solver.max_cycle = 1e-9, 200
    solver.kernel()
    if not (field.converged and solver.converged):
        sys.exit("coupled cluster did not converge")
    return reference, full, solver.e_corr, solver.ccsd_t(), full - small


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("first")
    parser.add_argument("second")
    parser.add_argument("distance", type=float, help="in bohr")
    parser.add_argument("--q", type=int, default=3, help="size of the shells: a larger q is a better basis")
    parser.add_argument("--orbitals", type=int, default=160, help="how many orbitals CCSD(T) gets")
    parser.add_argument("--folder", type=Path, default=Path("diatomic"))
    parser.add_argument("--pairs", action="store_true", help="also compute the energy of each pair of electrons")
    parser.add_argument("--only-pairs", action="store_true", help="stop after the energies of the pairs, before coupled cluster")
    parser.add_argument("--julia", default="julia", help='the command for Julia, such as "julia +1.13"')
    options = parser.parse_args()
    symbols = [options.first, options.second]
    for symbol in symbols:
        if symbol not in sets:
            parser.error(f"{symbol} is not one of the atoms from H to Ne")
    electrons = sum(gto.charge(symbol) for symbol in symbols)
    if electrons % 2:
        parser.error(f"{symbols[0]}{symbols[1]} has {electrons} electrons, but the molecule must be a closed shell")
    occupied = electrons // 2
    if not options.only_pairs and options.orbitals <= occupied:
        parser.error(f"--orbitals {options.orbitals}: coupled cluster needs more than the {occupied} occupied orbitals")
    options.folder.mkdir(parents=True, exist_ok=True)
    references(options.folder, symbols, options.distance)
    project = [] if "JULIA_PROJECT" in os.environ else ["--project"]
    pairs = options.pairs or options.only_pairs
    print("Julia makes h, V and the corrected V, which takes minutes", flush=True)
    subprocess.run([*shlex.split(options.julia), *project, here / "diatomic.jl", options.folder, str(options.q), *symbols, str(options.distance), *["pairs"] * pairs], check=True)
    if options.only_pairs:
        return
    with h5py.File(options.folder / f"hamiltonian_q{options.q}.jld2") as file:
        h, V, W, C = (np.array(file[name]).T for name in ("h", "V", "W", "orbitals"))         # Julia stores the columns first
        constant = float(file["constant"][()])
    orbitals = min(options.orbitals, len(h))
    print(f"energies in Ha, CCSD(T) in {orbitals} of {len(h)} orbitals", flush=True)
    print("                          Hartree-Fock   correlation: MP2     CCSD    + (T)   + MP2 left out       CCSD(T) energy")
    for name, repulsion in (("without the correction", V), ("with the correction", W)):
        reference, full, singles_doubles, triples, rest = correlation(h, repulsion, constant, C, orbitals)
        print(f"{name:24s} {reference:14.6f} {full:18.6f} {singles_doubles:11.6f} {triples:9.6f} {rest:12.6f} {reference + singles_doubles + triples + rest:19.6f}", flush=True)
    print("Compare the last column only: the correction also lowers the energy of electrons that stay in their Hartree-Fock orbitals.")


if __name__ == "__main__":
    main()

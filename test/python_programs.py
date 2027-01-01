"""Tests of the Python programs: python test/python_programs.py

They need PySCF, h5py, basis-set-exchange, and Julia with the packages of this folder installed. The variable JULIA can name another command for Julia.
The energies come from the manual, page "The on-site pair correction".
"""
import importlib.util
import json
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy
from pyscf import gto, scf

root = Path(__file__).resolve().parents[1]
exporter = root / "bin" / "export_pyscf_cartesian_gto.py"
diatomic = root / "examples" / "pair_correction" / "diatomic.py"
julia = os.environ.get("JULIA", "julia")
points = numpy.array([[0.3, -0.2, 0.5], [-0.7, 0.4, 0.1], [0.2, 0.9, -0.6], [1.1, 0.5, 0.8]])

# Prints what is in the files: the nuclei, the electrons, the energy, and for each spin the occupations, the orbital energies and the orbitals at `points`.
# It computes the orbitals from the Gaussians as docs/src/developer/notes/file_formats.md describes them.
read_files = """
using GaussletBases
points = [%s]
norm1(l, a) = (2a / pi)^(1 / 4) * (4a)^(l / 2) / sqrt(prod(1:2:2l-1; init = 1))
function value(gaussian, r)
    d = r .- gaussian.center
    sum(c * prod(norm1.(gaussian.angular_powers, a)) * exp(-a * sum(abs2, d)) for (a, c) in zip(gaussian.exponents, gaussian.coefficients)) * prod(d .^ gaussian.angular_powers)
end
for path in ARGS
    packet = read_external_cartesian_gto_packet(path)
    file = packet.provenance.external_cartesian_gto
    at_points = [value(gaussian, r) for r in points, gaussian in packet.probes.orbitals]
    spins = [[spin.occupations, spin.energies, vec(permutedims(at_points * spin.coefficients))] for spin in (packet.alpha, packet.beta) if !isnothing(spin)]
    println("read ", (splitext(basename(path))[1], file.electron_count, file.energy, file.nuclear_charges, vec(permutedims(file.nuclear_positions)), spins))
end
""" % ", ".join(f"({x}, {y}, {z})" for x, y, z in points)


def run(*command, ok=True):
    result = subprocess.run([str(part) for part in command], capture_output=True, text=True, env=os.environ | {"JULIA_PROJECT": str(root)})
    if ok != (result.returncode == 0):
        raise AssertionError(f"exit code {result.returncode} of {command}\n{result.stdout}\n{result.stderr}")
    return result.stdout + result.stderr


def load(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    program = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(program)
    return program


class WithFolder(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.folder = Path(scratch.name)


class Exporter(WithFolder):
    def calculate(self, method, **molecule):
        field = method(gto.M(unit="Bohr", verbose=0, **molecule))
        field.chkfile, field.conv_tol = str(self.folder / "scf.chk"), 1e-11
        field.kernel()
        self.assertTrue(field.converged)
        return field

    def export(self, *options, name="out", ok=True):
        return run(sys.executable, exporter, "--checkpoint", self.folder / "scf.chk", "--output", self.folder / f"{name}.toml", *options, ok=ok)

    def files(self):
        return {path.name: path.read_bytes() for path in self.folder.iterdir() if path.suffix != ".chk"}

    def test_julia_reads_every_kind(self):
        """Julia finds the orbitals that PySCF had, in molecules along no axis. The reader itself also compares all overlaps of the Gaussians."""
        expected = {}
        water = "O 0.1 0.2 -0.1; H 1.5 1.1 0.4; H -1.1 1.4 -0.9"
        for name, method, molecule in [
            ("rhf", scf.RHF, dict(atom=water, basis="cc-pvtz")),
            ("cartesian", scf.RHF, dict(atom=water, basis="cc-pvdz", cart=True)),
            ("uhf", scf.UHF, dict(atom="N 0.1 0.2 0.3; H 1.2 -0.9 1.4", basis="cc-pvtz", spin=2)),
            ("restricted_open", scf.ROHF, dict(atom="O 0.1 0.2 0.3; H 1.2 -0.9 1.4", basis="cc-pvtz", spin=1)),
            ("alpha_only", scf.UHF, dict(atom="H 0 0 0", basis="cc-pvdz", spin=1)),
        ]:
            field = self.calculate(method, **molecule)
            self.export(name=name)
            values, spins = field.mol.eval_gto("GTOval", points), []
            unrestricted = method is scf.UHF
            for occupations, energies, orbitals in zip(field.mo_occ, field.mo_energy, field.mo_coeff) if unrestricted else [(field.mo_occ, field.mo_energy, field.mo_coeff)]:
                occupied = occupations > 0
                if occupied.any():
                    spins.append([occupations[occupied], energies[occupied], (values @ orbitals[:, occupied]).ravel()])
            expected[name] = (field.mol.nelectron, field.e_tot, field.mol.atom_charges().tolist(), field.mol.atom_coords().ravel().tolist(), spins)
        output = run(*shlex.split(julia), "--startup-file=no", "-e", read_files, *[self.folder / f"{name}.toml" for name in expected])
        read = [json.loads("[" + line[6:-1] + "]") for line in output.splitlines() if line.startswith("read ")]
        self.assertEqual([name for name, *_ in read], list(expected))
        for name, *numbers, spins in read:
            with self.subTest(name):
                self.assertEqual(tuple(numbers), expected[name][:4])
                self.assertEqual(len(spins), len(expected[name][4]))
                for ours, theirs in zip(spins, expected[name][4]):
                    for a, b in zip(ours, theirs):
                        numpy.testing.assert_allclose(a, b, rtol=0, atol=1e-10)

    def test_old_files(self):
        """Files of an earlier export stay, also after a failed one, unless --replace is given."""
        self.calculate(scf.RHF, atom="He 0 0 0", basis="cc-pvdz")
        self.export()
        old = self.files()
        self.assertEqual(sorted(old), ["out.f64", "out.toml"])
        self.assertIn("--replace", self.export(ok=False))
        self.assertEqual(self.files(), old)
        self.calculate(scf.RHF, atom="Na 0 0 0; H 0 0 3.5", basis="lanl2dz", ecp="lanl2dz")
        self.assertIn("pseudopotential", self.export("--replace", ok=False))
        self.assertEqual(self.files(), old)
        self.calculate(scf.RHF, atom="He 0 0 0", basis="cc-pvtz")
        for checkpoint in ("out.f64", "OUT.f64"):                          # the same file on a disk that does not tell the two names apart
            if (self.folder / checkpoint).exists():
                self.assertIn("overwrite the checkpoint", run(sys.executable, exporter, "--checkpoint", self.folder / checkpoint,
                                                              "--output", self.folder / "out.toml", "--replace", ok=False))
        program = load(exporter)
        arguments = [str(exporter), "--checkpoint", str(self.folder / "scf.chk"), "--output", str(self.folder / "out.toml"), "--replace"]
        with mock.patch.object(sys, "argv", arguments), mock.patch.object(program, "write_manifest", side_effect=OSError("the disk is full")):
            self.assertRaises(OSError, program.main)
        self.assertEqual(self.files(), old)
        self.export("--replace")
        new = self.files()
        self.assertEqual(sorted(new), sorted(old))
        self.assertTrue(all(new[name] != old[name] for name in old))

        # An interruption before or after each of the steps leaves two files that belong together, or none.
        replace = os.replace
        for before in ({}, old):
            for stop in range(1, 3 + bool(before)):
                for late in (False, True):
                    for name in new:
                        (self.folder / name).unlink(missing_ok=True)
                    for name, data in before.items():
                        (self.folder / name).write_bytes(data)
                    steps = []
                    def interrupted(source, target):
                        steps.append(target)
                        if len(steps) != stop or late:
                            replace(source, target)
                        if len(steps) == stop:
                            raise KeyboardInterrupt
                    with mock.patch.object(sys, "argv", arguments), mock.patch.object(program.os, "replace", side_effect=interrupted):
                        self.assertRaises(KeyboardInterrupt, program.main)
                    self.assertIn(self.files(), (before, new))


class Diatomic(WithFolder):
    def energies(self, *arguments):
        output = run(sys.executable, diatomic, *arguments, "--folder", self.folder, "--julia", julia)
        return output, [float(line.split()[-1]) for line in output.splitlines() if line.startswith(("without the correction", "with the correction"))]

    def test_lithium_hydride(self):
        output, energies = self.energies("Li", "H", "3.015", "--q", "3", "--pairs")
        self.assertEqual([round(energy, 5) for energy in energies], [-8.06392, -8.07034])                # the exact energy is -8.07055
        self.assertIn("498 functions, strengths 2.43; 4.874.", output)

    def test_hydrogen_pairs(self):
        for name in ("molecule", "H_neutral", "H_reference"):                                            # files of an earlier run are replaced
            for ending in (".toml", ".f64"):
                (self.folder / (name + ending)).write_text("old")
        output, energies = self.energies("H", "H", "1.4", "--q", "3", "--only-pairs")
        self.assertEqual(energies, [])
        pairs = [float(line.split("opposite spins")[1].split()[0]) for line in output.splitlines() if "opposite spins" in line]
        self.assertEqual(len(pairs), 2)
        for pair, error in zip(pairs, (0.44, -1.01)):                                                    # the table for H2 in the manual
            self.assertAlmostEqual(pair, -40.846 + error, delta=0.0055)

    def test_atoms_with_p_electrons(self):
        """The neutral atom is a sphere, and the reference has its p electrons along the axes that the table of the program names."""
        program, atoms = load(diatomic), {}

        def keep(name, folder, mol, energy, levels, orbitals, occupations, kind=None):
            spins = zip(orbitals, occupations) if numpy.ndim(occupations) == 2 else [(orbitals, numpy.asarray(occupations) / 2)] * 2
            atoms[name] = mol, [C * n @ C.T for C, n in spins]

        solve = program.solve
        with mock.patch.object(program, "save", keep), mock.patch.object(
                program, "solve", lambda name, *rest, **molecule: name == "molecule" or solve(name, *rest, **molecule)):
            program.references(self.folder, ("B", "C"), 2.0)
            program.references(self.folder, ("N", "O"), 2.0)
            program.references(self.folder, ("F", "Ne"), 2.0)
        for symbol in "BCNOF":
            with self.subTest(symbol):
                mol, (up, down) = atoms[symbol + "_neutral"]
                self.assertAlmostEqual(numpy.sum((up + down) * mol.intor("int1e_ovlp")), gto.charge(symbol), places=8)
                squares = [numpy.sum((up + down) * mol.intor("int1e_rr").reshape(3, 3, mol.nao, mol.nao)[k, k]) for k in range(3)]
                numpy.testing.assert_allclose(squares, squares[0], rtol=1e-8)
                mol, spins = atoms[symbol + "_reference"]
                for density, named in zip(spins, program.p_orbitals[symbol]):
                    electrons = numpy.sum(density * mol.intor("int1e_ovlp"), axis=1)
                    along = [electrons[mol.search_ao_label(f" [0-9]+p{axis}")].sum() for axis in "xyz"]
                    numpy.testing.assert_allclose(along, [axis in named for axis in "xyz"], atol=1e-8)

    def test_refusals(self):
        self.assertIn("closed shell", run(sys.executable, diatomic, "Li", "He", "3.0", ok=False))
        self.assertIn("not one of the atoms", run(sys.executable, diatomic, "Na", "H", "3.0", ok=False))


if __name__ == "__main__":
    unittest.main(verbosity=2)

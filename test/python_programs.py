"""Tests of the Python programs: python test/python_programs.py

They need PySCF, h5py, basis-set-exchange, and Julia with the packages of this folder installed. The variable JULIA can name another command for Julia.
The energies come from the manual, page "The on-site pair correction".
"""
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from pyscf import gto, scf

root = Path(__file__).resolve().parents[1]
exporter = root / "bin" / "export_pyscf_cartesian_gto.py"
diatomic = root / "examples" / "pair_correction" / "diatomic.py"
julia = os.environ.get("JULIA", "julia")


def run(*command, ok=True):
    result = subprocess.run([str(part) for part in command], capture_output=True, text=True, env=os.environ | {"JULIA_PROJECT": str(root)})
    if ok != (result.returncode == 0):
        raise AssertionError(f"exit code {result.returncode} of {command}\n{result.stdout}\n{result.stderr}")
    return result.stdout + result.stderr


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
        return field

    def export(self, *options, name="out", ok=True):
        return run(sys.executable, exporter, "--checkpoint", self.folder / "scf.chk", "--output", self.folder / f"{name}.toml", *options, ok=ok)

    def files(self):
        return {path.name: path.read_bytes() for path in self.folder.iterdir() if path.suffix != ".chk"}

    def test_julia_reads_every_kind(self):
        """The reader in Julia computes all overlaps of the Gaussians itself and compares them, and the orthogonality of the orbitals."""
        expected = []
        for name, method, molecule in [
            ("rhf", scf.RHF, dict(atom="F 0 0 -0.9; H 0 0 0.8", basis="cc-pvtz")),
            ("cartesian", scf.RHF, dict(atom="F 0 0 -0.9; H 0 0 0.8", basis="cc-pvdz", cart=True)),
            ("uhf", scf.UHF, dict(atom="N 0.1 0.2 0.3", basis="cc-pvtz", spin=3)),
            ("restricted_open", scf.ROHF, dict(atom="Li 0 0 0.5", basis="cc-pvtz", spin=1)),
            ("alpha_only", scf.UHF, dict(atom="H 0 0 0", basis="cc-pvdz", spin=1)),
        ]:
            field = self.calculate(method, **molecule)
            self.export(name=name)
            expected.append((name, field.mol.nelectron, field.e_tot))
        script = """using GaussletBases
            for path in ARGS
                file = read_external_cartesian_gto_packet(path).provenance.external_cartesian_gto
                println("read ", splitext(basename(path))[1], " ", file.electron_count, " ", file.energy)
            end"""
        output = run(*shlex.split(julia), "--startup-file=no", "-e", script, *[self.folder / f"{name}.toml" for name, *_ in expected])
        read = [line.split()[1:] for line in output.splitlines() if line.startswith("read ")]
        self.assertEqual([(name, int(count), float(energy)) for name, count, energy in read], expected)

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
        self.export("--replace")
        new = self.files()
        self.assertEqual(sorted(new), sorted(old))
        self.assertTrue(all(new[name] != old[name] for name in old))


class Diatomic(WithFolder):
    def energies(self, *arguments):
        output = run(sys.executable, diatomic, *arguments, "--folder", self.folder, "--julia", julia)
        return output, [float(line.split()[-1]) for line in output.splitlines() if line.startswith(("without the correction", "with the correction"))]

    def test_lithium_hydride(self):
        output, energies = self.energies("Li", "H", "3.015", "--q", "3", "--pairs")
        self.assertEqual([round(energy, 5) for energy in energies], [-8.06392, -8.07034])                # the exact energy is -8.07055
        self.assertIn("498 functions, strengths 2.43; 4.874.", output)

    def test_hydrogen_pairs(self):
        output, energies = self.energies("H", "H", "1.4", "--q", "3", "--only-pairs")
        self.assertEqual(energies, [])
        pairs = [float(line.split("opposite spins")[1].split()[0]) for line in output.splitlines() if "opposite spins" in line]
        self.assertEqual(len(pairs), 2)
        for pair, error in zip(pairs, (0.44, -1.01)):                                                    # the table for H2 in the manual
            self.assertAlmostEqual(pair, -40.846 + error, delta=0.0055)

    def test_refusals(self):
        self.assertIn("closed shell", run(sys.executable, diatomic, "Li", "He", "3.0", ok=False))
        self.assertIn("not one of the atoms", run(sys.executable, diatomic, "Na", "H", "3.0", ok=False))


if __name__ == "__main__":
    unittest.main(verbosity=2)

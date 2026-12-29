# Makes the files in this folder: Hartree-Fock calculations in PySCF, written by bin/export_pyscf_cartesian_gto.py.
# Run it here with a Python that has PySCF: python make.py
import subprocess
import sys
import tempfile
from pathlib import Path

from pyscf import gto, scf

here = Path(__file__).resolve().parent
exporter = here.parents[2] / "bin" / "export_pyscf_cartesian_gto.py"
published = (here.parents[1] / "published" / "hartree_screening.jl").read_text()
helium = "\n".join(line for line in published.split('"""')[1].split("#BASIS SET: H end")[0].splitlines() if not line.startswith("#"))


def s_and_p(name, symbol):
    return [shell for shell in gto.basis.load(name, symbol) if shell[0] < 2]


triple = {"Li": s_and_p("cc-pvtz", "Li"), "H": s_and_p("cc-pvtz", "H")}
calculations = {
    "lih": (scf.RHF, "Li 0 0 -1.5075; H 0 0 1.5075", 0, triple),
    "li": (scf.UHF, "Li 0 0 0", 1, triple),
    "li_atom": (scf.ROHF, "Li 0 0 0", 1, triple),
    "h_atom": (scf.UHF, "H 0 0 0", 1, triple),
    "h_minus": (scf.RHF, "H 0 0 0", 0, {"H": [[0, [0.002 * 2.6**i, 1.0]] for i in range(12)]}),
    "he": (scf.RHF, "He 0 0 0", 0, {"He": gto.basis.parse(helium)}),
    "ne": (scf.RHF, "Ne 0 0 0", 0, {"Ne": s_and_p("cc-pv6z", "Ne")}),
}
for name, (method, atoms, spin, basis) in calculations.items():
    field = method(gto.M(atom=atoms, unit="Bohr", spin=spin, charge=-1 if name == "h_minus" else 0, basis=basis, verbose=0))
    field.conv_tol = 1e-13
    for old in here.glob(name + ".*"):
        old.unlink()
    with tempfile.TemporaryDirectory() as folder:
        field.chkfile = folder + "/scf.chk"
        print(name, field.kernel())
        subprocess.run([sys.executable, exporter, "--checkpoint", field.chkfile, "--output", here / (name + ".toml")], check=True)

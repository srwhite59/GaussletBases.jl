# Hartree-Fock calculations for lih.jl: python lih_references.py FOLDER
# Needs PySCF, h5py and basis-set-exchange. Writes the molecule LiH, the lithium atom, the ion H- and the neutral atoms, and replaces these files of an earlier run.
import subprocess
import sys
import tempfile
from pathlib import Path

from pyscf import gto, scf

exporter = Path(__file__).resolve().parents[2] / "bin" / "export_pyscf_cartesian_gto.py"
folder = Path(sys.argv[1])
folder.mkdir(parents=True, exist_ok=True)


def with_diffuse(basis):
    """Every Gaussian of the set by itself, and for each angular momentum one more that reaches farther out."""
    shells = gto.uncontract(basis)
    for l in sorted({shell[0] for shell in shells}):
        exponents = sorted({shell[1][0] for shell in shells if shell[0] == l})
        ratio = exponents[0] / exponents[1] if len(exponents) > 1 else 1 / 3
        shells.append([l, [exponents[0] * ratio, 1.0]])
    return shells


sets = {"Li": gto.basis.load("cc-pv5z", "Li"), "H": gto.basis.load("cc-pv6z", "H")}
large = {symbol: with_diffuse(basis) for symbol, basis in sets.items()}
small = {symbol: [shell for shell in basis if shell[0] < 2] for symbol, basis in sets.items()}      # the Gaussians that the gausslets get, too
ion = {"H": [[0, [0.00012 * 1.75**k, 1.0]] for k in range(43)]}                 # the electrons of H- reach far out

for name, method, atoms, spin, charge, basis in [
    ("lih", scf.RHF, "Li 0 0 -1.5075; H 0 0 1.5075", 0, 0, large),
    ("li", scf.UHF, "Li 0 0 0", 1, 0, large),
    ("h_minus", scf.RHF, "H 0 0 0", 0, -1, ion),
    ("li_neutral", scf.ROHF, "Li 0 0 0", 1, 0, small),
    ("h_neutral", scf.UHF, "H 0 0 0", 1, 0, small),
]:
    field = method(gto.M(atom=atoms, unit="Bohr", spin=spin, charge=charge, basis=basis, verbose=0))
    field.conv_tol = 1e-12
    with tempfile.TemporaryDirectory() as scratch:
        field.chkfile = scratch + "/scf.chk"
        guess = field.get_init_guess(key="1e") if name == "h_minus" else None
        print(name, field.kernel(guess), "Ha")
        if not field.converged:
            sys.exit(f"Hartree-Fock for {name} did not converge")
        for ending in (".toml", ".f64"):
            (folder / (name + ending)).unlink(missing_ok=True)
        subprocess.run([sys.executable, exporter, "--checkpoint", field.chkfile, "--output", folder / (name + ".toml")], check=True)

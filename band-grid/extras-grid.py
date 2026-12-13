"""CFF3 sector corrections at a grid point."""
from fractions import Fraction
from pathlib import Path
import runpy
import sys

beta = Fraction(sys.argv[1])
parts = runpy.run_path(str(Path(__file__).resolve().parents[1] /
                           "certify-ff" / "sectors-cff3.py"))["lower_parts"]
for label, term in zip(("momentum", "charged"), parts(beta)):
    print(label, beta, term.fmt(15)[0])

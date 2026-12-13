"""Generate ordinary 444 lower anchors from the enlarged Rayleigh trial."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import subprocess
from runpy import run_path
import sys

from assemble import I, read_rayleigh
from check_ff import exp_upper

HERE = Path(__file__).resolve().parent
CF = HERE.parent / "certify-ff"
lower_parts = run_path(str(CF / "sectors-cff3.py"))["lower_parts"]


def anchor(name):
    beta = Fraction(name)
    runs = HERE / "runs" / "ray-support"
    runs.mkdir(exist_ok=True, parents=True)
    tag = f"{beta.numerator}-{beta.denominator}"
    path = runs / f"{tag}.log"
    if not path.is_file():
        temp = path.with_suffix(".tmp")
        with temp.open("w") as log:
            subprocess.run([sys.executable, "-u", str(CF / "rayleigh-e10.py"),
                            "--interval", "--beta", name, "--K", "7"],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
        temp.replace(path)
    direct = read_rayleigh(path, 2)[beta]
    added = sum(lower_parts(beta))
    lower = I(1) / exp_upper(-direct) + added
    return f"{beta} {lower.fmt(48)[0]}"


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=int(sys.argv[1])) as pool:
        for record in pool.map(anchor, sys.argv[2:]):
            print(record, flush=True)

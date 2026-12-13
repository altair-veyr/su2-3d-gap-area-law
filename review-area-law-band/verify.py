"""Audit archived cell coverage, the side-2 bridge, and the two area rates."""

import json
import re
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DECIMAL = r"[0-9]+\.[0-9]+"
CELL = re.compile(rf"CELL ([\[(])({DECIMAL}), ({DECIMAL})\] (?:Delta\(4\) <= )?({DECIMAL}) < ")
TABLE = re.compile(rf"^\$\[({DECIMAL}),({DECIMAL})\]\$ & ({DECIMAL}) &", re.M)


def cell_lines(path):
    return [line for line in path.read_text().splitlines() if line.startswith("CELL ")]


def read_full_band(name):
    filename = f"out/{name}.log"
    lines = cell_lines(ROOT / "full-band" / filename)
    assert lines == cell_lines(ROOT / "review-full-band" / filename)
    if name == "cells_n2":
        assert lines == cell_lines(HERE / "cells_n2.out")
    rows = []
    for line in lines:
        match = CELL.match(line)
        assert match and "FAIL" not in line, line
        bracket, a, b, bound = match.groups()
        assert (bracket == "(") == (Q(a) == 0)
        rows.append((Q(a), Q(b), Q(bound)))
    return rows


def read_paper():
    rows = [tuple(map(Q, row)) for row in TABLE.findall((ROOT / "paper-2026/paper.tex").read_text())]
    logged = []
    for directory in ("band-grid", "band-grid-2"):
        for line in (ROOT / directory / "cells-final.log").read_text().splitlines():
            if line.startswith('{"cell":'):
                record = json.loads(line)
                logged.append(tuple(map(Q, (*record["cell"], record["FF_upper"]))))
    assert rows == logged
    return rows


def certify_coverage(rows, count, start, end):
    assert len(rows) == count
    boundary = Q(start)
    for a, b, upper in rows:
        assert a == boundary < b and upper > 0
        boundary = b
    assert boundary == Q(end)


def purity_upper(u):
    # On [0,1/4], sum exp(u)-1 through degree 16. The first omitted
    # term is u**17/17!, and all subsequent term ratios are <= u/18.
    assert 0 <= u <= Q(1, 4)
    term = Q(1)
    exponential = Q(0)
    for k in range(1, 17):
        term *= u / k
        exponential += term
    exponential += term * (u / 17) / (1 - u / 18)
    v = exponential**2 / 2
    assert 0 <= v < 1
    # Sum -log(1-v) through degree 12; 1/k <= 1/13 for the tail.
    upper = sum(v**k / k for k in range(1, 13)) + v**13 / (13 * (1 - v))
    return Q(ceil(10**14 * upper), 10**14)


def bridge(seed):
    a = purity_upper(seed)
    b = purity_upper(2 * seed + a)
    c = purity_upper(4 * seed + 2 * a + b)
    return c, 4 * a + 2 * b + c


def lambda_interval(theta):
    # log(1/theta) = 2 atanh(t), with a positive geometric tail bound.
    assert 0 < theta < 1
    t = (1 - theta) / (1 + theta)
    lower = 2 * sum(t**k / k for k in range(1, 36, 2))
    return lower, lower + 2 * t**37 / (37 * (1 - t**2))


def display(x, round_integer, digits=12):
    scale = 10**digits
    whole, fractional = divmod(round_integer(scale * x), scale)
    return f"{whole}.{fractional:0{digits}d}"


def main():
    assert (HERE / "check.out").read_bytes() == (ROOT / "area-law-band/check.out").read_bytes()
    print("Original check.py replay: byte-identical to archive")
    n2, ff, paper = read_full_band("cells_n2"), read_full_band("cells_ff"), read_paper()
    certify_coverage(n2, 18, "0", "0.70")
    certify_coverage(ff, 40, "0.50", "1.50")
    certify_coverage(paper, 33, "1.50", "1.80")
    print("18 low / 40 middle CELL rows match referee archives; 33 paper rows match source logs")
    low, middle, high = (max(row[2] for row in rows) for rows in (n2, ff, paper))
    print("Cell maxima:", *(display(bound, ceil) for bound in (low, middle, high)))
    e4, delta4 = bridge(low)
    assert e4 <= Q("0.027158767000") and delta4 <= Q("0.043636061000")
    assert bridge(Q("0.050"))[1] <= Q("0.044267520000")
    print(f"Independent bridge: e(4) <= {display(e4, ceil)}, Delta(4) <= {display(delta4, ceil)}")
    x0 = max(delta4, middle, high)
    assert x0 == Q("0.044888407760") < Q("0.050") < Q("0.069")
    margin = Q("0.069") - x0
    print(f"x0 = {display(x0, ceil)}, margin >= {display(margin, floor)}")
    theta = Q("12.9") * x0
    lower, upper = lambda_interval(theta)
    print(f"theta = {display(theta, ceil)}, Lambda in [{display(lower, floor)}, {display(upper, ceil)}]")
    for label, offset, target in (("Prop. 18.7", Q(0), Q("0.0170")),
                                  ("BH(b)", Q("0.835"), Q("0.0431"))):
        lo, hi = (lower + offset) / 32, (upper + offset) / 32
        assert lo > target
        print(f"{label}: [{display(lo, floor)}, {display(hi, ceil)}] per lattice square")
    q_lower, q_upper = 1 + Q("0.835") / upper, 1 + Q("0.835") / lower
    assert 20 < 8 * q_lower <= 8 * q_upper < 21
    print("BH(b) with common x0: finite cube requires n >= 21, plus the rectangle size restrictions")


if __name__ == "__main__":
    main()

"""Check archived cell coverage and the bridge from side 2 to side 4."""

import re
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
NUMBER = r"([0-9]+\.[0-9]+)"
CELL = rf"^CELL [\[(]{NUMBER}, {NUMBER}\] (?:Delta\(4\) <= )?{NUMBER}"
PAPER_CELL = rf"^\$\[{NUMBER},{NUMBER}\]\$ & {NUMBER}"


def cells(path, pattern, count, start, end):
    rows = [tuple(map(Q, match)) for match in
            re.findall(pattern, (ROOT / path).read_text(), re.MULTILINE)]
    assert len(rows) == count
    boundary = Q(start)
    for left, right, bound in rows:
        assert left == boundary < right and bound > 0
        boundary = right
    assert boundary == Q(end)
    return rows


def purity_upper(u):
    # Appendix A of paper-2026. Majorize exp(u)-1 by a finite sum and
    # a geometric tail, then bound -log(1-v) by v/(1-v).
    assert 0 <= u <= 1
    total, term = Q(0), Q(1)
    for k in range(1, 13):
        term *= u / k
        total += term
    ratio = u / 13
    exp_minus_one = total + term * ratio / (1 - ratio)
    v = exp_minus_one**2 / 2
    assert v < 1
    return Q(ceil(10**9 * v / (1 - v)), 10**9)


def double_upper(z):
    a = purity_upper(z)
    b = purity_upper(2 * z + a)
    c = purity_upper(4 * z + 2 * a + b)
    return c, 4 * a + 2 * b + c


def outward(value, round_integer, digits=12):
    scale = 10**digits
    whole, fractional = divmod(round_integer(scale * value), scale)
    return f"{whole}.{fractional:0{digits}d}"


def main():
    n2 = cells("full-band-corrected/out/cells_n2.log", CELL, 18, "0", "0.70")
    ff = cells("full-band-corrected/out/cells_ff.log", CELL, 40, "0.50", "1.50")
    paper = cells("paper/paper.tex", PAPER_CELL, 33, "1.50", "1.80")
    assert n2 == cells("review-full-band/out/cells_n2.log", CELL, 18, "0", "0.70")
    assert ff == cells("review-full-band/out/cells_ff.log", CELL, 40, "0.50", "1.50")
    n2_bound = max(row[2] for row in n2)
    assert n2_bound < Q("0.050")
    e4, delta4 = double_upper(n2_bound)
    assert delta4 < Q("0.050")
    print(f"18 n=2 cells, (0, 0.70], Delta(2) <= {outward(n2_bound, ceil)}")
    print(f"  after one doubling: e(4) <= {outward(e4, ceil)}, "
          f"Delta(4) <= {outward(delta4, ceil)}")
    print(f"  from the threshold 0.050 alone: "
          f"Delta(4) <= {outward(double_upper(Q('0.050'))[1], ceil)}")
    ff_bound = max(row[2] for row in ff)
    paper_bound = max(row[2] for row in paper)
    print(f"40 FF cells, [0.50, 1.50], Delta(4) <= {outward(ff_bound, ceil)}")
    print(f"33 paper cells, [1.50, 1.80], Delta(4) <= {outward(paper_bound, ceil)}")

    x0 = max(delta4, ff_bound, paper_bound)
    cutoff = Q("0.069")
    theta = Q("12.9") * x0
    assert 0 < x0 <= cutoff and theta < 1
    print(f"Uniform x0 = {outward(x0, ceil)}, BH margin >= {outward(cutoff - x0, floor)}")

    # log(1/theta) = 2 atanh(t); every omitted term is positive.
    t = (1 - theta) / (1 + theta)
    log_lower = 2 * sum(t**k / k for k in range(1, 13, 2))
    for label, offset in (("Prop. 18.7", Q(0)), ("BH(b)", Q("0.835"))):
        bound = (log_lower + offset) / 32
        print(f"{label}: tension > {outward(bound, floor, 4)}")


if __name__ == "__main__":
    main()

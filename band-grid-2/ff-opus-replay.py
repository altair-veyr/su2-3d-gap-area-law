"""Second independent replay of every HG2 FF map with review-opus/ff_map_check.py.

ff_map_check.py was written from the statement of Theorem FF in paper-ff, independently of
check_ff.py and of review-cfb/ff_referee.py. Exact rationals, upward rounding on a 1e-30 grid.
Usage: python ff-opus-replay.py points-final.log cells-final.log
"""
from fractions import Fraction as Q
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
opus = runpy.run_path(str(HERE.parent / "review-opus" / "ff_map_check.py"))
ff, log_lo, dn = opus["ff"], opus["log_lo"], opus["dn"]
THRESHOLDS = (dn(log_lo(Q(98, 97))), Q("0.031"), Q("0.050"))
TOL = Q(1, 10**11)


def rows(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines()]


points = [p for p in rows(sys.argv[1]) if Q("1.60") <= Q(p["beta"]) <= Q("1.80")]
worst = Q(0)
for p in points:
    v = ff(*map(Q, (*p["x_y_z_upper"], *p["r_upper"], p["R2_upper"])))["total"]
    gap = v - Q(p["FF_upper"])
    worst = max(worst, gap)
    assert gap < TOL, (p["beta"], float(v), p["FF_upper"])
print(f"points {len(points)}: max(opus - logged) = {float(worst):.3e}")

cells = rows(sys.argv[2])
total = 0
counts = [0, 0, 0]
for c in cells:
    vals = [ff(*map(Q, s["inputs"]))["total"] for s in c["subintervals"]]
    total += len(vals)
    top = max(vals)
    logged = Q(c["FF_upper"])
    assert top < logged + TOL, (c["cell"], float(top), c["FF_upper"])
    flags = [top < t for t in THRESHOLDS]
    assert flags == c["passes"], (c["cell"], flags, c["passes"])
    counts = [n + f for n, f in zip(counts, flags)]
    a, b = (float(Q(x)) for x in c["cell"])
    print(f"[{a:.3f}, {b:.3f}] opus FF <= {float(top):.12f}  logged {c['FF_upper']}  "
          f"margins {[f'{float(t - top):.12f}' for t in THRESHOLDS]}")
print(f"cells {len(cells)}, subinterval maps {total}, passing (delta_s, 0.031, 0.050): {counts}")

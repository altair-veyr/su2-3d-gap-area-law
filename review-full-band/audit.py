"""Recheck archived cell inputs, directed denominator tails, and reported gaps."""
import argparse
import contextlib
import inspect
import io
import json
import math
import re
import sys
from pathlib import Path
from fractions import Fraction as Q

import cells_ff as cells

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "full-band"
from bessel import r_ratio
from ivl import I, from_frac_pair, up as float_up
from lattice import Torus
from spinnet import enumerate_states


def compare_json(path, replay_path=None):
    actual = json.loads((HERE / "out" / (replay_path or path)).read_text())
    reference = json.loads((ORIGINAL / "out" / path).read_text())
    for record in (actual, reference):
        record.pop("time_s", None)
    assert actual == reference, path
    print(f"{path}: all JSON fields except time_s identical")


def check_spatial_supremum():
    for beta in cells.load_points():
        r = [r_ratio(n, beta) for n in range(11)]
        a = [(k + 1) * from_frac_pair(pair) for k, pair in enumerate(r)]
        original_sup = float_up(math.fsum((k + 1) * x.hi for k, x in enumerate(a)))
        exact_upper = sum((k + 1) ** 2 * pair[1] for k, pair in enumerate(r))
        assert Q(original_sup) >= exact_upper, beta
    print("All 51 grid points: archived computation of sup |w_N| bounds the rational series upper bound")


def check_grid_norm():
    labels = {state[0] for state in enumerate_states(Torus(2, 2), 8, sector=0)}
    two_u = Q(1, 2**52)
    for beta in cells.load_points():
        rational = [r_ratio(n, beta) for n in range(9)]
        binary = [from_frac_pair(pair) for pair in rational]
        for state in labels:
            diagonal = I(1.0)
            lo = hi = Q(1)
            for n in state:
                diagonal = diagonal * binary[n]
                lo *= rational[n][0]
                hi *= rational[n][1]
            # For normal rounded y^2, this slack absorbs the round-to-nearest error in y*y.
            assert Q(diagonal.lo) <= lo * (1 - two_u), (beta, state)
            assert Q(diagonal.hi) >= hi * (1 + two_u), (beta, state)
    for path in (HERE / "out").glob("twobytwo_b*_N10_EP8.json"):
        data = json.loads(path.read_text())
        for e in (1, 2, 3):
            for m in (0, 1):
                record = data["sectors"][f"{e},{m}"]
                assert Q(record["A4_hi"]) >= Q(record["S2"][1])**2, (path, e, m)
    print("All 51 grid points: electric intervals absorb normal y*y rounding; charged A4 ceilings bound (S2_hi)^2")


def check_gaps():
    ordinary = cells.log_dn(Q(500, 147))
    for scale, lower in ((4, "0.306"), (8, "0.153"), (16, "0.0765")):
        assert ordinary / scale > Q(lower)
    eps = Q("0.009670890603")
    assert eps < cells.DS
    assert cells.log_dn(1 / (Q("29.4") * eps)) / 4 > Q("0.3144")
    for beta, threshold in ((Q("0.0263"), Q("0.050")), (Q("0.0119"), cells.DS)):
        assert 72 * beta**2 + Q(3, 2) * beta**4 < threshold
    print("Gap and strong-coupling decimal inequalities: verified with rational bounds")


def check_cell_coverage():
    def read_rows(path):
        return [line for line in path.read_text().splitlines() if line.startswith("CELL ")]

    def continuous(pairs, count, lo, hi):
        assert len(pairs) == count
        assert pairs[0][0] == Q(lo) and pairs[-1][1] == Q(hi)
        assert all(a < b for a, b in pairs)
        assert all(b == c for (_, b), (c, _) in zip(pairs, pairs[1:]))

    for name, count, lo, hi in (("cells_n2", 18, "0", "0.70"), ("cells_ff", 40, "0.50", "1.50")):
        filename = f"{name}.log"
        rows = read_rows(HERE / "out" / filename)
        assert rows == read_rows(ORIGINAL / "out" / filename)
        assert not any("FAIL" in row for row in rows)
        pairs = [tuple(map(Q, re.match(r"CELL [\[(]([0-9.]+), ([0-9.]+)\]", row).groups())) for row in rows]
        continuous(pairs, count, lo, hi)
    band = []
    for dirname in ("band-grid", "band-grid-2"):
        for line in (HERE.parent / dirname / "cells-final.log").read_text().splitlines():
            if line.startswith('{"cell":'):
                row = json.loads(line)
                a, b = map(Q, row["cell"])
                threshold = cells.DS if b <= Q("1.63") else Q("0.031" if b <= Q("1.76") else "0.050")
                assert Q(row["FF_upper"]) < threshold
                band.append((a, b))
    continuous(band, 33, "1.50", "1.80")
    print("All 18 + 40 replayed CELL rows match the archive; all 33 inherited cells pass their thresholds. Coverage is continuous on (0, 1.80].")


def check_off_grid():
    point_path = Path("check/twobytwo_b1.2125_N10_EP8.json")
    compare_json(point_path)
    point = json.loads((HERE / "out" / point_path).read_text())
    beta = Q(point["beta"])
    points = cells.load_points()
    grid = sorted(points)
    i = max(j for j, b in enumerate(grid) if b < beta)
    a, b = grid[i : i + 2]
    rays = {}
    for path in (HERE / "out").glob("ray44_*.json"):
        ray = json.loads(path.read_text())
        rays[Q(ray["anchor_beta"])] = ray
    step = (b - a) / 8
    for s, t in ((beta - step, beta), (beta, beta + step)):
        assert ((s - a) / step).denominator == 1
        near = sorted(rays, key=lambda anchor: abs(anchor - (s + t) / 2))[:2]
        s2, y4, charged, _, _ = cells.piece_bounds(points, grid, i, s, t, [rays[g] for g in near])
        for m in (0, 1):
            for name, interval in (("S2", s2[m]), ("Y4", y4[m])):
                lo, hi = map(Q, point["sectors"][f"0,{m}"][name])
                assert interval[0] <= lo <= hi <= interval[1], (s, t, m, name)
        for (e, m), upper in charged.items():
            assert Q(point["sectors"][f"{e},{m}"]["S2"][1]) <= upper, (s, t, e, m)
        print(f"Off-grid {beta}: all 10 point enclosures contained on piece [{s}, {t}]")


def check_directed_tail():
    original = cells.ray44.fb.denominator
    code = inspect.getsource(original)
    replacements = {
        "r1 = r[1].hi": "r1 = Fraction(r[1].hi)\n    assert 0 < r1 < Fraction(1, 2)",
        "c02 = (c0i * c0i).hi": "c02 = Fraction((c0i * c0i).hi)",
        "tail = 2 * bound ** T.F": "tail = I(2 * bound ** T.F).hi",
    }
    for old, new in replacements.items():
        assert code.count(old) == 1
        code = code.replace(old, new)
    namespace = original.__globals__.copy()
    exec(compile(code, "<directed denominator tail>", "exec"), namespace)
    directed = namespace["denominator"]
    count = 0

    def checked(gamma, twisted):
        nonlocal count
        count += 1
        namespace["BETA"] = cells.ray44.fb.BETA
        old, new = original(gamma, twisted), directed(gamma, twisted)
        assert (old.lo, old.hi) == (new.lo, new.hi), (cells.ray44.fb.BETA, twisted)
        return new

    cells.ray44.fb.denominator = checked
    sys.argv = ["cells_ff.py", "0.5", "1.5", "8"]
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        cells.main()
    rows = output.getvalue().splitlines()
    assert sum(line.startswith("CELL ") for line in rows) == 40
    assert not any("FAIL" in line for line in rows)
    print(f"Directed tail: all {count} denominator calls returned identical interval endpoints")
    print(output.getvalue(), end="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("arithmetic", "points", "tail", "ray"))
    args = parser.parse_args()
    if args.phase == "arithmetic":
        check_spatial_supremum()
        check_grid_norm()
        check_gaps()
        check_cell_coverage()
    elif args.phase == "points":
        for name in ("twobytwo_b0.80_N10_EP8", "fourbyfour_b0.80_K6_E12", "chain_b0.80"):
            compare_json(f"{name}.json", f"anchor/{name}.json")
        check_off_grid()
    elif args.phase == "ray":
        cells.ray44.OUT = str(HERE / "out" / "anchor")
        cells.ray44.prep("b0.80")
        compare_json("ray44_b0.80.json", "anchor/ray44_b0.80.json")
    else:
        check_directed_tail()


if __name__ == "__main__":
    main()

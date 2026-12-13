"""Replay every HG2 FF map with CFB's independent rational evaluator."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reference = runpy.run_path(str(HERE / "ff-referee-grid.py"))
THRESHOLDS = (reference["log_lo"](Fraction(98, 97)), Fraction("0.031"), Fraction("0.050"))


def rows(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def check_points(points, first, last):
    target = [point for point in points if first <= Fraction(point["beta"]) <= last]
    betas = [Fraction(point["beta"]) for point in target]
    assert betas == sorted(set(betas))
    assert {first+i*Fraction("0.01") for i in range(21)} <= set(betas)
    for point in target:
        for record in point["traces"]:
            p_lo, p_hi = map(Fraction, record["P"])
            twins = [tuple(map(Fraction, pair)) for pair in record["Z"]]
            assert len(twins) == 8
            assert 0 < p_lo <= p_hi and all(0 < lo <= hi for lo, hi in twins)
            assert sum(lo for lo, _ in twins)/8 <= p_hi
            assert p_lo <= sum(hi for _, hi in twins)/8
        values = (*point["x_y_z_upper"], *point["r_upper"], point["R2_upper"])
        check = reference["ff"](*map(Fraction, values))
        ceiling = Fraction(point["FF_upper"])
        # The point log prints each input at 15 digits and FF at 12.
        assert abs(ceiling-check) < Fraction("0.000000000002"), point["beta"]
    print(f"point maps and twist means checked {len(target)}")


def check_cells(cells, first, last):
    assert cells
    edges = [tuple(map(Fraction, row["cell"])) for row in cells]
    assert edges[0][0] == first and edges[-1][1] == last
    assert all(a < b for a, b in edges)
    assert all(b == c for (_, b), (c, _) in zip(edges, edges[1:]))
    total = 0
    for row, (a, b) in zip(cells, edges):
        sub = row["subintervals"]
        inner = [tuple(map(Fraction, s["beta"])) for s in sub]
        assert len(inner) == row["pieces"]
        assert inner[0][0] == a and inner[-1][1] == b
        assert all(x < y for x, y in inner)
        assert all(y == z for (_, y), (z, _) in zip(inner, inner[1:]))
        values = [reference["ff"](*map(Fraction, s["inputs"])) for s in sub]
        ceiling = Fraction(row["FF_upper"])
        assert 0 <= ceiling-max(values) < Fraction("0.000000000002"), row["cell"]
        flags = [ceiling < t for t in THRESHOLDS]
        assert flags == row["passes"]
        for margin, t in zip(map(Fraction, row["margins_lower"]), THRESHOLDS):
            assert 0 <= t-ceiling-margin < Fraction("0.000000000001"), row["cell"]
        total += len(values)
    print(f"cell coverage checked {len(cells)}")
    print(f"independent rational subinterval maps checked {total}")
    print("cells passing each threshold",
          *(sum(row["passes"][i] for row in cells) for i in range(len(THRESHOLDS))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("points", type=Path)
    parser.add_argument("cells", type=Path)
    args = parser.parse_args()
    first, last = Fraction("1.60"), Fraction("1.80")
    check_points(rows(args.points), first, last)
    check_cells(rows(args.cells), first, last)

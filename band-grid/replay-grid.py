"""Replay the archived E10 result and check new FF ceilings with the referee map."""
import argparse
import ast
from fractions import Fraction
import json
from math import prod
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CF = HERE.parent / "certify-ff"


def archived_replay():
    grid = runpy.run_path(str(HERE/"assemble-grid.py"))
    archive = runpy.run_path(str(CF/"assemble-e10.py"))
    beta = Fraction("1.8")
    traces, ray, direct, added, correction = archive["setup"]("1.8")
    stages = archive["caps_by_stage"]()
    I, upper_min, bracket = (grid[name] for name in ("I", "upper_min", "bracket"))
    for m in (0, 1):
        block = traces[(2, 2), m, 4]
        block[0] = bracket(block[0], upper_min(block[0], *(
            stages[stage][beta, m] for stage in ("e8-refined", "e10-r12", "e10-refined"))))
    direct = max(direct, archive["read_rayleigh"](CF/"rayleigh-e10.log", 2)[beta],
                 key=lambda value: value.lo)
    mixed = archive["records"](CF/"purity-parallel-1.8-e10.log", "mixed ")
    correction = max(correction, (sum(I(row[-1]) for row in mixed)/2).lower(),
                     key=lambda value: value.lo)
    reading = grid["calculate"](beta, traces, ray, direct, added, correction)
    result = Fraction(reading["FF_upper"])
    assert Fraction("0.049414317") < result <= Fraction("0.049414318")
    print("archived 1.80 E10 replay", reading["FF_upper"], flush=True)



def cfb_support(point):
    grid = runpy.run_path(str(HERE/"assemble-grid.py"))
    archive = runpy.run_path(str(CF/"assemble-e10.py"))
    beta = Fraction(point)
    traces, ray, direct, added, correction = archive["setup"](point)
    upper_min, bracket = (grid[name] for name in ("upper_min", "bracket"))
    archived_caps = [archive["CFF4"]["read_caps"](path)
                     for path in sorted(CF.glob("temple-*-cfb.log"))]
    for m in (0, 1):
        block = traces[(2, 2), m, 4]
        caps = [caps[beta, m] for caps in archived_caps if (beta, m) in caps]
        assert caps
        block[0] = bracket(block[0], upper_min(block[0], *caps))
    result = grid["calculate"](beta, traces, ray, direct, added, correction)
    result["source"] = "archived CFB"
    print(json.dumps(result), flush=True)


def independent_maps(points, cells, source):
    reference = runpy.run_path(str(source))["ff"]
    point_records = [json.loads(line) for line in points.read_text().splitlines()]
    cell_records = [json.loads(line) for line in cells.read_text().splitlines()]
    betas = sorted(Fraction(record["beta"]) for record in point_records)
    assert [(Fraction(a), Fraction(b)) for a, b in
            (record["cell"] for record in cell_records)] == list(zip(betas, betas[1:]))
    for record in point_records:
        for torus in record["traces"]:
            assert len(torus["Z"]) == 8
            signed = [tuple(map(Fraction, bounds)) for bounds in torus["Z"]]
            assert all(0 < lo <= hi for lo, hi in signed)
            p_lo, p_hi = map(Fraction, torus["P"])
            assert sum(lo for lo, _ in signed)/8 <= p_hi
            assert p_lo <= sum(hi for _, hi in signed)/8
    print("twist means and contiguous cell coverage checked", len(betas), len(cell_records))

    count = 0
    for record in point_records + cell_records:
        if "FF_upper" not in record:
            continue
        if "beta" in record:
            inputs = (*record["x_y_z_upper"], *record["r_upper"], record["R2_upper"])
            tag = record["beta"]
        else:
            inputs = record["worst_inputs_upper"]
            tag = record["cell"]
        ceiling = Fraction(record["FF_upper"])
        check = reference(*map(Fraction, inputs))
        assert abs(ceiling-check) < Fraction("0.000000000003"), (tag, ceiling, check)
        count += 1
    print("independent rational FF replays", count)



def independent_tail(temple_log, source):
    reference = runpy.run_path(str(source))
    r_interval = reference["r_interval"]
    configurations = reference["configurations"](12)
    shell = [tuple(sorted(n for n in spins if n))
             for energy, charge, spins, _ in configurations if energy == 12 and charge == 0]
    assert len(shell) == 508
    count = 0
    for line in temple_log.read_text().splitlines():
        if not line.startswith("electric tails "):
            continue
        _, _, beta, values = line.split(maxsplit=3)
        beta = Fraction(beta)
        logged_upper = Fraction(ast.literal_eval(values)[-1])
        cache = {}
        weights = {n: r_interval(n, beta, cache)[1] for n in set().union(*map(set, shell))}
        check = max(weights[1]**14,
                    max(prod(weights[n] for n in spins) for spins in set(shell)))
        assert 0 <= logged_upper - check < Fraction("0.00000000000001"), (beta, logged_upper)
        count += 1
    assert count
    print("independent refined E12 tails checked", count)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--new", nargs=3, type=Path, metavar=("POINTS", "CELLS", "REFEREE"))
    parser.add_argument("--tail", nargs=2, type=Path, metavar=("TEMPLE", "TAIL_SOURCE"))
    parser.add_argument("--cfb-support", metavar="BETA")
    args = parser.parse_args()
    if args.archive:
        archived_replay()
    if args.new:
        independent_maps(*args.new)
    if args.tail:
        independent_tail(*args.tail)
    if args.cfb_support:
        cfb_support(args.cfb_support)

"""Combine the Lemma M trace archive with Rayleigh and purity bounds."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

from assemble import I, Interval, bracket, lower_max, upper_min
from cff2 import c0
from check_ff import capped, exp_upper, ff, log_upper

HERE = Path(__file__).resolve().parent
cells = runpy.run_path(str(HERE / "cell-grid.py"))
Cell, VOLUMES, AXES = (cells[name] for name in ("Cell", "VOLUMES", "R_AXES"))
log_interval, exp_lower, parse_interval = (
    cells[name] for name in ("log_interval", "exp_lower", "parse_interval")
)


def intersect(a, b):
    return bracket(lower_max(a, b), upper_min(a, b))


def ordinary(logs, volume, cell, theta, shift):
    lo = lower_max(*(line.at(theta) for line in cell.secants(logs, volume)))
    hi = cell.chord(logs).at(theta)
    return bracket(exp_lower(lo-shift), exp_upper(hi-shift))


def charge(logs, volume, cell, theta, shift):
    return exp_upper(cell.charge_chord(logs, volume).at(theta)-shift)


def read_lemma(directory):
    outputs = {}
    for path in directory.glob("cert2_*_200.json"):
        row = json.loads(path.read_text())
        beta = Fraction(row["beta"])
        eta = Interval(0, I(Fraction(row["eta_hi"])).hi)
        sectors = []
        for m in (0, 1):
            values = []
            for e in range(4):
                raw = row["sectors"][f"{e},{m}"]
                lower, upper = [I(Fraction(raw[tag])) for tag in ("lo", "hi")]
                values.append(bracket(lower*(1-eta)**16, upper*(1+eta)**16))
            values[0] = intersect(values[0], parse_interval(
                [Fraction(x) for x in row[f"Y4_{m}"]]
            ))
            sectors.append(values)
        twists = []
        for mask in range(8):
            m, j, k = mask & 1, (mask >> 1) & 1, (mask >> 2) & 1
            twists.append(sum((-1)**(j*(e >> 1)+k*(e & 1))*value
                              for e, value in enumerate(sectors[m])))
        for mask, label in ((0, "F"), (1, "G")):
            twists[mask] = intersect(
                twists[mask], parse_interval([Fraction(x) for x in row[label]])
            )
        a, b = sectors
        outputs[beta] = {
            "p": (a[0]+b[0])/2,
            "q1": (a[2]+b[2])/2,
            "q2": (a[1]+b[1])/2,
            "q4": (a[0]-b[0])/2,
            "odd": (twists[0]-twists[1])/2,
            "twists": twists,
        }
    return outputs


def read_purity(directories):
    out = {}
    for directory in directories:
        for path in directory.glob("*.log"):
            records = [line.split() for line in path.read_text().splitlines()
                       if line.startswith("mixed ")]
            beta = Fraction(path.stem)
            assert len(records) == 2
            assert {(Fraction(x[1]), x[2]) for x in records} == {(beta, "0"), (beta, "1")}
            bound = (sum(I(x[-1]) for x in records)/2).lower()
            out[beta] = lower_max(out.get(beta, I(0)), bound)
    return out


def assemble(beta, index, grid, archive, inputs, lemma, ray, mixed):
    p, z, charges, odd = inputs
    cell = Cell(grid, index)
    theta = (beta-cell.a)/(cell.b-cell.a)
    shifts = [3*volume*log_interval(c0(beta)) for volume in VOLUMES]
    if beta in archive:
        record = archive[beta]
        mixed = lower_max(mixed, I(record.get("projection_mixed_lower", "0")))
        projected = [parse_interval(trace["P"]) for trace in record["traces"]]
        twists = [[parse_interval(bounds) for bounds in trace["Z"]]
                  for trace in record["traces"]]
        numerators = [(I(value)*projected[torus]).upper()
                      for value, (torus, _) in zip(record["r_upper"], AXES)]
        odd_upper = I(record["odd_422_upper"])
    else:
        projected = [ordinary(logs, volume, cell, theta, shift)
                     for logs, volume, shift in zip(p, VOLUMES, shifts)]
        twists = [[ordinary(logs, volume, cell, theta, shift) for logs in group]
                  for group, volume, shift in zip(z, VOLUMES, shifts)]
        numerators = [charge(logs, VOLUMES[torus], cell, theta, shifts[torus])
                      for logs, (torus, _) in zip(charges, AXES)]
        odd_upper = charge(odd, VOLUMES[1], cell, theta, shifts[1])

    projected[1] = intersect(projected[1], lemma["p"])
    twists[1] = list(map(intersect, twists[1], lemma["twists"]))
    odd_upper = upper_min(odd_upper, lemma["odd"])
    for i, candidate in ((1, lemma["q1"]), (2, 2*lemma["q2"]**2), (4, lemma["q4"])):
        numerators[i] = upper_min(numerators[i], candidate)

    if beta in ray:
        # Z444-P444 <= 3 O^4, with all traces normalized by c0^(3V).
        projected[3] = bracket(lower_max(projected[3], ray[beta]-3*odd_upper**4),
                               projected[3])
    square_floor = (projected[3].lower()-numerators[2]**2).lower()
    floor = square_floor.sqrt() if square_floor.lo > 0 else I(0)
    ceiling = projected[1]**2+numerators[1]**2-mixed
    projected[2] = bracket(lower_max(projected[2], floor), upper_min(projected[2], ceiling))
    projected[3] = bracket(projected[3], upper_min(
        projected[3], projected[2]**2+numerators[2]**2
    ))

    weights = [capped(q/projected[torus]) for q, (torus, _) in zip(numerators, AXES)]
    if beta in archive:
        weights = list(map(upper_min, weights, map(I, archive[beta]["r_upper"])))
    diffs = [log_upper(a**2/b) for a, b in zip(projected, projected[1:])]
    R = (3*odd_upper**4/projected[3]).upper()
    result = {
        "beta": str(beta),
        "traces": [{"P": interval.fmt(15), "Z": [v.fmt(15) for v in group]}
                   for interval, group in zip(projected, twists)],
        "r_upper": [v.fmt(15)[1] for v in weights],
        "x_y_z_upper": [v.fmt(15)[1] for v in diffs],
        "odd_422_upper": odd_upper.fmt(15)[1],
        "R2_upper": R.fmt(15)[1],
        "mixed_lower": mixed.fmt(15)[0],
        "FF_upper": ff(*diffs, *weights, R).fmt(12)[1],
        "source": "Lemma M traces / Rayleigh / purity",
    }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("lemma", type=Path)
    parser.add_argument("--ray", type=Path, nargs="*", default=[])
    parser.add_argument("--purity", type=Path, nargs="*", default=[])
    args = parser.parse_args()
    archive = cells["read_points"](args.archive)
    grid = tuple(sorted(archive))
    inputs = cells["prepare"](archive)
    lemma = read_lemma(args.lemma)
    purity = read_purity(args.purity)
    ray = {}
    for path in args.ray:
        for line in path.read_text().splitlines():
            beta, lower = map(Fraction, line.split())
            ray[beta] = lower_max(ray.get(beta, I(0)), I(lower))
    for beta in sorted(set(archive) | set(purity) | {
        b for b in lemma if Fraction("1.60") <= b <= Fraction("1.80") and (b*100).denominator == 1
    }):
        if not Fraction("1.60") <= beta <= Fraction("1.80"):
            print(json.dumps(archive[beta]), flush=True)
            continue
        index = next(i for i, (a, b) in enumerate(zip(grid, grid[1:])) if a <= beta <= b)
        result = assemble(beta, index, grid, archive, inputs, lemma[beta], ray, purity.get(beta, I(0)))
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()

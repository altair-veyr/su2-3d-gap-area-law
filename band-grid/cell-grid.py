"""Enclose FF over full beta cells using outward fixed-point arithmetic."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
import json
from pathlib import Path

from assemble import I, Interval, lower_max, upper_min
from cff2 import c0
from check_ff import capped, exp_upper, ff, log_upper

VOLUMES = (8, 16, 32, 64)
R_AXES = ((0, 0), (1, 1), (2, 2), (2, 0), (1, 0))
THRESHOLDS = (-I(Fraction(97, 98)).log(), I("0.031"), I("0.050"))


def log_interval(value):
    assert value.lo > 0
    return Interval((-log_upper(I(1)/value.lower())).lo, log_upper(value).hi)


def exp_lower(value):
    return (I(1)/exp_upper(-value.lower())).lower()


def parse_interval(bounds):
    lo, hi = map(I, bounds)
    assert lo.lo <= hi.hi
    return Interval(lo.lo, hi.hi)


@dataclass(frozen=True)
class Affine:
    left: Interval
    right: Interval

    def __add__(self, other):
        return Affine(self.left+other.left, self.right+other.right)

    def __sub__(self, other):
        return Affine(self.left-other.left, self.right-other.right)

    def __mul__(self, factor):
        return Affine(self.left*factor, self.right*factor)

    def at(self, theta):
        return self.left*(1-theta)+self.right*theta

    def upper(self, start, end):
        a, b = self.at(start), self.at(end)
        return Interval(max(a.hi, b.hi), max(a.hi, b.hi))


@dataclass(frozen=True)
class Cell:
    grid: tuple
    index: int

    @property
    def a(self):
        return self.grid[self.index]

    @property
    def b(self):
        return self.grid[self.index+1]

    def chord(self, logs):
        return Affine(logs[self.a].upper(), logs[self.b].upper())

    def secants(self, logs, volume):
        """Affine lower bounds for convex log of a raw Wilson integral."""
        a, b = self.a, self.b
        width = b-a
        left, right = logs[a].lower(), logs[b].lower()
        # The Wilson action is bounded in absolute value by 3 V.
        lines = [Affine(left, left-3*volume*width),
                 Affine(right-3*volume*width, right)]
        for previous in self.grid[:self.index]:
            slope = ((left-logs[previous].upper())/(a-previous)).lower()
            lines.append(Affine(left, left+width*slope))
        for following in self.grid[self.index+2:]:
            slope = ((logs[following].upper()-right)/(following-b)).upper()
            lines.append(Affine(right-width*slope, right))
        return lines

    def charge_chord(self, logs, volume):
        """Upper bound in beta from log-convexity in log(beta) after shifting."""
        a, b = self.a, self.b
        chord = self.chord(logs)
        slope = lower_max(I(0), (chord.right-chord.left+volume*(b-a)).upper())
        error = I((b-a)**2/(8*a*a))/log_interval(I(b/a)).lower()
        pad = (slope*error).upper()
        return Affine(chord.left+pad, chord.right+pad)


def read_points(log):
    points = {}
    for line in log.read_text().splitlines():
        record = json.loads(line)
        beta = Fraction(record["beta"])
        if beta in points:
            raise ValueError(f"duplicate beta {beta}")
        points[beta] = record
    return points


def prepare(points):
    projected = [dict() for _ in VOLUMES]
    twisted = [[dict() for _ in range(8)] for _ in VOLUMES]
    charges = [dict() for _ in R_AXES]
    odd = {}
    for beta, record in points.items():
        normalization = log_interval(c0(beta))
        for index, (volume, trace) in enumerate(zip(VOLUMES, record["traces"], strict=True)):
            shift = 3*volume*normalization
            projected[index][beta] = log_interval(parse_interval(trace["P"]))+shift
            for mask, bounds in enumerate(trace["Z"]):
                twisted[index][mask][beta] = log_interval(parse_interval(bounds))+shift
        for index, ((torus, _axis), endpoint) in enumerate(zip(R_AXES, record["r_upper"], strict=True)):
            raw_p_hi = projected[torus][beta].upper()
            charges[index][beta] = log_interval(I(endpoint))+raw_p_hi
        odd[beta] = log_interval(I(record["odd_422_upper"]))+3*VOLUMES[1]*normalization
    return projected, twisted, charges, odd


def diff_upper(chord, secants, start, end):
    return upper_min(*((chord-line).upper(start, end) for line in secants))


def direct_charge_cap(twist_upper, twist_lower, axis, start, end):
    """Bound the Walsh ratio using the four pairwise negative/positive ratios."""
    positive = [mask for mask in range(8) if mask >> axis & 1 == 0]
    ratios = [exp_lower(-diff_upper(twist_upper[mask],
                                    twist_lower[mask ^ (1 << axis)], start, end))
              for mask in positive]
    rho = min(ratios, key=lambda x: x.lo)
    return capped((1-rho)/(1+rho))


def close_cell(cell, inputs, pieces):
    p, z, charges, odd = inputs
    p_hi = [cell.chord(logs) for logs in p]
    p_lo = [cell.secants(logs, v) for logs, v in zip(p, VOLUMES)]
    z_hi = [[cell.chord(logs) for logs in group] for group in z]
    z_lo = [[cell.secants(logs, v) for logs in group] for group, v in zip(z, VOLUMES)]
    charges_hi = [cell.charge_chord(logs, VOLUMES[torus])
                  for logs, (torus, axis) in zip(charges, R_AXES)]
    odd_hi = cell.charge_chord(odd, VOLUMES[1])
    max_ff = I(0)
    worst = None
    worst_inputs = None
    max_diag = {"z": I(0), "R2_separate": I(0), "R2_used": I(0)}
    for segment in range(pieces):
        start, end = Fraction(segment, pieces), Fraction(segment+1, pieces)
        x, y, zz = [diff_upper(p_hi[i]*2, p_lo[i+1], start, end) for i in range(3)]
        rr = []
        for numerator, (torus, axis) in zip(charges_hi, R_AXES):
            charge = capped(exp_upper(diff_upper(numerator, p_lo[torus], start, end)))
            separate = direct_charge_cap(z_hi[torus], z_lo[torus], axis, start, end)
            rr.append(upper_min(charge, separate))
        relative = sum(exp_lower(-diff_upper(z_hi[3][0], z_lo[3][mask], start, end))
                       for mask in range(1, 8))
        direct_r2 = lower_max(I(0), upper_min(
            I(8)/(1+relative)-1,
            exp_upper(diff_upper(z_hi[3][0], p_lo[3], start, end))-1))
        structural = 3*exp_upper(diff_upper(odd_hi*4, p_lo[3], start, end))
        r2 = upper_min(direct_r2, structural)
        for key, value in (("z", zz), ("R2_separate", direct_r2), ("R2_used", r2)):
            max_diag[key] = max(max_diag[key], value, key=lambda item: item.hi)
        ff_inputs = (x, y, zz, *rr, r2)
        try:
            cap = ff(*ff_inputs)
        except ValueError as exc:
            return {"domain": str(exc), "subinterval": segment, "pieces": pieces}
        if worst is None or cap.hi > max_ff.hi:
            max_ff, worst = cap, segment
            worst_inputs = [value.fmt(48)[1] for value in ff_inputs]
    return {
        "FF_upper": max_ff.fmt(12)[1],
        "pieces": pieces,
        "margins_lower": [(threshold-max_ff).fmt(12)[0] for threshold in THRESHOLDS],
        "passes": [max_ff.hi < threshold.lo for threshold in THRESHOLDS],
        "worst_subinterval": worst,
        "worst_inputs_upper": worst_inputs,
        **{name+"_upper": value.fmt(12)[1] for name, value in max_diag.items()},
    }



def refine(cell, inputs, pieces, limit):
    best = close_cell(cell, inputs, pieces)
    while pieces < limit and not best.get("passes", [False])[0]:
        pieces = min(2*pieces, limit)
        candidate = close_cell(cell, inputs, pieces)
        if "FF_upper" in candidate and (
            "FF_upper" not in best or
            Fraction(candidate["FF_upper"]) < Fraction(best["FF_upper"])
        ):
            best = candidate
    return best


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("--pieces", type=int, default=8)
    parser.add_argument("--max-pieces", type=int)
    parser.add_argument("--band", type=Fraction, nargs=2, metavar=("START", "END"))
    args = parser.parse_args()
    limit = args.max_pieces if args.max_pieces is not None else args.pieces
    if not 1 <= args.pieces <= limit:
        parser.error("require 1 <= --pieces <= --max-pieces")
    points = read_points(args.log)
    grid = tuple(sorted(points))
    if len(grid) < 2 or grid[0] <= 0:
        parser.error("at least two positive certified grid points are required")
    start, end = args.band if args.band else (grid[0], grid[-1])
    if start not in points or end not in points or start >= end:
        parser.error("band endpoints must be increasing grid points")
    inputs = prepare(points)
    for index, (a, b) in enumerate(zip(grid, grid[1:])):
        if not start <= a < b <= end:
            continue
        result = refine(Cell(grid, index), inputs, args.pieces, limit)
        print(json.dumps({"cell": [str(a), str(b)], **result}), flush=True)


if __name__ == "__main__":
    main()

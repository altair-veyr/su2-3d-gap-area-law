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


def ray_anchors(grid, inputs, path):
    """Lower raw log P444 from a variational Z444 floor and the odd trace."""
    p, _, _, odd = inputs
    anchors = {beta: value.lower() for beta, value in p[3].items()}
    if not path:
        return anchors
    for line in path.read_text().splitlines():
        beta, ordinary = map(Fraction, line.split())
        index = next(i for i, (a, b) in enumerate(zip(grid, grid[1:]))
                     if a <= beta <= b)
        cell = Cell(grid, index)
        theta = (beta-cell.a)/(cell.b-cell.a)
        o = cell.charge_chord(odd, VOLUMES[1]).at(theta)
        shift = 3*VOLUMES[3]*log_interval(c0(beta))
        # Restore the normalizations jointly since 4 V422 = V444.
        floor = I(ordinary) - 3*exp_upper(4*o-shift)
        if floor.lo > 0:
            anchor = (log_interval(floor.lower())+shift).lower()
            anchors[beta] = lower_max(anchors.get(beta, anchor), anchor)
    return anchors


def ray_secants(cell, p4, anchors, start, end):
    """Use a lower anchor and any external upper point on the correct side."""
    a, b = cell.a, cell.b
    width = b-a
    left, right = a+width*start, a+width*end
    lines = []
    left_anchor = max(beta for beta in anchors if beta <= left)
    right_anchor = min(beta for beta in anchors if beta >= right)
    for anchor, earlier, default in ((left_anchor, True, -3*VOLUMES[3]),
                                    (right_anchor, False, 3*VOLUMES[3])):
        at = anchors[anchor]
        slopes = [I(default)]
        for beta, value in p4.items():
            if earlier and beta < anchor:
                slopes.append(((at-value.upper())/(anchor-beta)).lower())
            elif not earlier and beta > anchor:
                slopes.append(((value.upper()-at)/(beta-anchor)).upper())
        slope = lower_max(*slopes) if earlier else upper_min(*slopes)
        lines.append(Affine(at+(a-anchor)*slope, at+(b-anchor)*slope))
    return lines


def close_cell(cell, inputs, pieces, a=None, b=None, anchors=None, neutral_r4=None):
    a = cell.a if a is None else a
    b = cell.b if b is None else b
    assert cell.a <= a < b <= cell.b
    p, z, charges, odd = inputs
    p_hi = [cell.chord(logs) for logs in p]
    p_lo = [cell.secants(logs, v) for logs, v in zip(p, VOLUMES)]
    z_hi = [[cell.chord(logs) for logs in group] for group in z]
    z_lo = [[cell.secants(logs, v) for logs in group] for group, v in zip(z, VOLUMES)]
    charges_hi = [cell.charge_chord(logs, VOLUMES[torus])
                  for logs, (torus, axis) in zip(charges, R_AXES)]
    odd_hi = cell.charge_chord(odd, VOLUMES[1])
    monotone_odd = None
    if neutral_r4 is not None:
        ratio = exp_lower(z[1][1][cell.b].lower()-z[1][0][cell.b].upper())
        deficit = ((1-ratio)/2).upper()
        if deficit.lo > 0:
            log_deficit = log_interval(deficit).upper()
            monotone_odd = z_hi[1][0]+Affine(log_deficit, log_deficit)
    breaks = {a+(b-a)*Fraction(i, pieces) for i in range(pieces+1)}
    if anchors:
        breaks.update(beta for beta in anchors if a < beta < b)
    grid = sorted(breaks)
    max_ff = I(0)
    worst = None
    worst_inputs = None
    inputs_log = []
    max_diag = {"z": I(0), "R2_separate": I(0), "R2_used": I(0)}
    for segment, (left, right) in enumerate(zip(grid, grid[1:])):
        start, end = ((beta-cell.a)/(cell.b-cell.a) for beta in (left, right))
        p4_lower = p_lo[3]
        if anchors:
            p4_lower = p4_lower + ray_secants(cell, p[3], anchors, start, end)
        x, y, zz = [diff_upper(p_hi[i]*2, ls, start, end)
                    for i, ls in enumerate((*p_lo[1:3], p4_lower))]
        rr = []
        for numerator, (torus, axis) in zip(charges_hi, R_AXES):
            charge = capped(exp_upper(diff_upper(numerator, p_lo[torus], start, end)))
            separate = direct_charge_cap(z_hi[torus], z_lo[torus], axis, start, end)
            rr.append(upper_min(charge, separate))
        if neutral_r4 is not None:
            rr[4] = upper_min(rr[4], neutral_r4)
        relative = sum(exp_lower(-diff_upper(z_hi[3][0], z_lo[3][mask], start, end))
                       for mask in range(1, 8))
        direct_r2 = lower_max(I(0), upper_min(
            I(8)/(1+relative)-1,
            exp_upper(diff_upper(z_hi[3][0], p4_lower, start, end))-1))
        structural = 3*exp_upper(diff_upper(odd_hi*4, p4_lower, start, end))
        if monotone_odd is not None:
            structural = upper_min(
                structural, 3*exp_upper(diff_upper(monotone_odd*4, p4_lower, start, end))
            )
        r2 = upper_min(direct_r2, structural)
        for key, value in (("z", zz), ("R2_separate", direct_r2), ("R2_used", r2)):
            max_diag[key] = max(max_diag[key], value, key=lambda item: item.hi)
        ff_inputs = (x, y, zz, *rr, r2)
        try:
            cap = ff(*ff_inputs)
        except ValueError as exc:
            return {"domain": str(exc), "subinterval": segment, "pieces": len(grid)-1}
        serialized = [value.fmt(48)[1] for value in ff_inputs]
        inputs_log.append({"beta": [str(left), str(right)], "inputs": serialized})
        if worst is None or cap.hi > max_ff.hi:
            max_ff, worst, worst_inputs = cap, segment, serialized
    ceiling = max_ff.fmt(12)[1]
    return {
        "FF_upper": ceiling,
        "pieces": len(grid)-1,
        "margins_lower": [(threshold-I(ceiling)).fmt(12)[0] for threshold in THRESHOLDS],
        "passes": [I(ceiling).hi < threshold.lo for threshold in THRESHOLDS],
        "worst_subinterval": worst,
        "worst_inputs_upper": worst_inputs,
        "subintervals": inputs_log,
        **{name+"_upper": value.fmt(12)[1] for name, value in max_diag.items()},
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("--pieces", type=int, default=8)
    parser.add_argument("--band", type=Fraction, nargs=2, required=True,
                        metavar=("START", "END"))
    parser.add_argument("--step", type=Fraction, default=Fraction("0.01"))
    parser.add_argument("--ray-support", type=Path)
    parser.add_argument("--lemma-m", action="store_true")
    args = parser.parse_args()
    points = read_points(args.log)
    grid = tuple(sorted(points))
    start, end = args.band
    if not grid or not 0 < grid[0] <= start < end <= grid[-1]:
        parser.error("require positive endpoints within the grid")
    if min(args.step, args.pieces) <= 0 or (end-start) % args.step:
        parser.error("use positive subdivisions that tile the band")
    if args.lemma_m and not Fraction("1.455") <= start < end <= Fraction("1.840"):
        parser.error("Lemma M requires the reviewed common monotonicity band")
    inputs = prepare(points)
    anchors = ray_anchors(grid, inputs, args.ray_support) if args.ray_support else None
    output = {start+i*args.step for i in range(int((end-start)/args.step)+1)}
    output.update(beta for beta in grid if start <= beta <= end)
    output = sorted(output)
    for a, b in zip(output, output[1:]):
        index = next(i for i, (left, right) in enumerate(zip(grid, grid[1:]))
                     if left <= a < b <= right)
        enclosing = Cell(grid, index)
        neutral_r4 = None
        if args.lemma_m:
            if enclosing.a < Fraction("1.455") or enclosing.b > Fraction("1.840"):
                parser.error("Lemma M requires both enclosing grid points within its band")
            neutral_r4 = I(points[enclosing.b]["r_upper"][4])
        result = close_cell(enclosing, inputs, args.pieces, a, b, anchors, neutral_r4)
        print(json.dumps({"cell": [str(a), str(b)], **result}), flush=True)


if __name__ == "__main__":
    main()

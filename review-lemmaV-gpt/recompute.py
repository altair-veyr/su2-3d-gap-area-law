"""Independent exact-rational replay of the volume and gap constants."""

import json
import re
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GRID = 10**30
ORDINARY_C = Q(147, 5)


def scaled(x, scale, upper):
    value = x * scale
    if upper:
        return -((-value.numerator) // value.denominator)
    return value.numerator // value.denominator


def decimal(x, digits=15, upper=False):
    integer = scaled(x, 10**digits, upper)
    sign = "-" if integer < 0 else ""
    whole, fractional = divmod(abs(integer), 10**digits)
    return f"{sign}{whole}.{fractional:0{digits}d}"


def ceil_grid(x, grid=GRID):
    return Q(scaled(x, grid, upper=True), grid)


def exp_minus_one_upper(x, terms=12):
    assert 0 <= x < 1
    term, total = Q(1), Q(0)
    for k in range(1, terms + 1):
        term *= x / k
        total += term
    ratio = x / (terms + 1)
    return total + term * ratio / (1 - ratio)


def purity_upper(x, sharper):
    if not sharper:
        assert 0 <= x < 1 and x**2 < 2 * (1 - x)**2
        return x**2 / (2 * (1 - x)**2 - x**2)
    v = exp_minus_one_upper(x)**2 / 2
    assert 0 <= v < 1
    terms = 8
    return sum(v**k / k for k in range(1, terms + 1)) + v**(terms + 1) / ((terms + 1) * (1 - v))


def volume_bounds(seed, tail_start, sharper=False, grid=GRID):
    z = defect = seed
    eta = []
    for _ in range(tail_start):
        a = ceil_grid(purity_upper(z, sharper), grid)
        b = ceil_grid(purity_upper(2 * z + a, sharper), grid)
        c = ceil_grid(purity_upper(4 * z + 2 * a + b, sharper), grid)
        next_defect = 4 * a + 2 * b + c
        exponent = 8 * defect + next_defect
        if sharper:
            eta.append(ceil_grid(exp_minus_one_upper(exponent), grid))
        else:
            assert 0 <= exponent < 1
            eta.append(ceil_grid(exponent / (1 - exponent), grid))
        z, defect = c, next_defect
    assert 0 < z <= Q(1, 10**5) and defect <= 7 * z
    # From here the exact analytic recursion bounds the actual defects.
    # The grid rounding is used only in the finite prefix.
    distance = [12 * (sum(eta[k:]) + 100 * z) for k in range(tail_start)]
    return eta, distance, z


def log_unit_interval(x, terms=32):
    """Two rational bounds for log(x), for 1 <= x <= 2."""
    assert 1 <= x <= 2
    r = (x - 1) / (x + 1)
    lower = 2 * sum(r**(2 * k + 1) / (2 * k + 1) for k in range(terms))
    remainder = 2 * r**(2 * terms + 1) / ((2 * terms + 1) * (1 - r*r))
    return lower, lower + remainder


@lru_cache(maxsize=1)
def log_two():
    return log_unit_interval(Q(2))


def log_bounds(x):
    assert x > 0
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    unit = x / (Q(2)**shift)
    if unit < 1:
        shift -= 1
        unit *= 2
    lo, hi = log_unit_interval(unit)
    lo2, hi2 = sorted(shift * bound for bound in log_two())
    return lo + lo2, hi + hi2


def scaled_log(x, divisor):
    return tuple(bound / divisor for bound in log_bounds(x))


def interval(bounds, digits=15):
    lo, hi = bounds
    return f"[{decimal(lo, digits)}, {decimal(hi, digits, upper=True)}]"


def paper_cells():
    source = (ROOT / "paper-2026/paper.tex").read_text()
    rows = re.findall(r"^\$\[([\d.]+),([\d.]+)\]\$ & ([\d.]+) &", source, re.M)
    cells = [tuple(map(Q, row)) for row in rows]
    assert len(cells) == 33
    assert all(lo < hi for lo, hi, _ in cells)
    assert cells[0][0] == Q("1.50") and cells[-1][1] == Q("1.80")
    assert all(left[1] == right[0] for left, right in zip(cells, cells[1:]))
    return cells


def ordinary_checks():
    cells = paper_cells()
    delta_lo, delta_hi = log_bounds(Q(98, 97))
    assert delta_hi < Q("0.0102566")
    print(f"delta_s in {interval((delta_lo, delta_hi))}")
    cases = (
        ("1.63", delta_lo, "0.010128943967", "0.3028"),
        ("1.76", Q("0.031"), "0.030952011481", "0.1530"),
        ("1.80", Q("0.050"), "0.044888407760", "0.0765"),
    )
    for index, (end, threshold, expected_seed, claim) in enumerate(cases):
        assert Q(end) in {hi for _, hi, _ in cells}
        seed = max(v for _, hi, v in cells if hi <= Q(end))
        assert seed == Q(expected_seed) and seed < threshold
        ratio = 1 / (ORDINARY_C * (seed if index == 0 else Q(1, 100)))
        gap = scaled_log(ratio, 4 * 2**index)
        assert gap[0] > Q(claim)
        margin = decimal(threshold - seed, 12)
        print(f"[1.50, {end}]: max seed {expected_seed}, threshold margin >= {margin}, log bound in {interval(gap)}, m > {claim}")

    # Replay the looser map's maximum on the vertices of each seed simplex.
    for seed, steps in ((Q("0.031"), 1), (Q("0.050"), 2)):
        orbits = [(seed / 4, Q(0), Q(0)), (Q(0), seed / 2, Q(0)), (Q(0), Q(0), seed)]
        for _ in range(steps):
            children = []
            for x, y, z in orbits:
                assert 4 * x + 2 * y + z <= Q("0.050")
                a = ceil_grid(purity_upper(4 * x + 2 * y + z, sharper=True))
                b = ceil_grid(purity_upper(4 * y + 2 * z + a, sharper=True))
                c = ceil_grid(purity_upper(4 * z + 2 * a + b, sharper=True))
                children.append((a, b, c))
            orbits = children
        ceilings = tuple(max(component) for component in zip(*orbits))
        assert all(bound < Q("0.01") for bound in ceilings)
        print(f"seed {decimal(seed, 3)}, looser map after {steps} step(s), vertex maxima <= "
              + ", ".join(decimal(bound, 6, upper=True) for bound in ceilings))


def rectangular_check(eta, z, tail_start, claim):
    prefix = [scaled_log(1 / value, 4 * 2**k) for k, value in enumerate(eta)]
    tail = scaled_log(1 / (64 * z), 4 * 2**tail_start)
    candidates = prefix + [tail]
    worst = min(range(len(candidates)), key=lambda k: candidates[k][0])
    assert candidates[worst][0] > Q(claim)
    assert all(candidates[worst][1] < bound[0] for k, bound in enumerate(candidates) if k != worst)
    for k, bounds in enumerate(prefix):
        print(f"  k={k}: log bound in {interval(bounds)}")
    print(f"  k>={tail_start}: uniform tail log bound in {interval(tail)}")
    print(f"  weakest proved bound: {interval(candidates[worst])}; m(S) > {claim}")


def main():
    point_record = (ROOT / "band-grid/assemble-grid.log").read_text().splitlines()[0]
    point = json.loads(point_record)
    assert Q(point["beta"]) == Q("1.50") and point["FF_upper"] == "0.001531471807"
    point_seed = point["FF_upper"]
    print("Exact rational replay / Verifica con frazioni esatte")
    print("Analytic bounds given the listed seeds / Limiti analitici dati i semi riportati")
    ordinary_checks()
    square_point = scaled_log(1 / (ORDINARY_C * Q(point_seed)), 4)
    assert square_point[0] > Q("0.7751")
    print(f"beta=1.50 square log bound in {interval(square_point)}")

    rows = (
        (point_seed, 4, "1.014", (".1525", ".003188", ".000000488", ".0000000000000114")),
        ("0.0102566", 4, ".544", (None, ".1557", ".00118", ".0000000659")),
        ("0.031", 5, ".227", (None, None, ".1719", ".00143")),
        ("0.050", 6, ".019", (None, None, None, ".3929")),
    )
    for seed, tail_start, claim, distances in rows:
        eta, total, z = volume_bounds(Q(seed), tail_start)
        print(f"seed={seed}, J={tail_start}, z_J <= {decimal(z, 30, upper=True)}")
        for k, target in enumerate(distances):
            print(f"  k={k}: 12 eta ceiling {decimal(12 * eta[k], 18, upper=True)}, "
                  f"distance ceiling {decimal(total[k], 18, upper=True)}")
            if target is not None:
                assert total[k] <= Q(target)
        rectangular_check(eta, z, tail_start, claim)

    _, coarse, _ = volume_bounds(Q(point_seed), 4)
    _, sharper, _ = volume_bounds(Q(point_seed), 4, sharper=True)
    requested = Q("0.000000487")
    assert coarse[2] > requested and sharper[2] < requested
    print(f"beta=1.50 k=2, excess of coarse ceiling over 4.87e-7 >= {decimal(coarse[2] - requested, 18)}")
    print(f"beta=1.50 k=1, sharper Taylor distance ceiling {decimal(sharper[1], 18, upper=True)}")
    print(f"beta=1.50 k=2, sharper Taylor distance ceiling {decimal(sharper[2], 18, upper=True)}")

    eta, _, z = volume_bounds(Q(point_seed), 4, grid=10**45)
    print("beta=1.50, 1e-45 grid for comparison with the first referee")
    rectangular_check(eta, z, 4, "1.02918")


if __name__ == "__main__":
    main()

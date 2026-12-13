"""Exact sample checks for sector enumeration, Bessel coefficients and float bypasses."""
from collections import Counter
import itertools
import json
from fractions import Fraction as Q
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, sys.argv[1])
from bessel import c0, r_ratio, wilson_tail_sup
from ivl import I, from_frac_pair, up
from lattice import Torus
from spinnet import enumerate_states

BETA = Q(3, 2)


def compositions(total, size):
    if size == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, size - 1):
            yield (first, *rest)


def singlets(labels):
    weights = Counter(map(sum, itertools.product(*(range(-n, n + 1, 2) for n in labels))))
    return weights[0] - weights[2]


def check_sectors():
    # Order is (east, north) for (0,0), (1,0), (0,1), (1,1).
    incidence = ((0, 1, 2, 5), (2, 3, 0, 7), (4, 5, 6, 1), (6, 7, 4, 3))
    crossings = ((2, 6), (5, 7))
    torus = Torus(2, 2)
    assert torus.legs == list(incidence) and torus.cuts == tuple(map(list, crossings))
    for boundary in torus.boundary:
        assert all(sum(link in cut for link, _ in boundary) % 2 == 0 for cut in crossings)
    count = Counter()
    for energy in range(11):
        for labeling in compositions(energy, 8):
            ways = math.prod(singlets(tuple(labeling[i] for i in vertex)) for vertex in incidence)
            if ways:
                charge = sum((sum(labeling[i] for i in cut) % 2) << j
                             for j, cut in enumerate(crossings))
                count[energy, charge] += ways
    for cut in (8, 10):
        independently = [sum(count[E, e] for E in range(cut + 1)) for e in range(4)]
        computed = [len(enumerate_states(torus, cut, sector=e)) for e in range(4)]
        assert independently == computed
        print(f"E <= {cut}: exact sector multiplicities {computed}")
    assert all(energy % 2 == 0 for energy, _ in count)


def check_coefficients():
    # Coefficient in chi_1^p is the difference of the weight-n and weight-(n+2)
    # multiplicities. Taylor remainder: |chi_1|<=2 and |chi_n|<=n+1.
    nterms = 220
    ts = [(BETA / 2) ** p / math.factorial(p) for p in range(nterms)]
    remainder = 2 * BETA ** nterms / math.factorial(nterms)

    def wilson(n):
        partial = Q(0)
        for p in range(n, nterms, 2):
            k = (p - n) // 2
            partial += ts[p] * (math.comb(p, k) - (math.comb(p, k - 1) if k else 0))
        return partial - (n + 1) * remainder, partial + (n + 1) * remainder

    c_lo, c_hi = c0(BETA)
    f_lo, f_hi = wilson(0)
    assert c_lo <= f_lo <= f_hi <= c_hi
    for n in range(1, 31):
        g_lo, g_hi = wilson(n)
        rlo, rhi = r_ratio(n, BETA)
        assert rlo <= g_lo / f_hi / (n + 1) <= g_hi / f_lo / (n + 1) <= rhi
    t = wilson_tail_sup(BETA, 10)
    assert t > sum((n + 1) ** 2 * r_ratio(n, BETA)[0] for n in range(11, 31))
    print("Independent character-power Taylor enclosures for c0 and r_1..r_30 contained")


def check_rounding():
    ncut = 10
    a = [(k + 1) * from_frac_pair(r_ratio(k, BETA)) for k in range(ncut + 1)]
    raw = up(math.fsum((k + 1) * a[k].hi for k in range(ncut + 1)))
    exact = sum((k + 1) * Q(a[k].hi) for k in range(ncut + 1))
    independent = sum((k + 1) ** 2 * r_ratio(k, BETA)[1] for k in range(ncut + 1))
    print("Raw sup_wN minus exact sum of endpoint products:", Q(raw) - exact)
    print("Raw sup_wN dominates rational Bessel upper at the seed:", Q(raw) >= independent)
    data = json.loads((ROOT / "seed-reimpl" / "fourbyfour_K6_E12.json").read_text())
    K = data["K"]
    F = 16
    m = 2 * K + 15
    r = from_frac_pair(r_ratio(1, BETA)).hi
    c = from_frac_pair(c0(BETA))
    c2 = (c * c).hi
    for twist in (0, 1):
        g = list(map(Q, data[f"m{twist}"]["gamma"]))
        # Products chi_k chi_l have every irrep |k-l|..k+l with step 2.
        coeffs = Counter()
        for k, l in itertools.product(range(len(g)), repeat=2):
            for j in range(abs(k - l), k + l + 1, 2):
                coeffs[j] += g[k] * g[l]
        size = sum(map(abs, coeffs.values()))
        factors = size * (2 * K + 1), c2, m + 2 * K + 1, r, m - 2 * K, m + 1
        s, c2f, d, p, k, divisor = factors
        raw_tail = 2 * (s * c2f * d * p ** k / divisor) ** F
        exact_tail = 2 * (s * Q(c2f) * d * Q(p) ** k / divisor) ** F
        print(f"Raw denominator tail m={twist}, sign vs exact expression:",
              (Q(raw_tail) > exact_tail) - (Q(raw_tail) < exact_tail))
    integer = 2 ** 53 + 1
    print("Mixed float/int upper endpoint loses 1:", Q(I(0.0, integer).hi) == integer - 1)


if __name__ == "__main__":
    check_sectors()
    check_coefficients()
    check_rounding()

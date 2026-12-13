"""Orthonormal Peter–Weyl basis on the 2×2 slice, with doubled spin labels."""
from collections import Counter
from functools import cache
from itertools import product
from math import prod

from shell4 import geometry

LAT = geometry((2, 2))
INCIDENT = tuple(tuple((e, sign) for e in range(LAT.LINKS)
                       for sign, vertex in zip((1, -1), LAT.link_ends(e))
                       if vertex == v) for v in range(LAT.AREA))
SEAMS = tuple(tuple(e for e in range(axis, LAT.LINKS, 2)
                    if LAT.xy(e//2)[axis] == 1) for axis in (0, 1))


def compositions(total, size):
    if size == 1:
        yield (total,)
        return
    for first in range(total+1):
        for rest in compositions(total-first, size-1):
            yield (first, *rest)


@cache
def vertex_spins(spins):
    return tuple(tuple(spins[e] for e, _ in edges if spins[e]) for edges in INCIDENT)


@cache
def singlets(labels):
    """Count couplings ending in doubled total spin zero, by integer fusion."""
    paths = Counter({0:1})
    for n in labels:
        updated = Counter()
        for partial, count in paths.items():
            for final in range(abs(partial-n),partial+n+1,2):
                updated[final] += count
        paths = updated
    count = paths[0]
    assert count == LAT.invariants(labels).shape[-1]
    return count


def configurations(limit):
    for energy in range(0, limit+1, 2):
        for spins in compositions(energy, LAT.LINKS):
            multiplicities = []
            for labels in vertex_spins(spins):
                if sum(labels)%2 or 2*max(labels, default=0) > sum(labels):
                    break
                multiplicities.append(singlets(labels))
            else:
                charge = sum((sum(spins[e] for e in seam)%2)<<axis
                             for axis, seam in enumerate(SEAMS))
                yield energy, charge, spins, tuple(multiplicities)


def basis(limit, charge=0):
    for energy, sector, spins, multiplicities in configurations(limit):
        if sector == charge:
            for channels in product(*(range(d) for d in multiplicities)):
                yield energy, spins, channels


if __name__ == '__main__':
    counts = Counter()
    assignments = Counter()
    for energy, charge, _, multiplicities in configurations(10):
        assignments[energy, charge] += 1
        counts[energy, charge] += prod(multiplicities)
    for energy in range(0, 11, 2):
        row = tuple(counts[energy, charge] for charge in range(4))
        print(energy, row, sum(row), "neutral assignments", assignments[energy, 0])

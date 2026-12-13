"""Enclose the untwisted centre traces on 2x2 for t=2,4."""
from fractions import Fraction
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su2-traces"))

from certify import (I, Interval, SpatialInterval, c0, check_electric_kernel,
                     electric_upper, eta, exp, ratio, roots, sandwich, states,
                     trace, trace_power)


def nonnegative_upper(value):
    return Interval(0, max(0, value.hi)).upper()


def bounds(beta, t):
    area = 4
    space = SpatialInterval(area, beta)
    second = SpatialInterval(area, 2*beta)
    eps = eta(beta)
    scale = (c0(2*beta)/c0(beta)**2*(1+eps)**2/(1-eta(2*beta)))**area
    chosen = states(2, 2, wind=True)
    r = ratio(1, beta)
    assert r.lo >= I(beta/6).hi
    finite, leakage, operator = {}, {}, {}
    for e in range(4):
        block = [state for state in chosen if state[-1] == e]
        if not block:
            finite[e] = leakage[e] = operator[e] = I(0)
            continue
        d = roots(block, beta)
        W = space.matrix(block)
        H = sandwich(W, d)
        V = sandwich(second.matrix(block)*scale - W@W, d)
        finite[e] = trace_power(H, t) if t == 2 else trace_power(H@H, 2)
        if t == 2:
            independent = sum(entry**2 for entry in H.flat)
            assert independent.lo <= finite[e].hi and finite[e].lo <= independent.hi
        leakage[e] = nonnegative_upper(r**4*trace(V))
        operator[e] = trace_power(H, 2).sqrt().upper()

    # ALT bounds the second moment; the operator norm controls higher powers.
    prefix = sum(((n+1)*ratio(n, beta)**2)**length
                 for _, _, _, n, length, _ in chosen)
    moment2 = sum(second.powers(area))*scale
    c2 = nonnegative_upper(moment2*(electric_upper(2, beta, 2)-prefix))
    c = min(c2.sqrt().upper(), ((exp(beta)/c0(beta)*(1+eps))**area*r**4).upper(),
            key=lambda value: value.hi)
    corrections = {}
    for e, y in leakage.items():
        h = operator[e]
        corrections[e] = 2*y if t == 2 else 4*(h*h+h*c+c*c)*y+2*y*y

    def signed(mask):
        lower, upper = I(0), I(0)
        for e, tr in finite.items():
            lo = (tr/(1+eps)**(area*t)).lower()
            hi = ((tr+corrections[e])/(1-eps)**(area*t)).upper()
            if (mask & e).bit_count() % 2:
                lower -= hi
                upper -= lo
            else:
                lower += lo
                upper += hi
        # One common bound on the diagonal remainder, summed over sectors.
        tail = (c**(t-2)*c2/(1-eps)**(area*t)).upper()
        return Interval((lower-tail if mask else lower).lo, (upper+tail).hi)

    # T1 vacuum compression. In the 2D character expansion the spatial
    # seam multiplies the uniform spin n by (-1)^n.
    vac1 = sum((-1)**n * v for n, v in enumerate(space.powers(area)))
    assert vac1.lo > 0
    lower1 = ((vac1/(1+eps)**area)**t).lower()
    return signed, lower1, c2


if __name__ == "__main__":
    check_electric_kernel()
    for beta in map(Fraction, sys.argv[1:]):
        for t in (2, 4):
            signed, lower1, c2 = bounds(beta, t)
            for mask in (0, 1, 2, 3):
                enclosure = signed(mask)
                if mask in (1, 2):
                    assert enclosure == signed(3-mask)
                print(str(beta), t, mask, *enclosure.fmt(12))
            print(str(beta), t, "T1 vacuum lower", lower1.fmt(12)[0],
                  "ALT C2 upper", c2.fmt(12)[1])

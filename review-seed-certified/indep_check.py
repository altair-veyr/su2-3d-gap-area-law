"""Independent exact-rational re-check of the seed-certified claims (review-seed-certified).

Different implementation from seed-certified/certify.py: no isqrt, no logarithm series, no grid
rounding inside the chain.  Every claimed bound e* is checked by exact polynomial inequalities:
  n=2 :  ((U0^2+U1^2)/2)^2 <= mu^4 * T_N(e*)            (T_N = Taylor sum <= exp)
  n=3 :  exists rational r<1 with r^3 <= (T_N(e*/2)-1)^2 and ((1+r)^2/(1+r^2))^16 >= A^36 W(A)^18 W(B)^9
where W(a)=1/(1-(a-1)^2/2), B=A^2 W(A) are kept as exact rationals.
Inputs: JSON floats restored exactly, decimal strings as exact decimals (as in certify.py).
Label of the results: certified with hypotheses (those of the kernels/FB inputs, H2-H5, I1-I3, N1)."""
import json, sys
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SC = ROOT / 'seed-certified'
POINTS = ROOT / 'band-grid-2/runs/points-final.log'

def taylor_low(x, n=12):
    """sum_{k<=n} x^k/k! <= exp(x) for x>=0 (positive terms dropped)."""
    assert x >= 0
    return sum(x**k / factorial(k) for k in range(n + 1))

def W(a):
    assert 1 <= a and (a - 1)**2 < 2
    return 1 / (1 - (a - 1)**2 / 2)

def H16(A):
    """Exact rational M with exp(16 D(2;6,6)) <= M, from A >= exp e(2)."""
    B = A * A * W(A)
    return A**36 * W(A)**18 * W(B)**9

def g16(r):
    return ((1 + r)**2 / (1 + r * r))**16

def check_n3(A, estar, digits=12):
    """True iff the exact chain proves e(3) <= estar from A."""
    s = taylor_low(estar / 2) - 1                 # s <= exp(e*/2)-1
    # largest decimal r with r^3 <= s^2 (bisection on a 10^-digits grid, exact test)
    G = 10**digits
    lo, hi = 0, G
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Q(mid, G)**3 <= s * s: lo = mid
        else: hi = mid
    r = Q(lo, G)
    assert r**3 <= s * s and r < 1
    M = H16(A)
    assert M < 2**16                               # H < 2, so p0 > 1/2 (larger root)
    return g16(r) >= M, r

def e3_bound_exact(A, digits=6):
    """Smallest e on a 10^-digits grid that check_n3 accepts (exact)."""
    G = 10**digits
    lo, hi = 0, G // 2
    assert check_n3(A, Q(hi, G))[0]
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if check_n3(A, Q(mid, G))[0]: hi = mid
        else: lo = mid
    return Q(hi, G)

def numerator(d):
    """x = P442_sup + 2 O^2 + Q^2  (twist tightening of Z442)."""
    _, f, a, _ = d['traces']
    q = (Q(f['Z'][0][1]) - Q(f['Z'][2][0])) / 2
    o = Q(d['odd_422_upper'])
    assert q >= 0 and o >= 0
    return Q(a['P'][1]) + 2 * o * o + q * q

def row(beta):
    for line in POINTS.read_text().splitlines():
        d = json.loads(line)
        if Q(d['beta']) == beta: return d
    raise KeyError(beta)

def n2(tag, beta, estar, dirname=SC):
    t = json.loads((dirname / f'twobytwo_{tag}_N10_EP8.json').read_text())
    f = json.loads((dirname / f'fourbyfour_{tag}_K6_E12.json').read_text())
    assert Q(t['beta']) == Q(f['beta']) == beta
    s = t['sectors']
    U = [Q(s[f'0,{m}']['Y4'][1]) + sum(Q(s[f'{i},{m}']['A4_hi']) for i in (1, 2, 3)) for m in (0, 1)]
    # sanity: the upper endpoints dominate the lower ones, and Y4 <= S2^2 (purity) is consistent
    for m in (0, 1):
        y = s[f'0,{m}']['Y4']; assert Q(y[0]) <= Q(y[1])
        assert Q(y[0]) <= Q(s[f'0,{m}']['S2'][1])**2
    mu = Q(f['m0']['mu'][0]); assert mu > 1 and Q(f['m0']['mu'][0]) <= Q(f['m0']['mu'][1])
    z = (U[0]**2 + U[1]**2) / 2
    ok = z * z <= mu**4 * taylor_low(estar)
    # how tight is the claim: a slightly smaller e* must fail with the same inputs
    tight = not (z * z <= mu**4 * taylor_low(estar - Q(2, 10**12)))
    return ok, tight, [float(v) for v in (U[0], U[1], z, mu)]

if __name__ == '__main__':
    out = []
    p = out.append
    # ---- n = 2 ----
    for tag, beta, estar, margin in [('ray', Q(17, 15), Q('0.004200552666'), Q('0.045799447334')),
                                     ('b1.20', Q(6, 5), Q('0.006384767591'), Q('0.043615232409'))]:
        ok, tight, nums = n2(tag, beta, estar)
        assert margin == Q(1, 20) - estar
        p(f'n=2 beta={beta} archive inputs: U0,U1,Z442sup,mu = {nums}; e<={float(estar):.12f} proved={ok}; '
          f'claim tight to 2e-12={tight}; margin 0.05-e* = {float(margin):.12f} exact')
        rr = Path(__file__).resolve().parent / 'rerun'
        if tag == 'ray' and (rr / 'fourbyfour_ray_K6_E12.json').exists():
            ok2, _, nums2 = n2(tag, beta, estar, rr)
            p(f'n=2 beta={beta} RERUN inputs (review-seed-certified/rerun): {nums2}; e<={float(estar):.12f} proved={ok2}')
    # ---- n = 3 at 17/10, twist-tightened chain ----
    d = row(Q(17, 10))
    _, f, a, c = d['traces']
    x, y, lo = numerator(d), Q(a['Z'][0][1]), Q(c['Z'][0][0])
    A = min(x, y)**2 / lo
    p(f'n=3 beta=17/10: x={float(x):.12f} y={float(y):.12f} Z444inf={float(lo):.12f} A={float(A):.12f}')
    estar = Q('0.042954394972')
    ok, r = check_n3(A, estar)
    p(f'n=3 beta=17/10: e(3)<={float(estar):.12f} proved exactly={ok} (with r={float(r):.12f})')
    bad, _ = check_n3(A, estar - Q(1, 10**9))
    p(f'n=3 beta=17/10: e*-1e-9 also proved? {bad}  (expect False: claim is tight)')
    p(f'n=3 beta=17/10: my own grid-1e-6 bound e(3)<={float(e3_bound_exact(A)):.6f}')
    # plain chain without twist tightening
    A0 = y * y / lo
    p(f'n=3 beta=17/10 plain (no twist): A0={float(A0):.12f}, e(3)<={float(e3_bound_exact(A0)):.6f}')
    # ---- FF alternative, own derivation: D(2;6,6) <= (9/4) log A0 + (9/32) Delta4 ----
    delta = Q(d['FF_upper'])
    M = A0**72 / (1 - delta)**9                     # >= exp(32 D(2;6,6)), exp(D)<=1/(1-D)
    G = 10**6; lo_, hi_ = 0, G // 2
    def ok_ff(e):
        s = taylor_low(e / 2) - 1
        Gr = 10**12; a_, b_ = 0, Gr
        while b_ - a_ > 1:
            m = (a_ + b_) // 2
            if Q(m, Gr)**3 <= s * s: a_ = m
            else: b_ = m
        r = Q(a_, Gr)
        return ((1 + r)**2 / (1 + r * r))**32 >= M
    while hi_ - lo_ > 1:
        m = (lo_ + hi_) // 2
        if ok_ff(Q(m, G)): hi_ = m
        else: lo_ = m
    p(f'n=3 beta=17/10 FF route (no twist, no W): Delta4<={float(delta):.12f}, e(3)<={float(Q(hi_, G)):.6f} (<0.05: {Q(hi_, G) < Q(1, 20)})')
    # combined: twist-tightened A and FF route
    M2 = A**72 / (1 - delta)**9
    p(f'n=3 beta=17/10 FF route with twist-tightened A: H^32 bound {float(M2)**(1/32):.6f} vs W-route H {float(H16(A))**(1/16):.6f}')
    # ---- consistency of the twist ceiling with the FB enclosure at all points ----
    viol = []
    for line in POINTS.read_text().splitlines():
        dd = json.loads(line)
        if numerator(dd) < Q(dd['traces'][2]['Z'][0][0]): viol.append(dd['beta'])
    p(f'twist ceiling x below the FB lower endpoint of Z442 at: {viol or "no beta (consistent at all 36 points)"}')
    print('\n'.join(out))

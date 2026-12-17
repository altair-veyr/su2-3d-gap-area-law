"""RCE referee: independent recomputation of the gap constant from a seed e(s) <= x
(Theorem crit + Proposition tail of paper-new-2026/paper.tex), with Python's decimal module
(libmpdec, 60 digits). exp/ln/sqrt are correctly rounded (half-even) by the library; every
result is widened by one unit in the last place in the needed direction. Different method
from osare-astra-13/check.py (rational series) and review-osare-astra-13/indep.py (dyadic grid).
Usage: .venv/bin/python -I review-cells-to-2/gap_check.py
"""
from decimal import Decimal as D, getcontext, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
getcontext().prec = 60
QUARTER = D(1) / 4

def ulp(x):
    return D(1).scaleb(x.adjusted() - getcontext().prec + 1) if x != 0 else D(1).scaleb(-200)

def up(x): return x + ulp(x)        # x = correctly rounded value -> rigorous upper bound
def dn(x): return x - ulp(x)

def op(f, *a, rnd):
    with localcontext() as c:
        c.rounding = rnd
        return f(*a)
def add_up(a, b): return op(lambda: a + b, rnd=ROUND_CEILING)
def add_dn(a, b): return op(lambda: a + b, rnd=ROUND_FLOOR)
def mul_up(a, b): return op(lambda: a * b, rnd=ROUND_CEILING)   # a,b >= 0
def mul_dn(a, b): return op(lambda: a * b, rnd=ROUND_FLOOR)
def div_up(a, b): return op(lambda: a / b, rnd=ROUND_CEILING)   # b > 0
def div_dn(a, b): return op(lambda: a / b, rnd=ROUND_FLOOR)
def ln_up(x): return up(x.ln())
def ln_dn(x): return dn(x.ln())
def exp_up(x): return up(x.exp())
def exp_dn(x): return dn(x.exp())
def sqrt_dn(x): return dn(x.sqrt())

def pow_up(x, q_hi, q_lo):
    """upper bound of x^q, 0<x<1 (decreasing in q: use q_lo) or x>1 (use q_hi)."""
    l = ln_up(x)
    q = q_lo if l < 0 else q_hi
    return exp_up(mul_up(q, l) if l >= 0 else -mul_dn(q, -l))
def pow_dn(x, q_hi, q_lo):
    l = ln_dn(x)
    q = q_hi if l < 0 else q_lo
    return exp_dn(-mul_up(q, -l) if l < 0 else mul_dn(q, l))

def dinv_up(A):
    """upper bound of r in (0,1/4] with (1+r)^2/(1+r^2) = A, given an upper bound of A."""
    w = add_up(A, D(-1))
    assert 0 < w < 1
    r = div_up(w, add_dn(D(1), sqrt_dn(add_dn(D(1), -mul_up(w, w)))))
    assert r <= QUARTER, ('radius > 1/4', r)
    return r

def expT_up(r, q_hi, q_lo):
    """upper bound of exp T_q(r) = (1+r)^{2q}/(1+r^{2q}) (increasing in q and r)."""
    num = pow_up(add_up(D(1), r), mul_up(D(2), q_hi), mul_dn(D(2), q_lo))
    den = add_dn(D(1), pow_dn(r, mul_up(D(2), q_hi), mul_dn(D(2), q_lo)))
    return div_up(num, den)

def b_up(r):
    """b(r) = (1+r)/(1-r) [ (1+r^2) log(1+r)/r - r log r ], upper bound (r exact decimal)."""
    f1 = div_up(add_up(D(1), r), add_dn(D(1), -r))
    t1 = div_up(mul_up(add_up(D(1), mul_up(r, r)), ln_up(add_up(D(1), r))), r)
    t2 = mul_up(r, -ln_dn(r))
    return mul_up(f1, add_up(t1, t2))

def run(x, s, N):
    r = dinv_up(exp_up(D(x)))                     # rho_s
    best = None
    for n in range(s, N):
        q_hi = div_up(D(n + 1), D(n)); q_lo = div_dn(D(n + 1), D(n))
        u = dinv_up(expT_up(r, q_hi, q_lo))
        v = dinv_up(expT_up(u, q_hi, q_lo))
        g = div_dn(-ln_up(v), D(n))                 # -log(rho_{n+1})/(n+1) = -log(v)/n
        best = g if best is None else min(best, g)
        r = pow_up(v, q_hi, q_lo)                   # rho_{n+1}
    a = r
    ba = b_up(a)
    U = mul_up(a, exp_up(div_up(ba, D(N))))
    assert U <= QUARTER
    c = add_up(ba, b_up(U))
    assert mul_up(a, exp_up(div_up(c, D(N)))) <= QUARTER
    G = add_dn(-ln_up(a), -div_up(mul_up(c, D(N)), D(N - 1)))
    assert G > 0
    gt = div_dn(G, D(N))
    return min(best, gt), best, gt, a

if __name__ == '__main__':
    print('# decimal, prec 60, outward ulp widening')
    print('x  s  N  m_lower(6 dp, floor)  finite_part  tail_part  rho_N')
    for x, s, N in [('0.067', 3, 50), ('0.055111183994', 3, 50), ('0.055112', 3, 50),
                    ('0.061198705844', 3, 50), ('0.061199', 3, 50), ('0.060279', 3, 50), ('0.053459634245', 3, 50)]:
        m, fin, tl, a = run(x, s, N)
        fl = lambda y: str(op(lambda: y.quantize(D('0.000001')), rnd=ROUND_FLOOR))
        print(x, s, N, fl(m), fl(fin), fl(tl), f'{float(a):.6e}')

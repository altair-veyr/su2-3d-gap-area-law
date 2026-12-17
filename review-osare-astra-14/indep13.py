"""Independent referee check of osare-astra-13 (OSA13), written from scratch.

Exact rationals (fractions.Fraction) with outward rounding to the dyadic grid 2^-K.
* exp: argument halving + Taylor with Lagrange remainder, then repeated squaring;
* log: NOT a series -- a double-precision guess is verified by exp() on both sides
  (exp(lo) <= y <= exp(hi)  =>  log y in [lo, hi]);
* sqrt: integer isqrt with verification by squaring;
* d^{-1}: closed form r = w/(1+sqrt(1-w^2)), w = e^D - 1 (smaller root of
  (1+r)^2 = A(1+r^2)), checked again by substitution.
No third-party packages. Single thread.
"""
from fractions import Fraction as Q
from math import isqrt, log as flog, factorial
import sys

K = 160                     # grid 2^-160
G2 = 1 << K

def rd(x):                  # round down to grid
    return Q((x.numerator * G2) // x.denominator, G2)

def ru(x):                  # round up to grid
    return Q(-((-x.numerator * G2) // x.denominator), G2)

# ---------- exp ----------
def _exp_small(t, up):
    """exp(t), |t| <= 1/8, Taylor to degree 40, remainder <= 2|t|^41/41!."""
    s = Q(0); term = Q(1)
    for k in range(41):
        s += term
        term = term * t / (k + 1)
    rem = 2 * abs(t) ** 41 / factorial(41)
    return ru(s + rem) if up else rd(s - rem)

def exp_b(x, up):
    """rigorous upper (up=True) or lower bound of exp(x), x rational."""
    j = 0
    t = Q(x)
    while abs(t) > Q(1, 8):
        t /= 2; j += 1
    v = _exp_small(t, up)
    assert v > 0
    for _ in range(j):
        v = ru(v * v) if up else rd(v * v)
    return v

# ---------- log by verified inversion ----------
def log_iv(y):
    """[lo, hi] with lo <= log(y) <= hi, y > 0 rational."""
    y = Q(y); assert y > 0
    # double guess (handles tiny / huge y through numerator/denominator logs)
    fy = float(y)
    g = flog(fy) if 1e-300 < fy < 1e300 else flog(y.numerator) - flog(y.denominator)
    eps = 1e-30 + 4e-15 * max(1.0, abs(g))
    lo = rd(Q(g) - Q(eps)); hi = ru(Q(g) + Q(eps))
    assert exp_b(lo, True) <= y <= exp_b(hi, False), 'log verification failed'
    # refine by bisection to ~2^-100 so that widths do not limit anything below
    for _ in range(40):
        m = rd((lo + hi) / 2)
        if exp_b(m, True) <= y:
            lo = m
        elif exp_b(m, False) >= y:
            hi = m
        else:
            break
    return lo, hi

def log_lo(y): return log_iv(y)[0]
def log_hi(y): return log_iv(y)[1]

# ---------- sqrt ----------
def sqrt_lo(x):
    x = Q(x); s = Q(isqrt((x.numerator * G2 * G2) // x.denominator), G2)
    assert s * s <= x
    return s

# ---------- d, d^{-1}, T_q ----------
def dinv_up(A):
    """upper bound of the r in [0,1] with (1+r)^2/(1+r^2) = A (A rational, 1<A<2)."""
    w = Q(A) - 1
    assert 0 < w < 1
    r = ru(w / (1 + sqrt_lo(1 - w * w)))
    assert (1 + r) ** 2 >= Q(A) * (1 + r * r), 'substitution check'
    assert r <= Q(1, 4), ('radius above 1/4', float(r))
    return r

def powq_up(x, q):          # x^q, x>0
    return exp_b(ru(q * log_hi(x)), True)

def powq_lo(x, q):
    return exp_b(rd(q * log_lo(x)), False)

def expT_up(r, q):          # upper bound of exp(T_q(r)) = (1+r)^{2q}/(1+r^{2q})
    return ru(powq_up(1 + r, 2 * q) / (1 + powq_lo(r, 2 * q)))

def step(r, n):
    """from r >= r_n (e(n) <= d(r_n)) return (v_up, r_{n+1} up)."""
    q = 1 + Q(1, n)
    u = dinv_up(expT_up(r, q))
    v = dinv_up(expT_up(u, q))
    return v, powq_up(v, q)

# ---------- tail (OSA13 section 2) ----------
def b_up(r):
    """b(r) = (1+r)/(1-r) [ (1+r^2) log(1+r)/r - r log r ], upper bound."""
    assert 0 < r <= Q(1, 4)
    return ru((1 + r) / (1 - r) * ((1 + r * r) * log_hi(1 + r) / r - r * log_lo(r)))

def tail(a, N):
    """returns lower bound of G (so that m_M > G/N for all M >= 2N), or None."""
    U = ru(a * exp_b(ru(b_up(a) / N), True))
    if U > Q(1, 4):
        return None
    c = ru(b_up(a) + b_up(U))
    if a * exp_b(ru(c / N), True) > Q(1, 4):
        return None
    G = rd(-log_hi(a) - c * Q(N, N - 1))
    return G if G > 0 else None

def run(x, s, N):
    """e(s) <= x  ->  lower bound on m_M for every M >= 2s."""
    r = dinv_up(exp_b(Q(x), True))
    best = None
    for n in range(s, N):
        v, r = step(r, n)
        gap = rd(-log_hi(v) / n)         # m_M >= -log(v)/n for 2n<=M<=2n+2
        best = gap if best is None else min(best, gap)
    G = tail(r, N)
    assert G is not None, 'tail fails'
    g_tail = rd(G / N)
    best = g_tail if best is None else min(best, g_tail)
    return best, r

def fl(x, d=6):
    x = Q(x); return '%d.%0*d' % (int(x), d, int((x - int(x)) * 10 ** d))

if __name__ == '__main__':
    print('# independent check, grid 2^-%d' % K)
    print('x s N  gap_lower  s*gap_lower')
    rows = [('0.055111183994', 3, 50), ('0.055112', 3, 50), ('0.07583', 3, 50),
            ('0.11', 3, 50), ('0.12', 4, 50), ('0.125', 6, 50),
            ('0.05', 100, 100), ('0.07583', 100, 100), ('0.12', 100, 100),
            ('0.13', 3000, 3000), ('0.1301', 20000, 20000)]
    extra = [('0.067', 3, 50),                 # cells-to-2 cell threshold, e(3)
             ('0.053459634238', 3, 50),        # cell [1.80,1.81], e(3)
             ('0.044888407760', 4, 50),        # FB row I_3: e(4) <= Delta(4)
             ('0.0615', 4, 50),                # tail-t25 band [1.6,1.80725], e(4)
             ('0.033876918202', 5, 50)]        # e(5;2), review-seed-3x3 sec. 6
    which = sys.argv[1:] or ['main', 'extra', 'double', 'nmax']
    if 'main' in which:
        for x, s, N in rows:
            g, _ = run(x, s, N)
            print(x, s, N, fl(g), fl(s * g))
    if 'extra' in which:
        print('# extra rows (referee)')
        for x, s, N in extra:
            g, _ = run(x, s, N)
            print(x, s, N, fl(g), fl(s * g))
    if 'double' in which:
        r = dinv_up(exp_b(Q('0.07583'), True))
        for n in (3, 4, 5):
            _, r = step(r, n)
        # e(6) <= d(r_6) = log((1+r)^2/(1+r^2))
        e6 = log_hi(ru((1 + r) ** 2 / (1 + r * r)))
        print('# e(3k)<=0.07583 => e(6k) <=', fl(e6, 9), ' < 0.0388:', e6 < Q('0.0388'),
              ' margin 0.07583-0.0388 =', Q('0.07583') - Q('0.0388'))

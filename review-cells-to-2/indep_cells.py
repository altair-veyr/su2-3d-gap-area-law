"""RCE referee: independent exact-rational recomputation of the cell bound of cells-to-2/ (OSA11).

Written from the mathematics (README sec. Cell) and NOT importing any project module:
  * own Bessel series I_nu(x) (exact rationals, tail <= 2 * first omitted term);
  * own 6x6 torus denominator den(x) = sum_m (h_m/(m+1))^36, h_m = coefficients of g^2/w per face,
    with own Clebsch-Gordan rule and own rigorous tail in m (I_nu <= (x/2)^nu I_0 / nu!);
  * own directed logarithms (float guess, certified by rational Taylor bounds of exp);
  * inputs: Z_hi (ref/plus JSON), mu_lo (ray JSON), num_lo, slope, gamma (mid JSON) -- data only.
For each cell [a,b], c=(a+b)/2:
  E(x) = 2 log h(x) + 432 log C(x) + 6 log den(x) - 6 [log num(c) + 72 log C(c) + c s log(x/c)],
  s = slope upper at x=a, lower at x=b; C = 2 I_1/beta.
Prints upper bounds of E(a), E(b), the node ceilings 2 log h - 6 log mu, and margins 0.067 - max.
Usage (from mass_gap_YM/): .venv/bin/python -I review-cells-to-2/indep_cells.py
"""
import json, math, sys
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache

ROOT = Path(__file__).resolve().parents[1]
S, OUT = ROOT / 'seed-3x3', ROOT / 'cells-to-2' / 'out'
NODES = [1800, 1810, 1827, 1855, 1882, 1907, 1930, 1951, 1970, 1986, 2000]
LIMIT = Q(67, 1000)
DEN = 10 ** 45          # outward rounding grid for intermediate rationals

def rdn(x): return Q(math.floor(x * DEN), DEN)
def rup(x): return Q(math.ceil(x * DEN), DEN)

# ---------- Bessel ----------
@lru_cache(None)
def besselI(nu, x):
    """(lo, hi) of I_nu(x), x rational > 0, x <= 4."""
    h2 = (x / 2) ** 2
    t = (x / 2) ** nu / math.factorial(nu)
    s, k = Q(0), 0
    while True:
        s += t
        t = t * h2 / ((k + 1) * (k + 1 + nu))
        k += 1
        # ratio of later terms <= h2/((k+1)(k+1+nu)) <= 1/2 once k is large: tail <= 2 t
        if k > 10 and h2 / ((k + 1) * (k + 1 + nu)) <= Q(1, 2) and t < Q(1, 10 ** 60):
            return rdn(s), rup(s + 2 * t)

def C0(x):
    lo, hi = besselI(1, x)
    return rdn(2 * lo / x), rup(2 * hi / x)

def rn(n, x):
    """(lo, hi) of r_n = I_{n+1}/I_1."""
    a, b = besselI(n + 1, x), besselI(1, x)
    return rdn(a[0] / b[1]), rup(a[1] / b[0])

# ---------- intervals of rationals ----------
def imul(a, b):
    p = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return min(p), max(p)
def iadd(a, b): return a[0] + b[0], a[1] + b[1]
def iscale(q, a): return (q * a[0], q * a[1]) if q >= 0 else (q * a[1], q * a[0])

def cg(j, n, m):
    """chi_j chi_n contains chi_m (labels = 2*spin)."""
    return abs(j - n) <= m <= j + n and (j + n + m) % 2 == 0

def den_hi(gamma, x, F=36, M=40):
    """Upper bound of int prod_faces g^2/w on the periodic 6x6 slice (F faces)."""
    K = len(gamma) - 1
    G = [sum((gamma[k] * gamma[l] for k in range(K + 1) for l in range(K + 1) if cg(k, l, j)), Q(0))
         for j in range(2 * K + 1)]
    c0 = C0(x)
    c02 = (c0[0] ** 2, c0[1] ** 2)
    b = []
    for n in range(M + 2 * K + 1):
        r = rn(n, x)
        b.append(iscale((-1) ** n * (n + 1), imul(c02, r)))
    total = Q(0)
    for m in range(M + 1):
        h = (Q(0), Q(0))
        for j in range(2 * K + 1):
            for n in range(abs(m - j), m + j + 1):
                if cg(j, n, m):
                    h = iadd(h, iscale(G[j], b[n]))
        a = max(abs(h[0]), abs(h[1])) / (m + 1)
        total += rup(a ** F)
    # tail m > M: |h_m| <= sG c0^2 (4K+1) (n0+1) rho_{n0}, n0 = m-2K, rho_n = (x/2)^{n+1} I0/((n+1)! I1) >= r_n
    # ((n+1) rho_n decreasing for x <= 2); B_m = that/(m+1); B_{m+1}/B_m <= 1/2 for m-2K >= 1.
    sG = sum(abs(g) for g in G)
    I0, I1 = besselI(0, x), besselI(1, x)
    def B(m):
        n0 = m - 2 * K
        rho = (x / 2) ** (n0 + 1) * I0[1] / (math.factorial(n0 + 1) * I1[0])
        return sG * c02[1] * (4 * K + 1) * (n0 + 1) * rho / (m + 1)
    assert x <= 2 and M + 1 - 2 * K >= 1 and B(M + 2) <= B(M + 1) / 2
    tail = 2 * B(M + 1) ** F
    return rup(total + tail), tail

# ---------- directed logs ----------
def exp_lo(t):
    """lower bound of exp(t), t rational, |t| <= 8."""
    if t < 0:
        return 1 / exp_hi(-t)
    s, term = Q(0), Q(1)
    for k in range(60):
        s += term
        term = term * t / (k + 1)
    return s
def exp_hi(u):
    """upper bound of exp(u), 0 <= u <= 8."""
    if u < 0:
        return 1 / exp_lo(-u)
    s, term = Q(0), Q(1)
    K = 60
    for k in range(K):
        s += term
        term = term * u / (k + 1)
    # remainder <= term * 1/(1 - u/(K+1))
    return s + term / (1 - u / (K + 1))
def log_up(x):
    x = Q(x); assert x > 0
    g = Q(math.log(x.numerator) - math.log(x.denominator)) if x.denominator > 10**300 or x.numerator > 10**300 else Q(math.log(float(x)))
    eps = Q(1, 10 ** 14)
    for _ in range(6):
        if exp_lo(g + eps) >= x:
            return g + eps
        eps *= 10
    raise ValueError
def log_dn(x):
    x = Q(x); assert x > 0
    g = Q(math.log(float(x)))
    eps = Q(1, 10 ** 14)
    for _ in range(6):
        if exp_hi(g - eps) <= x:
            return g - eps
        eps *= 10
    raise ValueError
def log_dn_small(y):
    """lower bound of log(y) for y close to 1 with relative accuracy (needed for log(x/c))."""
    y = Q(y); assert y > 0
    g = Q(math.log1p(float(y - 1)))
    eps = Q(1, 10 ** 18)
    for _ in range(8):
        if exp_hi(g - eps) <= y:
            return g - eps
        eps *= 10
    raise ValueError

# ---------- inputs ----------
def load(p): return json.loads(Path(p).read_text())
def node_inputs(i):
    b = Q(i, 1000)
    if i in (1800, 1810, 2000):
        p, r = {1800: ('plus18.json', 'ray18.json'), 1810: ('plus181.json', 'ray181.json'),
                2000: ('out_beta2/ref.json', 'ray6.json')}[i]
        s, ray = load(S / p), load(S / r)
    else:
        s, ray = load(OUT / str(i) / 'ref.json'), load(OUT / str(i) / 'ray6.json')
        assert (s['P'], s['R'], s['N'], s['states'], ray['degree']) == (8, 16, 11, 142177, 6)
    assert Q(s['beta']) == b and Q(ray['beta']) == b and ray['L'] == 6
    U, T = Q(s['0']['Z_hi']), Q(s['1']['Z_hi'])
    h = (U * U + T * T) / 2
    return h, Q(ray['mu_lo']), (s.get('P'), s.get('R'))

def main():
    rows = []
    data = {i: node_inputs(i) for i in NODES}
    print('node ceilings e(3) <= 2 log h - 6 log mu_lo   [cert. with hyp.]')
    for i in NODES:
        h, mu, pr = data[i]
        e = 2 * log_up(h) - 6 * log_dn(mu)
        print(f'  {i}: (P,R)={pr}  h={float(h):.12f}  mu_lo={float(mu):.12f}  e3 <= {math.ceil(e * 10**12)}e-12')
    print('cells')
    worst = None
    for a, b in zip(NODES, NODES[1:]):
        c = Q(a + b, 2000)
        mid = load(ROOT / 'cells-to-2' / 'mid1805.json') if a == 1800 else load(OUT / str(a) / 'mid.json')
        assert Q(mid['beta']) == c and mid['L'] == 6 and mid['degree'] == (5 if a == 1800 else 6)
        gamma = [Q(g) for g in mid['gamma']]
        num = Q(mid['num_lo']); s_lo, s_hi = Q(mid['slope'][0]), Q(mid['slope'][1])
        assert 0 < s_lo <= s_hi and num > 0
        C0c = C0(c)
        logNc = log_dn(num) + 72 * log_dn(C0c[0])
        E = []
        for k in (a, b):
            x = Q(k, 1000)
            h = data[k][0]
            dh, tail = den_hi(gamma, x)
            s = s_hi if x < c else s_lo
            L = logNc + c * s * log_dn_small(x / c)
            val = 2 * log_up(h) + 432 * log_up(C0(x)[1]) + 6 * log_up(dh) - 6 * L
            E.append((val, dh, tail))
        e = max(E[0][0], E[1][0])
        margin = LIMIT - e
        rows.append((a, b, E[0][0], E[1][0], margin))
        print(f'  [{a},{b}] c={c}  den(a)<={float(E[0][1]):.14f} den(b)<={float(E[1][1]):.14f} '
              f'(tail<= {float(E[0][2]):.1e})  E(a)<= {math.ceil(E[0][0]*10**12)}e-12  E(b)<= {math.ceil(E[1][0]*10**12)}e-12  '
              f'margin>= {math.floor(margin*10**12)}e-12  {"PASS" if margin >= 0 else "FAIL"}')
        worst = margin if worst is None else min(worst, margin)
    print('min margin >=', f'{math.floor(worst*10**12)}e-12', 'COVERED' if worst >= 0 else 'NOT COVERED')
    json.dump([[a, b, str(ea), str(eb), str(m)] for a, b, ea, eb, m in rows],
              open(Path(__file__).with_name('indep_cells.json'), 'w'), indent=1)

if __name__ == '__main__':
    main()

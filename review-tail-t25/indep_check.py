"""Independent exact-rational check of tail-t25 (OSA9).  Referee Claude Opus 5.5, 14 Dec 2026.

Run from review-tail-t25/ with ../.venv/bin/python -B indep_check.py  (one thread, < 10 s).
Written from the README statements, NOT from tail-t25/bounds.py.  Different technique:
every bound is a *certificate check*: a candidate rational (from a float, nudged outward) is
accepted only after an exact inequality in Fractions proves it is on the safe side
(no isqrt, no bisection, no rounding grid in the transfer chain):
  A >= exp(x)            <=  log_lower(A) >= x           (atanh series, truncated => lower)
  R >= r(A)              <=  c = 2/(1+R)-1 >= 0 and c^2 <= 2/A-1
  Y >= X^(p/q)           <=  Y^q >= X^p                  (integer powers, exact)
  E >= 2 log(1+t)        <=  exp_lower(E/2) >= 1+t       (Taylor, truncated => lower)
Inputs: band-grid-2/runs/{points,cells}-final.log (read only), e(4; 9/5) from review-seed-certified-t22.
"""
from fractions import Fraction as Q
from math import factorial, exp, log, sqrt
from pathlib import Path
import json, random, functools
print = functools.partial(print, flush=True)
assert __debug__
RUNS = Path('../band-grid-2/runs')

# ---------------------------------------------------------------- elementary outward bounds
def exp_lower(y, K=30):
    y = Q(y); assert y >= 0
    return sum(y**k / factorial(k) for k in range(K + 1))
def exp_upper(y, K=30):                       # 0 <= y <= 1: Lagrange remainder <= e*y^(K+1)/(K+1)! <= 3 y^(K+1)/(K+1)!
    y = Q(y); assert 0 <= y <= 1
    return exp_lower(y, K) + 3 * y**(K + 1) / factorial(K + 1)
def log_lower(A, K=40):                       # A >= 1, log A = 2 atanh(u), all terms >= 0
    A = Q(A); assert A >= 1; u = (A - 1) / (A + 1)
    return 2 * sum(u**(2 * k + 1) / (2 * k + 1) for k in range(K + 1))
def log_upper(A, K=40):                       # tail of 2 sum u^(2k+1)/(2k+1) <= 2 u^(2K+3)/((2K+3)(1-u^2))
    A = Q(A); assert A >= 1; u = (A - 1) / (A + 1)
    return log_lower(A, K) + 2 * u**(2 * K + 3) / ((2 * K + 3) * (1 - u * u))
def fl_up(v, rel=Q(1, 10**13)):               # rational slightly above a positive float
    return Q(v) * (1 + rel)
def c0_bounds(b, K=60):                       # c0 = 2 I1(b)/b = sum (b^2/4)^k/(k!(k+1)!)
    b = Q(b); a = b * b / 4
    t = [a**k / (factorial(k) * factorial(k + 1)) for k in range(K + 2)]
    rho = a / ((K + 2) * (K + 3)); assert rho < Q(1, 2)
    return sum(t[:K + 1]), sum(t[:K + 1]) + t[K + 1] / (1 - rho)
def dc0_upper(b, K=60):                       # c0'(b) = sum k (b/2)^(2k-1)/(k!(k+1)!)
    b = Q(b); a = b * b / 4
    t = [k * a**k * 2 / b / (factorial(k) * factorial(k + 1)) for k in range(K + 2)]
    rho = a / ((K + 2) * (K + 3)) * Q(K + 2, K + 1); assert rho < Q(1, 2)
    return sum(t[:K + 1]) + t[K + 1] / (1 - rho)

# ---------------------------------------------------------------- Sec. 2 chain, certificate style
def r_float(A): return 2 / (1 + sqrt(2 / A - 1)) - 1
def check_R(A, R):
    c = 2 / (1 + R) - 1
    return A < 2 and c >= 0 and c * c <= 2 / A - 1
def transfer(x, s, n):
    """Return a rational E with e(n) <= E, given e(s) <= x (README Sec. 2), all steps checked exactly."""
    x = Q(x)
    A = fl_up(exp(float(x))); assert log_lower(A) >= x
    As = [A]
    for _ in range(2):
        R = fl_up(r_float(float(A))); assert check_R(A, R)
        A1 = fl_up((1 + float(R))**(2 * n / s)); assert A1**s >= (1 + R)**(2 * n)
        A = A1; As.append(A)
    R = fl_up(r_float(float(A))); assert check_R(A, R)
    t = fl_up(float(R)**(n / s)); assert t**s >= R**n
    E = fl_up(2 * log(1 + float(t)), Q(1, 10**11)); assert exp_lower(E / 2) >= 1 + t
    return E, As
def transfer_float(x, s, n):
    A = exp(x)
    for _ in range(2):
        if A >= 2: return float('inf')
        A = (1 + r_float(A))**(2 * n / s)
    if A >= 2: return float('inf')
    return 2 * log(1 + r_float(A)**(n / s))
def sup_x(s, n, target=0.05):
    lo, hi = 0.0, 0.2
    for _ in range(60):
        m = (lo + hi) / 2
        (lo, hi) = (m, hi) if transfer_float(m, s, n) < target else (lo, m)
    return lo

# ---------------------------------------------------------------- OSA5 rank-two purity step
def W(A):
    A = Q(A); assert 1 <= A < 2
    return 1 / (1 - (A - 1)**2 / 2)
def ceil_grid(v, g=10**70): return Q(-((-v.numerator * g) // v.denominator), g)
def step(A):                                  # A >= exp e(l)  ->  (W(C) >= exp e(2l), Delta_{2l} upper)
    a = W(A); B = ceil_grid(A * A * a); b = W(B); C = ceil_grid(B * B * b); w = W(C)
    return ceil_grid(w), ceil_grid(a**4 * b * b * w - 1)

def main():
    pts = {Q(p['beta']): p for p in map(json.loads, (RUNS / 'points-final.log').read_text().splitlines())}
    cells = [json.loads(l) for l in (RUNS / 'cells-final.log').read_text().splitlines()]
    print('== 0. inputs')
    edge = Q(8, 5); worst = Q(0)
    for c in cells:
        a, b = map(Q, c['cell']); assert a == edge < b; edge = b; worst = max(worst, Q(c['FF_upper']))
    print(f'23 cells contiguous on [8/5, {edge}] : {len(cells)} cells, max FF_upper = {worst} (<= 0.04489: {worst <= Q("0.04489")})')
    b, a = Q(9, 5), Q(1, 20)
    d18 = Q(pts[b]['FF_upper']); print(f'FF_upper(9/5) = {d18}  <= 0.04043: {d18 <= Q("0.04043")}')
    for t in (b - a, b, b + a): print(f'  beta={t} source: {pts[t]["source"]}; Z444 mask0 = {pts[t]["traces"][3]["Z"][0]}')

    print('== 1. bridge in beta')
    zr = lambda t, i: Q(pts[t]['traces'][3]['Z'][0][i]) * c0_bounds(t)[i]**192   # raw Z_444 bound (i=0 lower, 1 upper)
    ratio = zr(b - a, 1) * zr(b + a, 1) / zr(b, 0)**2                            # >= B_444^2
    B444sq = ratio; B488 = ratio**2 * exp_upper(Q('0.04043') / 2)
    print(f'B_444 <= sqrt({float(ratio):.12f}) = {sqrt(float(ratio)):.9f};  B_444 <= 1.09: {ratio <= Q("1.09")**2}')
    print(f'B_488 <= {float(B488):.13f}  ; claimed 1.436628124932 is an upper bound: {B488 <= Q("1.436628124932")}')
    Bc = Q('1.436628124932'); e4b = Q('0.012309597711'); h = Q('0.00725')
    x = 2 * e4b + 4 * (Bc - 1) * (h / a)**2
    print(f'e(4; 1.8 +- 0.00725) <= {float(x):.15f}; <= 0.061339620729: {x <= Q("0.061339620729")}; <= 0.0615: {x <= Q("0.0615")}')
    hmax = float(a) * sqrt((0.0615 - 2 * float(e4b)) / (4 * float(Bc - 1)))
    print(f'[numerical] largest h with bound <= 0.0615: {hmax:.6f}')
    print('toy test of F(b+h)+F(b-h)-2F(b) <= 2(h/a)^2(B-1) on random discrete laws (numerical):', end=' ')
    random.seed(7); worst = -1e9
    for _ in range(3000):
        k = random.randint(2, 30); S = [random.uniform(-50, 50) for _ in range(k)]; w = [random.random() for _ in range(k)]
        aa = random.uniform(0.001, 0.2); hh = aa * random.random()
        def F(beta):
            m = max(beta * s for s in S); return m + log(sum(wi * exp(beta * s - m) for wi, s in zip(w, S)))
        Bq = exp((F(aa) + F(-aa)) / 2 - F(0))
        worst = max(worst, (F(hh) + F(-hh) - 2 * F(0)) - 2 * (hh / aa)**2 * (Bq - 1))
    print(f'max(lhs - rhs) = {worst:.3e} (must be <= 0)')

    print('== 2. size change (s -> n), exact certificate chain')
    rows = [('1.6-1.80', 4, 5, '0.04489', '0.032624'), ('1.6-1.80725', 4, 5, '0.0615', '0.049740'),
            ('2', 3, 5, '0.067', '0.049331'), ('2.4', 3, 6, '0.064', '0.049918'), ('2.8', 3, 7, '0.058', '0.049658'),
            ('3.2', 3, 8, '0.051', '0.047449'), ('3.2', 4, 8, '0.064', '0.049918')]
    for beta, s, n, xs, claim in rows:
        E, As = transfer(xs, s, n)
        print(f'beta {beta:12s} s={s} n={n} x={xs:7s}: e(n) <= {float(E):.12f}  (claimed {claim}: {E <= Q(claim)}; '
              f'A0,A1,A2 = {", ".join("%.6f" % float(v) for v in As)}); [numerical] sup x for e(n)<0.05: {sup_x(s, n):.6f}')
    print('spectral lemmas of Sec. 2, random probability vectors (numerical):', end=' ')
    random.seed(3); w1 = w2 = -1e9
    for _ in range(20000):
        k = random.randint(2, 40); p = sorted((random.random()**random.choice([1, 4, 12]) for _ in range(k)), reverse=True)
        p[0] += random.choice([0, 1, 5, 40]); z = sum(p); p = [v / z for v in p]
        A = 1 / sum(v * v for v in p)
        if A >= 2: continue
        r = r_float(A); w1 = max(w1, 1 / p[0] - (1 + r))
        q = random.choice([1.25, 5 / 3, 2, 7 / 3, 8 / 3, 2.0001])
        en = 2 * log(sum(v**q for v in p)) - log(sum(v**(2 * q) for v in p))
        w2 = max(w2, en - 2 * log(1 + r**q))
    print(f'max(1/p0-(1+r)) = {w1:.2e}, max(e_n - 2log(1+r^q)) = {w2:.2e} (both must be <= 0)')

    print('== 3. purity step, tail and K')
    A = fl_up(exp(0.0615)); assert log_lower(A) >= Q('0.0615')
    w, d = step(A)
    print(f'e(8) <= W(C)-1 = {float(w - 1):.12f}; claimed 0.045668689257 >= : {w - 1 <= Q("0.045668689257")}')
    eps = Q(1, 10**20); wi, di = step(1 + eps)
    print(f'invariance at 1+1e-20: W(C)-1 = {float(wi - 1):.3e} (<=1e-20: {wi - 1 <= eps}), Delta <= {float(di):.3e} (<=2e-39: {di <= Q(2, 10**39)})')
    L = 4
    while True:
        A, d = step(A); L *= 2
        if A <= 1 + eps: break
    rest = Q(2, 10**39) * Q(1, 64) / (1 - Q(1, 8))
    delta = d / 8 + rest                          # delta_L = Delta_L/8 + sum_{j>=1} Delta_{2^j L}/8^(j+1)
    print(f'L = {L}: delta_L <= {float(delta):.6e} (claimed 3.17e-26: {delta <= Q("3.17e-26")})')
    N = 640; dN = delta * Q(N, L)**3; K = Q('1.808') * N**3
    print(f'N = 640: delta <= {float(dN):.6e} (claimed 6.20e-26: {dN <= Q("6.20e-26")}); '
          f'K = 0.000167 valid: {Q("0.000167")**2 >= K * K * 2 * dN}')
    def delta4(x, D4):
        A = fl_up(exp(float(x))); assert log_lower(A) >= Q(x)
        tot = Q(D4) / 8
        for j in range(1, 8):
            A, v = step(A); tot += v / 8**(j + 1)
        assert A <= 1 + eps
        return tot + Q(1, 10**39)
    D4 = max(delta4('0.04489', '0.04489'), 2 * delta4('0.01231', '0.04043') + Q('0.18') * (h / a)**2)
    d5 = D4 * Q(5, 4)**3
    print(f'delta_4 <= {float(D4):.9f} (claimed 0.013962: {D4 <= Q("0.013962")}); K at N=5: 52.779 valid: '
          f'{Q("52.779")**2 >= (Q("1.808") * 125)**2 * 2 * d5}')
    e416 = Q('0.001038289587'); D416 = Q(pts[Q(8, 5)]['FF_upper'])
    d416 = delta4(e416, D416)
    print(f'[cert, from inputs] node (4, 1.6): Delta_4 <= {D416}, delta_4(1.6) <= {float(d416):.9f}; '
          f'delta_5(1.6) <= (5/4)^3 delta_4 = {float(d416 * Q(125, 64)):.9f}  (1/160 = 0.00625)')
    print('-- global bound on [1.6,3]')
    lo16, _ = c0_bounds(Q('1.6')); print(f'log c0(1.6) >= {float(log_lower(lo16)):.9f} >= 0.3: {log_lower(lo16) >= Q("0.3")}')
    m12 = dc0_upper(12) / c0_bounds(12)[0]; print(f'(log c0)\'(12) <= {float(m12):.9f} < 0.88: {m12 < Q("0.88")}')
    for N in range(5, 9):
        KN = min(Q(3), Q(2 * N, 5)) * N**3 * (Q('0.88') - Q(1, 8) * (1 - Q(1, N)))
        print(f'N={N}: K_N = {float(KN):.4f}')
    l54 = (log_lower(Q(5, 4)), log_upper(Q(5, 4)))
    thr = (1 / (480 * l54[1]), 1 / (480 * l54[0]))
    thr_eta = ((Q(1, 160) - Q('0.022') / 7) / (3 * l54[1]),)
    print(f'threshold K < 1/(480 log 5/4) in [{float(thr[0]):.9f}, {float(thr[1]):.9f}]; with eta = 0.022/7 (OSA5): K < {float(thr_eta[0]):.6f}')
    print(f'ratio K_5/thr = {float(Q(195) / thr[1]):.3e}, K_8/thr = {float(Q("1183.68") / thr[1]):.3e}')

    print('== 4. which rays (t = n/beta for e-seeds; t\' = q n/beta for P3* via OSA5, q=4 if x<=0.05, 16 if x<=0.069)')
    for name, n, b0, b1, x in [('e(4) cells', 4, '1.6', '1.8', 0.04489), ('e(4) bridge', 4, '1.6', '1.80725', 0.0615),
                              ('e(5) transfer', 5, '1.6', '1.80725', 0.049740), ('e(8) purity', 8, '1.6', '1.80725', 0.045669)]:
        q = 4 if x <= 0.05 else 16
        print(f'{name:14s} n={n} beta in [{b0},{b1}]: t in [{n/float(b1):.4f}, {n/float(b0):.4f}];  P3* size {q*n}: '
              f"t' in [{q*n/float(b1):.3f}, {q*n/float(b0):.3f}]")
    for ts in (Q(5, 2), Q(20, 9)):
        nodes = [(N, N / ts) for N in range(3, 9)]
        print(f'ray t*={ts}: nodes ' + ', '.join(f'(N={N}, beta={float(bb):.4f}{" *" if Q(8,5) <= bb <= Q("1.80725") else ""})' for N, bb in nodes)
              + '   (* = inside the certified band)')

    print('== 5. exploratory: corrected OSA8 e(4) bound at the archive points 1.85 and 1.90')
    src = Path('../review-seed-certified-t22/indep_check.py').read_text().splitlines()
    ns = {}; exec('\n'.join(src[:113]), ns)          # definitions only (FF map, n4c), reviewed code, not modified
    for beta in (Q(9, 5), Q(37, 20), Q(19, 10)):
        f, A0, Wt, o, Lt, ch, FFu = ns['n4c'](beta)
        e4 = ns['mlog1m_hi'](ns['hi'](1 - 1 / Wt)) + ch
        line = f'beta={float(beta):.2f}: FF={float(FFu):.6f} e(4) <= {float(e4):.9f}'
        if e4 < Q('0.0618'):
            E, _ = transfer(ceil_grid(e4, 10**12), 4, 5); line += f' -> e(5) <= {float(E):.9f}'
        print(line)

if __name__ == '__main__':
    main()

def cp_conclusion_on_cells():
    """delta(5^3; beta) <= (5/4)^3 delta_4, delta_4 <= Delta_4/8 + sum_j Delta_{4 2^j}/8^(j+1), e(4) <= Delta_4 (cells)."""
    print('== 6. CP\' conclusion in delta form on the cells: delta(5^3) <= (125/64) delta_4 < 1/160 ?')
    eps = Q(1, 10**20); ok_until = None
    for c in (json.loads(l) for l in (RUNS / 'cells-final.log').read_text().splitlines()):
        D = Q(c['FF_upper']); A = fl_up(exp(float(D))); assert log_lower(A) >= D
        tot = D / 8
        for j in range(1, 8):
            A, v = step(A); tot += v / 8**(j + 1)
        assert A <= 1 + eps
        d5 = (tot + Q(1, 10**39)) * Q(125, 64)
        good = d5 < Q(1, 160)
        if good and ok_until == c['cell'][0] or good and ok_until is None: ok_until = c['cell'][1]
        print(f"cell {c['cell'][0]:>7s}-{c['cell'][1]:<7s} Delta_4 <= {float(D):.6f}  delta_5 <= {float(d5):.6f}  < 1/160: {good}")
    print(f'delta_5 < 1/160 contiguously on [8/5, {ok_until}]')

if __name__ == '__main__':
    cp_conclusion_on_cells()

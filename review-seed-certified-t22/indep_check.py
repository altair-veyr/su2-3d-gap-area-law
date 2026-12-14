"""Independent exact-rational check of seed-certified-t22 (part A).  Referee Claude Opus, 14 Dec 2026.

Run from review-seed-certified-t22/ with python -B.  Written from the README statements, not from certify.py:
- own outward exp/log bounds (Taylor with Lagrange remainder), own FF map (paper-2026-v3 Thm FF),
- n = 2, 3 checked without logarithms or square roots (exp lower bounds only),
- n = 4 checked with the CORRECTED charged term 4 o^8/(L - 2 o^8) (see README §1.3).
Inputs: the same archived JSON/log files (no regeneration of kernels).
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json, random, functools
print = functools.partial(print, flush=True)
assert __debug__
FB = Path('../full-band-corrected')
PTS = Path('../band-grid-2/runs/points-final.log')
GR = 10**40
def hi(x): return Q(-((-x.numerator * GR) // x.denominator), GR)
def lo(x): return Q((x.numerator * GR) // x.denominator, GR)

def exp_lo(s):          # s >= 0
    s = Q(s); assert 0 <= s <= 2
    return lo(sum(s**k / factorial(k) for k in range(40)))
def exp_hi(s):          # 0 <= s <= 1: remainder s^40/40! * e^s <= 3 s^40/40!
    s = Q(s); assert 0 <= s <= 1
    return hi(sum(s**k / factorial(k) for k in range(40)) + 3 * s**40 / factorial(40))
def log1p_hi(w):        # log(1+w) <= w - w^2/2 + ... + w^(2m+1)/(2m+1)
    w = Q(w); assert 0 <= w < 1
    return hi(sum((-1)**(k + 1) * w**k / k for k in range(1, 52)))
def mlog1m_hi(w):       # -log(1-w) <= sum_{k<=K} w^k/k + w^(K+1)/((K+1)(1-w))
    w = Q(w); assert 0 <= w < Q(1, 2)
    return hi(sum(w**k / k for k in range(1, 70)) + w**70 / 70 / (1 - w))

# ---------------- FF map (Theorem FF, strict form), outward ----------------
def Lr(r): return log1p_hi(Q(r)**2)
def cap(r): return min(Q(1), Q(r))
def Gf(s, r):
    v = max((1 + Q(r)**2) * exp_hi(s) - 1, Q(0)); assert v < Q(7, 10)
    return mlog1m_hi(hi(v * v))
def ffmap(xh, yh, zh, r0, r1, r2, r3, r4, R2):
    gx, gy, a = Gf(xh, r0), Gf(yh, r1), Gf(zh, r2)
    B1 = hi(2 * zh + a + 2 * Lr(r3))
    rb = cap(hi(2 * r2**2 * exp_hi(gy)))
    b = Gf(B1, rb)
    rc2 = cap(hi(2 * r3**2 * exp_hi(gy)))
    C1 = hi(2 * B1 + b + 2 * Lr(rc2))
    rh = cap(hi(2 * r1**2 * exp_hi(gx)))
    h = Gf(hi(2 * yh + gy + 2 * Lr(r4)), rh)
    rc = cap(hi(2 * rb**2 * exp_hi(h)))
    c = Gf(C1, rc)
    tot = hi(4 * a + 2 * b + c + 8 * log1p_hi(R2))
    return dict(C1=C1, rc=rc, total=tot)

def Wx(a):
    a = Q(a); assert 1 <= a < 2
    return 1 / (1 - (a - 1)**2 / 2)

claimed = {  # README table, n: (beta, e+)
    (Q(5, 2), 2): (Q(4, 5), Q('0.000312237249')), (Q(5, 2), 3): (Q(6, 5), Q('0.001239469988')),
    (Q(5, 2), 4): (Q(8, 5), Q('0.001038288543')), (Q(20, 9), 2): (Q(9, 10), Q('0.000758946631')),
    (Q(20, 9), 3): (Q(27, 20), Q('0.004597196336')), (Q(20, 9), 4): (Q(9, 5), Q('0.012307357429'))}

def small_inputs(beta):
    tag = 'b%.2f' % float(beta)
    t = json.loads((FB / 'out' / f'twobytwo_{tag}_N10_EP8.json').read_text()); assert Q(t['beta']) == beta
    s = t['sectors']
    U = [Q(s[f'0,{m}']['Y4'][1]) + sum(Q(s[f'{i},{m}']['A4_hi']) for i in (1, 2, 3)) for m in (0, 1)]
    if beta == Q('1.35'):
        import sys; sys.path.insert(0, str(FB.resolve())); import ray44
        d = json.loads((FB / 'out/ray44_i1.3500.json').read_text()); mu = Q(ray44.mu_piece(d, 0, beta, beta))
    else:
        d = json.loads((FB / 'out' / f'fourbyfour_{tag}_K6_E12.json').read_text()); assert Q(d['beta']) == beta
        mu = Q(d['m0']['mu'][0])
    return U, mu

def A_exact(beta):
    (u0, u1), mu = small_inputs(beta)
    return ((u0**2 + u1**2) / 2)**2 / mu**4          # exact rational >= exp e(2)

def ok2(A, e):            # exp(e) >= A  <=>  e(2) <= e
    return exp_lo(e) >= A
def ok3(A, e):            # e(3) <= e  <=  exists r: r^3 <= (exp(e/2)-1)^2 and ((1+r)^2/(1+r^2))^16 >= A^36 W(A)^18 W(B)^9
    w = Wx(A); B = A * A * w; P = A**36 * w**18 * Wx(B)**9
    s = exp_lo(e / 2) - 1
    lo_, hi_ = Q(0), Q(1)
    for _ in range(80):    # largest rational r with r^3 <= s^2 (bisection, kept on the safe side)
        mid = (lo_ + hi_) / 2
        if mid**3 <= s * s: lo_ = mid
        else: hi_ = mid
    r = lo(lo_)
    return ((1 + r)**2 / (1 + r * r))**16 >= P

def n4(beta, corrected=True):
    d, = [x for x in map(json.loads, PTS.read_text().splitlines()) if Q(x['beta']) == beta]
    xh, yh, zh = map(Q, d['x_y_z_upper']); r = list(map(Q, d['r_upper'])); R2 = Q(d['R2_upper'])
    f = ffmap(xh, yh, zh, *r, R2)
    assert f['total'] <= Q(d['FF_upper']), (f['total'], d['FF_upper'])
    A0 = exp_hi(f['C1']) * (1 + f['rc'])**2
    W = Wx(A0)
    T = [q['Z'] for q in d['traces']]               # tori 222, 422, 442, 444; masks 0..7 (bit a = twist normal to axis a)
    z222, z422, z444 = T[0], T[1], T[3]
    o = (Q(z422[0][1])**2 - Q(z422[1][0])**3 / Q(z222[1][1])**2) / 2   # >= O_822
    L = Q(z444[0][0])**4 * (1 - f['total'] / 2)                       # <= Z_488 (telescope, z >= 0)
    ch = 4 * o**8 / ((L - 2 * o**8) if corrected else L)
    return f, A0, W, o, L, ch, Q(d['FF_upper'])

_cache = {}
def n4c(beta, corrected=True):
    if (beta, corrected) not in _cache: _cache[(beta, corrected)] = n4(beta, corrected)
    return _cache[(beta, corrected)]
def ok4(beta, e, corrected=True):
    f, A0, W, o, L, ch, FFu = n4c(beta, corrected)
    if e >= FFu: return True                         # e(4) <= Delta(4) <= FF bound
    return e > ch and exp_lo(e - ch) >= W

print('# n=2,3: exact check of the claimed e+ and tightness (claimed - 1e-9 must FAIL)')
for (t, n), (beta, e) in sorted(claimed.items()):
    if n == 4: continue
    A = A_exact(beta)
    fun = ok2 if n == 2 else ok3
    print(f't={t} n={n} beta={beta}: A-1={float(A-1):.12e}  claimed {e} holds={fun(A, e)}  claimed-1e-9 holds={fun(A, e - Q(1, 10**9))}')
print('# n=4: own FF map, corrected charged term 4o^8/(L-2o^8); also the README form 4o^8/L')
for t, beta in ((Q(20, 9), Q(9, 5)), (Q(5, 2), Q(8, 5))):
    e = claimed[(t, 4)][1]
    f, A0, W, o, L, ch, FFu = n4c(beta)
    _, _, _, _, _, chR, _ = n4c(beta, corrected=False)
    lw = float(mlog1m_hi(hi(1 - 1 / W)))             # log W = -log(1 - (A0-1)^2/2)
    print(f't={t} beta={beta}: FF total={float(f["total"]):.12f} (archived {FFu}) C1={float(f["C1"]):.12f} rc={float(f["rc"]):.3e} '
          f'A0={float(A0):.12f} logW<={lw:.12f} o={float(o):.12f} L={float(L):.9f}')
    print(f'   charged README 4o^8/L={float(chR):.12e}  corrected 4o^8/(L-2o^8)={float(ch):.12e}  diff={float(ch-chR):.3e}')
    print(f'   claimed e+={e}: holds with README term={ok4(beta, e, False)}, holds with corrected term={ok4(beta, e)}')
    val = hi(mlog1m_hi(hi(1 - 1 / W)) + ch); k = -((-val.numerator * 10**12) // val.denominator)
    assert ok4(beta, Q(k, 10**12)) and not ok4(beta, Q(k, 10**12) - Q(1, 10**9))
    print(f'   corrected certified value: e(4) <= {k/1e12:.12f}  (margin to 0.05 >= {float(Q(1,20)-Q(k,10**12)):.12f}); value - 1e-9 fails')

print('# rank-two purity lemma W: random test on probability vectors (numerical sanity, not a proof)')
random.seed(1); worst = 1.0
for _ in range(20000):
    k = random.choice([2, 3, 5, 20]); p = [random.random()**random.choice([1, 3, 8]) for _ in range(k)]
    p.sort(reverse=True); p[0] += random.choice([0, 1, 5, 30]); s = sum(p); p = [x / s for x in p]
    P = sum(x * x for x in p); A = 1 / P
    if (A - 1)**2 / 2 >= 1: continue
    q2 = sum(x**4 for x in p) / P**2
    worst = min(worst, q2 - (1 - (A - 1)**2 / 2))
print(f'min over samples of [sum q^2 - (1-(A-1)^2/2)] = {worst:.3e}  (must be >= 0)')

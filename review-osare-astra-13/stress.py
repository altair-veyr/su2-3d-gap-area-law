"""Numerical stress test (double precision, NOT a proof) of the scalar inequalities of OSA13 sec. 1-2.

For random spectra x_0 = 1 >= x_i >= 0 (i > 0) of a positive transfer matrix at time s:
  D   = 2 log(1+R) - log(1+S_2)                 (defect at time s)
  r   = d^{-1}(D)  on [0,1]
 (P)  purity:   if D <= d(1/4) then R <= r
 (Tr) transverse core:  2q log(1+R) - log(1+S_{2q}) <= T_q(r)        (q >= 1 real)
 (Ti) time:     D_q = 2 log(1+S_q) - log(1+S_{2q}) <= d(r^q)
 (C)  common estimate: (1+S_2)/(1+S_{2q}) <= (1+r^2)/(1+r^{2q})
Also: monotonicity of b on (0,1/4], concavity bound T_q <= d + (q-1)B,
d^{-1}(T_q(r)) <= r exp((q-1) b(r)), and the limiting threshold x* where -log a = 2 b(a).
"""
import numpy as np

rng = np.random.default_rng(20261215)

def d(r): return 2*np.log1p(r) - np.log1p(r*r)
def T(r, q): return 2*q*np.log1p(r) - np.log1p(r**(2*q))
def dinv(D):
    w = np.expm1(D); return w/(1+np.sqrt(1-w*w))
def B(r): return 2*np.log1p(r) - 2*r*r*np.log(r)/(1+r*r)
def b(r): return (1+r)/(1-r)*((1+r*r)*np.log1p(r)/r - r*np.log(r))

dmax = d(0.25)
worst = dict(P=-1e9, Tr=-1e9, Ti=-1e9, C=-1e9)
cnt = 0
for trial in range(200000):
    k = rng.integers(1, 40)
    mode = rng.integers(0, 3)
    if mode == 0:
        x = rng.random(k) ** rng.uniform(1, 30)
    elif mode == 1:
        x = np.full(k, rng.uniform(0, 0.3/k))
    else:
        x = np.concatenate([[rng.uniform(0, 0.3)], rng.uniform(0, 0.02, k-1)])
    R = x.sum(); S2 = (x**2).sum()
    D = 2*np.log1p(R) - np.log1p(S2)
    if D > dmax or D <= 1e-12:
        continue
    cnt += 1
    r = dinv(D)
    q = 1 + rng.uniform(0, 1) ** 2 * rng.choice([1/3, 1, 3])
    S2q = (x**(2*q)).sum(); Sq = (x**q).sum()
    worst['P'] = max(worst['P'], R - r)
    worst['Tr'] = max(worst['Tr'], 2*q*np.log1p(R) - np.log1p(S2q) - T(r, q))
    worst['Ti'] = max(worst['Ti'], 2*np.log1p(Sq) - np.log1p(S2q) - d(r**q))
    worst['C'] = max(worst['C'], (1+S2)/(1+S2q) - (1+r*r)/(1+r**(2*q)))
print('admissible random spectra:', cnt)
for k_, v in worst.items():
    print('max violation %-3s %.3e (<= ~1e-15 means no violation)' % (k_, v))

rr = np.linspace(1e-6, 0.25, 200001)
print('b increasing on (0,1/4]:', bool(np.all(np.diff(b(rr)) > 0)), ' b(1/4)=%.6f' % b(0.25))
qq = np.linspace(1, 2, 101)
viol = max(np.max(T(rr, q) - d(rr) - (q-1)*B(rr)) for q in qq)
print('max of T_q - d - (q-1)B over grid: %.3e' % viol)
viol2 = -1e9
for q in [1+1/n for n in (3, 5, 10, 50, 1000)]:
    lhs = dinv(T(rr, q)); rhs = rr*np.exp((q-1)*b(rr))
    ok = rhs <= 0.25
    viol2 = max(viol2, np.max((lhs-rhs)[ok]))
print('max of d^-1(T_q(r)) - r exp((q-1)b(r)) where rhs<=1/4: %.3e' % viol2)
# limiting threshold: -log a = 2 b(a)  (N -> infinity of G = -log a - c N/(N-1), c -> 2b(a))
lo, hi = 0.01, 0.25
for _ in range(200):
    m = (lo+hi)/2
    if -np.log(m) - 2*b(m) > 0: lo = m
    else: hi = m
print('limiting a* = %.9f, x* = d(a*) = %.9f (numerical)' % (lo, d(lo)))

# crude version (tail-t25 sec. 2 / OSA5 style: keep only the top eigenvalue, no -log(1+r^{2q}) terms)
# iterated with the same small steps q = 1+1/n from e(3) <= 0.055112: does it survive?
def crude_run(x, s, nmax):
    r = dinv(x)
    for n in range(s, nmax):
        q = 1 + 1/n
        u = dinv(2*q*np.log1p(r))
        if not u <= 0.25: return n, 'u>1/4'
        v = dinv(2*q*np.log1p(u))
        if not v <= 0.25: return n, 'v>1/4'
        r = dinv(2*np.log1p(v**q))       # e(n+1) <= 2 log(1+v^q)
        if not r <= 0.25: return n, 'r>1/4'
    return nmax, 'ok r=%.3g' % r
print('crude small-step iteration from e(3)<=0.055112 stops at n =', crude_run(0.055112, 3, 100000))
def thr(fun, s, nmax=20000):
    lo, hi = 0.0, 0.3857
    for _ in range(40):
        m = (lo+hi)/2
        n, msg = fun(m, s, nmax)
        if msg.startswith('ok') and float(msg.split('=')[1]) < dinv(m): lo = m
        else: hi = m
    return lo
def sharp_run(x, s, nmax):
    r = dinv(x)
    for n in range(s, nmax):
        q = 1 + 1/n
        u = dinv(T(r, q))
        if not u <= 0.25: return n, 'u>1/4'
        v = dinv(T(u, q))
        if not v <= 0.25: return n, 'v>1/4'
        r = v**q
    return nmax, 'ok r=%.3g' % r
for s in (3, 30, 300):
    print('s=%d: survival threshold on e(s) (no radius > 1/4 up to n=20000, r_n below r_s) (numerical): sharp OSA13 %.4f, crude %.4f'
          % (s, thr(sharp_run, s), thr(crude_run, s)))

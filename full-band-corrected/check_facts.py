#!/usr/bin/env python3
"""[N] Numerical sanity checks of the analytic facts used by the cell certificates (not proofs, not certificates).
 (a) r_n(beta) = I_{n+1}/I_1 is increasing in beta, n = 1..12 (Amos' inequality implies it);
 (b) (log c0)' = r_1, c0 = 2 I_1(beta)/beta;
 (c) the raw logs log(c0^{3V} f), f = S2_m, Y_m, have non-negative second differences on the grid (log-convexity),
     and are non-decreasing;
 (d) phi = log S2_{e,m} + 24 log c0 + 8 beta has non-negative second divided differences in log(beta) (charged traces);
 (e) Proposition SC: 8 log Zhat222 <= 72 beta^2 + 1.5 beta^4 at the grid points.
Usage: python check_facts.py > out/check_facts.txt
"""
import json, glob, os, math
import numpy as np
from scipy.special import iv
HERE = os.path.dirname(os.path.abspath(__file__))
bs = np.linspace(0.01, 2.0, 2000)
ok = all(np.all(np.diff(iv(n + 1, bs) / iv(1, bs)) > 0) for n in range(1, 13))
print('(a) r_n increasing on [0.01, 2], n = 1..12:', ok)
lc = np.log(2 * iv(1, bs) / bs)
err = np.max(np.abs(np.gradient(lc, bs)[5:-5] - (iv(2, bs) / iv(1, bs))[5:-5]))
print(f'(b) max |d/dbeta log c0 - r_1| (finite differences): {err:.2e}')
P = []
for f in sorted(glob.glob(os.path.join(HERE, 'out', 'twobytwo_b*_N10_EP8.json'))):
    d = json.load(open(f)); b = float(eval(d['beta'])) if '/' in d['beta'] else float(d['beta'])
    P.append((b, d['sectors']))
P.sort()
b = np.array([p[0] for p in P]); l0 = np.log(2 * iv(1, b) / b)


def dd2(x, y):   # second divided differences
    return [2 * ((y[i + 1] - y[i]) / (x[i + 1] - x[i]) - (y[i] - y[i - 1]) / (x[i] - x[i - 1])) / (x[i + 1] - x[i - 1])
            for i in range(1, len(x) - 1)]


for key, V, name in (('0,0', 8, 'S2'), ('0,1', 8, 'S2'), ('0,0', 16, 'Y4'), ('0,1', 16, 'Y4')):
    y = np.array([math.log(0.5 * (p[1][key][name][0] + p[1][key][name][1])) for p in P]) + 3 * V * l0
    s = dd2(b, y)
    print(f'(c) raw log {name} m={key[-1]}: min/max second difference {min(s):.3f} / {max(s):.3f}; non-decreasing: {bool(np.all(np.diff(y) > 0))}')
for e in (1, 2, 3):
    for m in (0, 1):
        y = np.array([math.log(p[1][f'{e},{m}']['S2'][1]) for p in P]) + 24 * l0 + 8 * b
        s = dd2(np.log(b), y)
        print(f'(d) charged e={e} m={m}: min second difference in log(beta) {min(s):.3f}')
worst = max(8 * math.log(sum(p[1][f'{e},0']['S2'][1] for e in range(4))) / (72 * p[0] ** 2 + 1.5 * p[0] ** 4) for p in P)
print(f'(e) max over the grid of 8 log Zhat222 / (72 beta^2 + 1.5 beta^4): {worst:.4f} (must be <= 1)')

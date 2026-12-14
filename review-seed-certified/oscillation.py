"""Why the n=3 ceiling oscillates in beta (review-seed-certified).
Reads band-grid-2 points and Rayleigh anchors (read-only).  Float64 here: [numerical] diagnosis,
except the column e_anchor, which is recomputed with the exact-rational chain of indep_check.py
(imported) and is therefore [certified with hypotheses H2-H5] like the original."""
import json
from fractions import Fraction as Q
from math import log, sqrt
from pathlib import Path
import indep_check as ic

ROOT = Path(__file__).resolve().parent.parent
ray = {Q(b): Q(v) for b, v in (l.split() for l in (ROOT/'band-grid-2/ray-support.log').read_text().splitlines())}

def e3(A):
    W = lambda x: 1/(1-(x-1)**2/2)
    B = A*A*W(A)
    H = (A**36*W(A)**18*W(B)**9)**(1/16)
    r = 2/(1+sqrt(2/H-1))-1
    return 2*log(1+r**1.5)

print('# beta  Z444lo(points)  P444lo/Z444lo  anchor/Z444lo  A_up  A_low  e3_up(as certify.py)  e_P[cert]  e_anchor[cert]  e_P<0.05  e_anchor<0.05')
for line in (ROOT/'band-grid-2/runs/points-final.log').read_text().splitlines():
    d = json.loads(line); b = Q(d['beta'])
    if not Q(5,3) <= b <= Q(9,5): continue
    _, f, a, c = d['traces']
    x, y, lo = ic.numerator(d), Q(a['Z'][0][1]), Q(c['Z'][0][0])
    hi444, lo442 = Q(c['Z'][0][1]), Q(a['Z'][0][0])
    Aup = min(x, y)**2/lo
    Alow = max(Q(1), lo442**2/hi444)          # e(2) >= 0 by purity
    plo = max(lo, Q(c['P'][0]))              # Z444 >= P444 (twist-trace theorem): same file
    lo2 = max(plo, ray.get(b, lo))           # Rayleigh anchor of ray-support.log (same hypotheses H5)
    eP = ic.e3_bound_exact(min(x, y)**2/plo)
    ea = ic.e3_bound_exact(min(x, y)**2/lo2)
    print(f"{float(b):.3f} {float(lo):.6f} {float(plo/lo):.4f} {float(lo2/lo):.4f} {float(Aup):.5f} {float(Alow):.5f} "
          f"{e3(float(Aup)):.5f} {float(eP):.6f} {float(ea):.6f} {eP < Q(1,20)} {ea < Q(1,20)}")

print('\n# sensitivity of the n=3 ceiling to A (numerical)')
for A in [1.00, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.0627, 1.07, 1.08, 1.10, 1.12, 1.15]:
    print(f"A={A:.4f} e3<={e3(A):.5f}")
h = 1e-6; A = 1.062663749055
print('d e3/dA at A(1.70) =', (e3(A+h)-e3(A-h))/(2*h), '; d log e3 / d log(A-1) =', (log(e3(A+h))-log(e3(A-h)))/(log(A+h-1)-log(A-h-1)))

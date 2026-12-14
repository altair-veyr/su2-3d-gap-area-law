"""beta=2 probe analysis: inner variance through E=12 (P=8 vector) and certified e(3) with the R=12 tail.
Uses ref2.json (R=10, author) for nu, excited terms, eta and ray6.json for M.  Labels: inner part
[numerical, upper endpoints], e(3) [certified with hypotheses, not reviewed beyond this folder]."""
import json, sys
from fractions import Fraction as Q
sys.path.insert(0, '.')
from indep_chain import log_hi, ival, r
s10 = json.load(open('seed-3x3/ref2.json')); s12 = json.load(open('r12_out/raw.json'))
M = Q(json.load(open('seed-3x3/ray6.json'))['mu_lo'])
r1 = r(1, Q(2))[1]
H = 0
for m in '01':
    a, b = s10[m], s12[m]
    assert a['mu'] == b['mu']
    in10 = Q(a['var_hi']) - Q(a['tail_hi']); in12 = Q(b['var_hi']) - Q(b['tail_hi'])
    print(f'm={m}: inner(E<=10) {float(in10):.6f}  inner(E<=12) {float(in12):.6f}  E=12 shell {float(in12-in10):.6f}  '
          f'tail R=12 {b["tail_hi"]:.6f}  V(R=12) {b["var_hi"]:.6f}  '
          f'residual tail at R=16 <= r1^4*tail_R12 = {float(Q(b["tail_hi"]) * r1**4):.6f}')
    lo, hi = ival(a['mu'])
    L = hi + Q(b['var_hi']) / (lo - Q(a['nu_hi']))
    H += ((L ** 6 + Q(a['excitedN_hi'])) * (1 + Q(s10['eta_hi'])) ** 54) ** 2 / 2
print('certified e(3) at beta=2 with R=12 variance <=', float(2 * log_hi(H / M ** 3, 10)))

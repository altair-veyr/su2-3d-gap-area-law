"""beta=2: largest common variance V (both twists) for which the author's sensitivity formula gives
e(3) <= 0.067, all other inputs (mu, nu, excited, eta, M) as in ref2.json/ray6.json.  [proved given inputs]"""
import json, sys
from fractions import Fraction as Q
sys.path.insert(0, '.')
from indep_chain import log_hi, ival
s = json.load(open('seed-3x3/ref2.json')); M = Q(json.load(open('seed-3x3/ray6.json'))['mu_lo'])
def e3(v):
    H = 0
    for m in '01':
        lo, hi = ival(s[m]['mu'])
        L = hi + v / (lo - Q(s[m]['nu_hi']))
        H += ((L ** 6 + Q(s[m]['excitedN_hi'])) * (1 + Q(s['eta_hi'])) ** 54) ** 2 / 2
    return 2 * log_hi(H / M ** 3, 10)
lo, hi = Q(5, 1000), Q(6, 1000)
for _ in range(30):
    mid = (lo + hi) / 2
    if e3(mid) <= Q(67, 1000): lo = mid
    else: hi = mid
print('V* (e3<=0.067) >=', float(lo), ' e3(V*) =', float(e3(lo)))
for m in '01':
    print('m', m, 'in-space part var_hi - tail_hi =', Q(s[m]['var_hi']) - Q(s[m]['tail_hi']), float(Q(s[m]['var_hi']) - Q(s[m]['tail_hi'])))

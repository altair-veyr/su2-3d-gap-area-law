#!/usr/bin/env python3
"""[N] Independent sanity check (not a certificate): low orders of the strong-coupling (character) expansion on
the torus 2^3 against the certified enclosures of Zhat222 = sum_e Tr(P_e T_0^2) and P222 (centre average).
  Zhat222 ~ 1 + 6 r1^4 + 32 r1^6 + 6 r2^4     (6 wrapping 2x2 planes of spin 1/2; 8 cubes, weight d^2 = 4; spin-1 planes)
  P222    ~ 1 + 32 r1^6 + 6 r2^4               (the centre average removes the spin-1/2 wrapping planes)
with r_n = I_{n+1}(beta)/I_1(beta).  The neglected terms are O(r1^8).  Usage: python check_sc.py > out/check_sc.txt
"""
import json, glob, os
from scipy.special import iv
HERE = os.path.dirname(os.path.abspath(__file__))
print('beta   LO Z222-1   certified [lo, hi] of Z222-1      LO P222-1   certified [lo, hi] of P222-1')
for f in sorted(glob.glob(os.path.join(HERE, 'out', 'twobytwo_b*_N10_EP8.json'))):
    d = json.load(open(f)); S = d['sectors']
    b = float(eval(d['beta'])) if '/' in d['beta'] else float(d['beta'])
    r1, r2 = iv(2, b) / iv(1, b), iv(3, b) / iv(1, b)
    zl = sum(S[f'{e},0']['S2'][0] for e in range(4)) - 1; zh = sum(S[f'{e},0']['S2'][1] for e in range(4)) - 1
    pl = (S['0,0']['S2'][0] + S['0,1']['S2'][0]) / 2 - 1; ph = (S['0,0']['S2'][1] + S['0,1']['S2'][1]) / 2 - 1
    print(f'{b:.3f}  {6*r1**4 + 32*r1**6 + 6*r2**4:.6e}  [{zl:.6e}, {zh:.6e}]   {32*r1**6 + 6*r2**4:.6e}  [{pl:.6e}, {ph:.6e}]')

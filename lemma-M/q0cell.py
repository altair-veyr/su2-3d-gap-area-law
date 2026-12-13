"""Cell bound for Q0 = (Tr T_0^4 - Tr T_1^4)/2 = F(1 - rho)/2 on the 2x2 slice (input of the R2 chain:
delta(444) <= 2 Q0^4 / Z444, seed-reimpl chain.py), valid on every cell [a,b] where secant.py certified
Lemma M for rho = G/F:
  1 - rho(beta) <= 1 - rho(b)                               (Lemma M on [a,b])
  F(beta) <= max(F(a), F(b) (c0(b)/c0(a))^48)               (log F_raw convex => below the chord; c0 increasing)
[cert] with the hypotheses of cert_traces.py / secant.py. Compared with the pointwise bound at b."""
import sys, os, json, glob
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
from ivl import I, frac_lo, frac_hi
from bessel import c0 as c0_frac
pts = {}
for f in glob.glob('out/' + os.environ.get('CERTPFX', 'cert2') + '_*_*.json'):
    o = json.load(open(f)); b = Fraction(o['beta']); c = c0_frac(b)
    pts[b] = dict(F=I(*o['F']), G=I(*o['G']), c0=I(frac_lo(c[0]), frac_hi(c[1])))
bs = sorted(pts)
print('cell            Q0_cell_sup     Q0(b)_sup      (Q0_cell/Q0(b))^4')
for a, b in zip(bs[:-1], bs[1:]):
    if a < Fraction(3, 2) or b > Fraction(9, 5): continue
    P = pts
    om = (I(1.0) - P[b]['G'] / P[b]['F']).hi
    Fc = max(P[a]['F'].hi, (P[b]['F'] * (P[b]['c0'] / P[a]['c0']) ** 48).hi)
    q = (I(Fc) * I(om) / 2).hi
    qb = ((P[b]['F'] - P[b]['G']) / 2).hi
    print(f'[{float(a):.3f},{float(b):.3f}]  {q:.9f}   {qb:.9f}   {(q/qb)**4:.4f}')

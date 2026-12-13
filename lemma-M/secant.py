"""Certify Lemma M on cells for rho(beta) = G/F = Z(2,2,4)[e_long]/Z(2,2,4) from pointwise enclosures
(cert_traces.py) via the secant criterion [D]:

  F, G > 0 log-convex (raw weights e^{beta S}); grid z < a < b < c.
  If  s_G := (log G(c) - log G(b))/(c - b)  <=  s_F := (log F(a) - log F(z))/(a - z)
  (any grid points z < a, c > b; the script takes the best of 8 neighbours on each side),
  then (log G)'(beta) <= s_G <= s_F <= (log F)'(beta) for all beta in [a, b], so G/F is non-increasing on [a, b].

Raw logs: log Z_raw = log Tr T^4 + 48 log c0(beta) (48 plaquettes on 2x2x4, c0 = 2 I_1(beta)/beta).
Rigour: endpoints from the JSON files (outward rounded); logs by math.log widened by 1e-15 absolute
(hypothesis (I4): libm log accurate to < 1e-15 absolute on these arguments); slopes in interval arithmetic.
"""
import sys, os, json, glob, math
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
from ivl import I, dn, up
from bessel import c0 as c0_frac
from ivl import frac_lo, frac_hi

HERE = os.path.dirname(os.path.abspath(__file__))
NP = 48
W = 1e-15


def ilog(x):
    assert x.lo > 0
    return I(dn(math.log(x.lo) - W), up(math.log(x.hi) + W))


def main(kF='F', kG='G', lo_band=Fraction(3, 2), hi_band=Fraction(9, 5)):
    pts = {}
    for f in glob.glob(os.path.join(HERE, 'out', os.environ.get('CERTPFX', 'cert2') + '_*_*.json')):
        o = json.load(open(f))
        b = Fraction(o['beta'])
        c0 = c0_frac(b)
        pts[b] = dict(F=I(*o['F']), G=I(*o['G']), Y0=I(*o['Y4_0']), Y1=I(*o['Y4_1']),
                      c0=I(frac_lo(c0[0]), frac_hi(c0[1])))
    bs = sorted(pts)
    print(f'{len(bs)} certified points, beta {float(bs[0])} .. {float(bs[-1])}')
    ok_cells, bad = [], []
    rows = []
    P = pts
    for k in range(1, len(bs) - 2):
        a, b = bs[k], bs[k + 1]
        # any z < a and c > b on the grid are admissible; take the best of up to 8 neighbours each side
        best = None
        for jz in range(1, 9):
            if k - jz < 0: break
            z = bs[k - jz]
            dF = ilog(P[a][kF] / P[z][kF]) + NP * ilog(P[a]['c0'] / P[z]['c0'])
            sF = dF / I(a - z)
            for jc in range(1, 9):
                if k + 1 + jc >= len(bs): break
                c = bs[k + 1 + jc]
                dG = ilog(P[c][kG] / P[b][kG]) + NP * ilog(P[c]['c0'] / P[b]['c0'])
                sG = dG / I(c - b)
                m = sF.lo - sG.hi
                if best is None or m > best[0]:
                    best = (m, sG.hi, sF.lo, z, c)
        margin, sGh, sFl, z, c = best
        good = margin > 0
        rho_b = P[b][kG] / P[b][kF]
        one_minus_rho_cap = (I(1.0) - rho_b).hi           # sup of 1 - rho on [a,b] if Lemma M holds there
        rows.append((a, b, sGh, sFl, margin, good, one_minus_rho_cap, z, c))
        (ok_cells if good else bad).append((a, b))
    for a, b, sg, sf, mg, good, cap, z, c in rows:
        print(f'cell [{float(a):.3f}, {float(b):.3f}]: s_G <= {sg:.6f}  s_F >= {sf:.6f}  margin {mg:+.6f}  '
              f'{"OK" if good else "FAIL"}  (z={float(z):.3f}, c={float(c):.3f})  sup(1-rho) on cell <= {cap:.9f}')
    # coverage of the band
    cover = sorted(ok_cells)
    x = lo_band
    for a, b in cover:
        if a <= x < b:
            x = b
    print(f'\nLemma M for {kG}/{kF} (2x2x4) certified on [{float(lo_band)}, {float(x)}]'
          f' (target [{float(lo_band)}, {float(hi_band)}]): {"COMPLETE" if x >= hi_band else "INCOMPLETE"}')
    print(f'failed cells: {[(float(a), float(b)) for a, b in bad]}')


if __name__ == '__main__':
    print('=== rho = G/F = Z(2,2,4)[e_long]/Z(2,2,4) (all sectors) ===')
    main('F', 'G')
    print('\n=== neutral sector: Y4_1/Y4_0 = Tr(P_00 T_1^4)/Tr(P_00 T_0^4) ===')
    main('Y0', 'Y1')

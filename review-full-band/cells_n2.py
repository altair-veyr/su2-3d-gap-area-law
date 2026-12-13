#!/usr/bin/env python3
"""Certified cells for the direct seed n0 = 2 at strong coupling:  Delta(2; beta) < threshold for EVERY beta
in each closed cell [a, b] (and in the half-open first cell (0, b1]).

Inequalities (README section 2; all proved there):
  (i)   Delta(2) = 8 Bhat(2,2,2) - Bhat(4,4,4) <= 8 Bhat(2,2,2), because Zhat(4,4,4) >= 1
        (trivial spin network as trial vector of the 4x4-slice transfer matrix; 2D gluing formula);
  (ii)  Bhat222(beta) = Braw(beta) - 24 log c0(beta), Braw = log int exp(beta S) dHaar convex in beta, Braw(0) = 0:
        on [a, b]   Braw(t) <= chord of the certified upper bounds U_a, U_b   (U_0 = 0 exactly);
  (iii) log c0 is convex with derivative r_1 = I_2/I_1 >= 0: for t in [s, s'] subset [a, b]
        log c0(t) >= log c0(s) + r_1(s) (t - s)   (tangent at s, lower endpoints of the enclosures).
  The resulting majorant is affine in t on each piece [s, s'], so its maximum is at an endpoint.
Inputs: out/twobytwo_b*_N10_EP8.json (upper bounds of Tr(P_e T_0^2), e = 0..3, on the 2x2 slice).
Exact rational arithmetic; logs by atanh series with rigorous tails; upper bounds rounded up.
Usage: python cells_n2.py [pieces=32] [HI=0.7] > out/cells_n2.log
"""
import sys, os, json, glob, re
from fractions import Fraction as Q
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'code'))
from chain import log_up, log_dn, up, dn
from bessel import c0, r_ratio

K = int(sys.argv[1]) if len(sys.argv) > 1 else 32
HI = Q(sys.argv[2]) if len(sys.argv) > 2 else Q(7, 10)      # only cells with b <= HI are attempted
DS = dn(log_dn(Q(98, 97)))          # lower bound of delta_s = log(98/97)
THR = [('delta_s', DS), ('0.031', Q(31, 1000)), ('0.050', Q(1, 20))]
C = Q(147, 5)


def lc0_lo(s):
    return Q(0) if s == 0 else log_dn(dn(c0(s)[0]))


def r1_lo(s):
    return Q(0) if s == 0 else dn(Q(r_ratio(1, s)[0]))


def dec_up(x, nd=12):
    """Decimal string of a non-negative rational, rounded UP at nd digits."""
    x = Q(x)
    q = -((-x.numerator * 10 ** nd) // x.denominator)
    t = str(q).rjust(nd + 1, '0')
    return t[:-nd] + '.' + t[-nd:]


def dec_dn(x, nd=12):
    """Decimal string of a non-negative rational, rounded DOWN at nd digits."""
    x = Q(x)
    q = (x.numerator * 10 ** nd) // x.denominator
    t = str(q).rjust(nd + 1, '0')
    return t[:-nd] + '.' + t[-nd:]


def main():
    pts = {Q(0): (Q(0), None)}
    for f in sorted(glob.glob(os.path.join(HERE, 'out', 'twobytwo_b*_N10_EP8.json'))):
        d = json.load(open(f))
        beta = Q(d['beta'])
        z = up(sum(Q(d['sectors'][f'{e},0']['S2'][1]) for e in range(4)))   # Zhat222 <= sum_e Tr(P_e T_0^2)^+
        U = up(log_up(z) + 24 * log_up(up(c0(beta)[1])))                      # Braw(beta) <= U
        pts[beta] = (U, z)
    grid = sorted(pts)
    print(f'# grid points: {len(grid) - 1}; pieces per cell K = {K}; delta_s >= {dec_dn(DS)}')
    print('# pointwise: beta, Zhat222 <=, 8 log Zhat222 <= (bound on Delta(2) at the grid point)')
    for b in grid[1:]:
        U, z = pts[b]
        print(f'POINT {float(b):.4f} {dec_up(z)} {dec_up(8 * log_up(z))}')
    print('# cells: [a, b], bound on sup Delta(2), threshold passed, margin (rounded down), gap lower bound for all M >= 2')
    worst = Q(0)
    for a, b in zip(grid[:-1], grid[1:]):
        if b > HI:
            continue
        Ua, Ub = pts[a][0], pts[b][0]
        best = Q(0)
        for j in range(K):
            s, s2 = a + (b - a) * j / K, a + (b - a) * (j + 1) / K
            Cs = Ua + (Ub - Ua) * Q(j, K)
            Cs2 = Ua + (Ub - Ua) * Q(j + 1, K)
            L, sl = 24 * lc0_lo(s), 24 * r1_lo(s)
            v = 8 * max(Cs - L, Cs2 - L - sl * (s2 - s))
            best = max(best, v)
        best = up(best)
        name = next((n for n, t in THR if best < t), None)
        if name is None:
            print(f'CELL [{float(a):.4f}, {float(b):.4f}] {dec_up(best)} FAIL')
            continue
        t = dict(THR)[name]
        if name == 'delta_s':
            import math
            gap = math.floor(0.5 * math.log(1 / float(C * best)) * 1e4 - 1) / 1e4   # numerical evaluation of the proved formula, rounded down
        else:
            gap = 0.3060 if name == '0.031' else 0.1530                            # (1/4) and (1/8) log(500/147), rounded down
        worst = max(worst, best)
        lb = '(' if a == 0 else '['
        print(f'CELL {lb}{float(a):.4f}, {float(b):.4f}] {dec_up(best)} < {name}  margin >= {dec_dn(t - best)}  m_M > {gap:.4f}')
    print(f'# largest passing cell bound: {dec_up(worst)}')


if __name__ == '__main__':
    main()

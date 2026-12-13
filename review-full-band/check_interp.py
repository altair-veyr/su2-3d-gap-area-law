#!/usr/bin/env python3
"""Test of the interpolation code (not part of the certificate): at validation betas that are NOT grid points
(out/check/twobytwo_b*.json), the piece enclosures of cells_ff.piece_bounds, built from the grid only, must be
compatible with the independent pointwise enclosures: [lo, hi]_piece and [lo, hi]_point intersect for S2_m, Y_m,
and the piece upper bound of every charged trace is >= its pointwise lower bound.  Also prints the widths.
Usage: python check_interp.py > out/check_interp.txt
"""
import sys, os, json, glob
from fractions import Fraction as Q
import cells_ff as c
import ray44
HERE = os.path.dirname(os.path.abspath(__file__))
pts = c.load_points(); grid = sorted(pts)
anchors = {}
for f in glob.glob(os.path.join(HERE, 'out', 'ray44_*.json')):
    d = json.load(open(f)); anchors[Q(d['anchor_beta'])] = d
ok = True
for f in sorted(glob.glob(os.path.join(HERE, 'out', 'check', 'twobytwo_b*_N10_EP8.json'))):
    d = json.load(open(f)); S = d['sectors']; b = Q(d['beta'])
    assert b not in pts
    i = max(j for j in range(len(grid)) if grid[j] <= b)
    a, e = grid[i], grid[i + 1]
    h = (e - a) / 64
    s, s2 = b - h, b + h                                    # a small piece around the validation beta
    near = sorted(anchors, key=lambda g: abs(g - b))[:2]
    S2, Y, Sch, mu0, mu1 = c.piece_bounds(pts, grid, i, s, s2, [anchors[g] for g in near])
    print(f'beta = {float(b)} in cell [{float(a)}, {float(e)}]')
    for name, enc, pt in (('S2_0', S2[0], S['0,0']['S2']), ('S2_1', S2[1], S['0,1']['S2']),
                          ('Y_0', Y[0], S['0,0']['Y4']), ('Y_1', Y[1], S['0,1']['Y4'])):
        good = enc[0] <= Q(pt[1]) and Q(pt[0]) <= enc[1]
        ok &= good
        print(f'  {name}: piece [{float(enc[0]):.10f}, {float(enc[1]):.10f}]  point [{pt[0]:.10f}, {pt[1]:.10f}]  '
              f'{"OK" if good else "VIOLATION"}')
    for (ee, m), v in sorted(Sch.items()):
        pt = S[f'{ee},{m}']['S2']
        good = Q(pt[0]) <= v
        ok &= good
        print(f'  charged e={ee} m={m}: piece <= {float(v):.3e}  point [{pt[0]:.3e}, {pt[1]:.3e}]  {"OK" if good else "VIOLATION"}')
print('ALL COMPATIBLE' if ok else 'INCOMPATIBILITY FOUND')

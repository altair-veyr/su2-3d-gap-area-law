"""RCE referee: check of the tangent step. For each cell endpoint x, compare the tangent lower bound
L(x) = log num_lo(c) + 72 log C(c) + c s log(x/c)   (s upper on the left, lower on the right, as collect.py)
with log N(x) = log num(x) + 72 log C(x), where num(x) was recomputed at x with the SAME centre gamma
(work/endpoint_num.py, author's kernels). Convexity of log N in log beta implies L(x) <= log N(x);
a violation would reveal a wrong slope. Also prints the tangent cost 6 (log N(x) - L(x)) in E.
Usage (from mass_gap_YM/): .venv/bin/python -I review-cells-to-2/tangent_check.py"""
import json, sys
from fractions import Fraction as Q
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from indep_cells import C0, log_dn, log_up, log_dn_small, NODES, ROOT, OUT, load
W = Path(__file__).resolve().parent / 'work' / 'ends'
allok = True
for a, b in zip(NODES, NODES[1:]):
    c = Q(a + b, 2000)
    mid = load(ROOT / 'cells-to-2' / 'mid1805.json') if a == 1800 else load(OUT / str(a) / 'mid.json')
    Lc = log_dn(Q(mid['num_lo'])) + 72 * log_dn(C0(c)[0])
    for side, k in (('L', a), ('R', b)):
        f = W / f'{a}_{b}_{side}.json'
        if not f.is_file():
            print(f'[{a},{b}] {side}: missing'); allok = False; continue
        e = load(f); x = Q(k, 1000)
        assert Q(e['x']) == x and e['degree'] == mid['degree']
        s = Q(mid['slope'][1]) if x < c else Q(mid['slope'][0])
        Lx = Lc + c * s * log_dn_small(x / c)              # as in collect.py (lower)
        logN_hi = log_up(Q(e['num_hi'])) + 72 * log_up(C0(x)[1])   # upper bound of log N(x)
        logN_lo = log_dn(Q(e['num_lo'])) + 72 * log_dn(C0(x)[0])
        ok = Lx <= logN_hi
        allok &= ok
        print(f'[{a},{b}] x={k}: L(x)={float(Lx):.12f}  log N(x) in [{float(logN_lo):.12f},{float(logN_hi):.12f}]  '
              f'tangent cost 6(logN-L) >= {float(6*(logN_lo-Lx)):.6f}  {"OK" if ok else "VIOLATION"}')
print('ALL TANGENTS BELOW log N' if allok else 'INCOMPLETE OR VIOLATION')

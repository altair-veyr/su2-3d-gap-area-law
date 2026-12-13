"""Compare cells of full-band/ (original) with full-band-corrected/ (RSR+RFB code). Usage: python3 compare.py > out/comparison.txt"""
import re, json, glob, os
from fractions import Fraction as Q
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, '..', 'full-band')
def cells(d, f):
    r = []
    for l in open(os.path.join(d, 'out', f)):
        if l.startswith('CELL '):
            m = re.match(r"CELL (\S+ \S+) (?:Delta\(4\) <= )?([0-9.]+) (<|FAIL)\s*(\S*)\s*(?:margin >= ([0-9.]+))?\s*(?:m_M > ([0-9.]+))?", l)
            r.append((m.group(1), Q(m.group(2)), m.group(3) == '<' and m.group(4), Q(m.group(5)) if m.group(5) else None, m.group(6)))
    return r
for f, n in (('cells_n2.log', 18), ('cells_ff.log', 40)):
    a, b = cells(O, f), cells(H, f)
    print(f'## {f}: original {len(a)} cells, corrected {len(b)} cells')
    print('cell | old bound | new bound | diff (new-old) | threshold new | margin new | gap new (old)')
    for x, y in zip(a, b):
        assert x[0] == y[0]
        print(f'{x[0]} | {float(x[1]):.12f} | {float(y[1]):.12f} | {float(y[1]-x[1]):+.3e} | {y[2] or "FAIL"} | {float(y[3]) if y[3] is not None else float("nan"):.9f} | {y[4]} ({x[4]})')
    print(f'max diff {float(max(y[1]-x[1] for x,y in zip(a,b))):+.3e}; min diff {float(min(y[1]-x[1] for x,y in zip(a,b))):+.3e}; FAIL cells new: {sum(1 for y in b if not y[2])}')
    # minimal margins per threshold
    for name in ('delta_s', '0.031', '0.050'):
        for tag, rr in (('old', a), ('new', b)):
            ms = [y[3] for y in rr if y[2] == name]
            if ms: print(f'  min margin {tag} on {name}: {float(min(ms)):.9f} ({len(ms)} cells, max bound {float(max(y[1] for y in rr if y[2]==name)):.12f})')
print('## pointwise chain (anchors): Delta(4) bound and margin')
for p in sorted(glob.glob(os.path.join(H, 'out', 'chain_b*.json'))):
    q = os.path.join(O, 'out', os.path.basename(p))
    n, o = json.load(open(p)), json.load(open(q))
    gn = lambda d: Q(d['total']) if 'total' in d else None
    print(os.path.basename(p), 'keys:', [k for k in ('total','margin','Delta2_direct') if k in n])
    for k in ('total', 'margin', 'Delta2_direct'):
        if k in n and k in o: print(f'   {k}: old {float(Q(o[k])):.12e} new {float(Q(n[k])):.12e} diff {float(Q(n[k])-Q(o[k])):+.3e}')
print('## mu (4x4 Rayleigh) at anchors')
for p in sorted(glob.glob(os.path.join(H, 'out', 'fourbyfour_b*_K6_E12.json'))):
    n, o = json.load(open(p)), json.load(open(os.path.join(O, 'out', os.path.basename(p))))
    print(os.path.basename(p), ' '.join(f'm{m}: old {o[f"m{m}"]["mu"][0]:.12f} new {n[f"m{m}"]["mu"][0]:.12f} d={n[f"m{m}"]["mu"][0]-o[f"m{m}"]["mu"][0]:+.2e}' for m in (0,1)))

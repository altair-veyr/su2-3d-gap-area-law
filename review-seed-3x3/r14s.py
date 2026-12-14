"""beta=2 sampling probe of the E=14 shell (P=8, R=14): one residue class mod 20 per process, via
slice3's own job mechanism; analysis estimates shell contents of the variance.  [numerical]"""
import sys, os, json, math
sys.path.insert(0, os.getcwd())
from pathlib import Path
import slice3
from slice3 import run, Q, orbit, weight, from_frac_pair, r_ratio, I
folder = Path('../r14s_out').resolve(); folder.mkdir(exist_ok=True)
TOTAL = 20
if sys.argv[1] != 'analyse':
    m, j = map(int, sys.argv[1:3])
    run(Q(2), 8, 14, job=((m, j), TOTAL, folder, 'r14s'))
    sys.exit()
orb = orbit(14, 0)
b = Q(2)
r = [from_frac_pair(r_ratio(i, b)) for i in range(25)]
n = sum(sum(s[0]) <= 8 for s, _ in orb)
coll = json.load(open('mass2.review.json'))
for m in '01':
    y = coll[m]['vector']
    d = [weight(s[0], r).mid() for s, _ in orb]
    u = [x * w for x, w in zip(d[:n], y)]
    dn = sum(a * c for a, c in zip(u, y))
    per = {}
    for f in folder.glob(f'r14s_{m}_*.jsonl'):
        for line in open(f):
            i, vals = json.loads(line)
            h = sum((lo + hi) / 2 * w for (lo, hi), w in zip(vals, u))
            E = sum(orb[i][0][0])
            per.setdefault(E, []).append(d[i] * h * h / dn)
    counts = {}
    for i, (s, g) in enumerate(orb):
        if i >= n: counts[sum(s[0])] = counts.get(sum(s[0]), 0) + 1
    for E in sorted(per):
        xs = per[E]; k = len(xs); mean = sum(xs) / k
        sd = math.sqrt(sum((x - mean) ** 2 for x in xs) / max(k - 1, 1))
        print(f'm={m} E={E}: sampled {k}/{counts[E]} orbits, shell content estimate {mean * counts[E]:.6f} '
              f'+- {sd / math.sqrt(k) * counts[E]:.6f} (1 sigma, sampling only)')

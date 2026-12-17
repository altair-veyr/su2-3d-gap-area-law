"""Referee check of the beta=2, P=8, R=16 queue (cwd = review-seed-3x3/seed-3x3, rows copied in b2r16/).
  coverage : 48 files = 24 residues x 2 signs, every row n..len(orb)-1 exactly once, n values each;
  shells   : float recomputation of the shell contents of the variance from the stored rows [numerical];
  rebuild  : raw.json/ref.json rebuilt with the author's merge (slice3.run) + refine, compared to the
             coordinator's copies in ../../seed-3x3/out_beta2/.
Usage: python beta2_r16.py coverage|shells|rebuild"""
import sys, os, json, math, time
sys.path.insert(0, os.getcwd())
from pathlib import Path
from slice3 import run, Q, orbit, weight, from_frac_pair, r_ratio
KEY, TOTAL, FOLDER = '0de6b2d8a865969699fb', 24, Path('b2r16').resolve()
ORIG = Path('../../seed-3x3/out_beta2')
what = sys.argv[1]
t0 = time.time()
if what in ('coverage', 'shells'):
    orb = orbit(16, 0)
    n = sum(sum(s[0]) <= 8 for s, _ in orb)
    E = [sum(s[0]) for s, _ in orb]
    print('orbits', len(orb), 'states', sum(len(g) for _, g in orb), 'n (E<=8)', n, 'max E', max(E), flush=True)
    rows = {}
    for m in (0, 1):
        files = sorted(FOLDER.glob(f'{KEY}_{m}_*.jsonl'))
        assert len(files) == TOTAL, len(files)
        got = {}
        for f in files:
            j = int(f.stem.split('_')[-1])
            for line in open(f):
                k, vals = json.loads(line)
                assert k not in got and k % TOTAL == j and len(vals) == n
                assert all(math.isfinite(a) and math.isfinite(b) and a <= b for a, b in vals)
                got[k] = vals
        assert set(got) == set(range(n, len(orb))), 'coverage'
        byE = {}
        for k in got: byE[E[k]] = byE.get(E[k], 0) + 1
        print(f'm={m}: {len(files)} files, {len(got)} rows = orbits {n}..{len(orb)-1}, no duplicates, rows per E {dict(sorted(byE.items()))}', flush=True)
        rows[m] = got
    if what == 'shells':
        b = Q(2)
        r = [from_frac_pair(r_ratio(i, b)) for i in range(25)]
        coll = json.load(open('mass2.review.json'))           # same vector y (mu string checked)
        raw = json.load(open(ORIG / 'raw.json'))
        d = [weight(s[0], r).mid() for s, _ in orb]
        for m in (0, 1):
            assert coll[str(m)]['mu'] == raw[str(m)]['mu']
            y = coll[str(m)]['vector']
            u = [a * c for a, c in zip(d[:n], y)]
            dn = sum(a * c for a, c in zip(u, y))
            mu = float(raw[str(m)]['mu'][1:-1].split(',')[0])
            shell = {}
            for k, vals in rows[m].items():
                h = sum((lo + hi) / 2 * w for (lo, hi), w in zip(vals, u))
                shell[E[k]] = shell.get(E[k], 0.0) + d[k] * h * h / dn
            inner = sum(shell.values())
            print(f'm={m} shells (E=10..16): ' + ', '.join(f'{e}: {v:.6f}' for e, v in sorted(shell.items())) +
                  f'; sum {inner:.6f} (Ritz: E<=8 part = mu^2); author var_hi - tail_hi = '
                  f'{raw[str(m)]["var_hi"] - raw[str(m)]["tail_hi"]:.6f}', flush=True)
if what == 'rebuild':
    res = run(Q(2), 8, 16, job=('merge', TOTAL, FOLDER, KEY))
    json.dump(res, open('b2r16_raw.json', 'w'), indent=2)
    from refine import refine
    refine('b2r16_raw.json', 'b2r16_ref.json')
    for mine, theirs in (('b2r16_raw.json', 'raw.json'), ('b2r16_ref.json', 'ref.json')):
        a, c = json.load(open(mine)), json.load(open(ORIG / theirs))
        diff = [k for k in set(a) | set(c) if k not in ('seconds', 'rss') and a.get(k) != c.get(k)]
        print(mine, 'vs', theirs, 'IDENTICAL (except seconds/rss)' if not diff else f'DIFFERENT {diff}', flush=True)
print('elapsed', round(time.time() - t0), 's')

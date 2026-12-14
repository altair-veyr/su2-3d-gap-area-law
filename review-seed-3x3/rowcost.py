"""Referee timing probe for the beta=2, P=8, R=16 queue (cwd = review-seed-3x3/seed-3x3).
Times single matrix rows of slice3.run at chosen energies, each in a fresh call (cold amplitude
cache: pessimistic with respect to a job that shares the cache across its rows).  [numerical]"""
import sys, os, time, json, random
sys.path.insert(0, os.getcwd())
from pathlib import Path
import slice3
from slice3 import Q
from functools import lru_cache

t0 = time.time()
cached = lru_cache(None)(slice3.orbit)
orb = cached(16, 0)
slice3.orbit = cached
byE = {}
for i, (s, g) in enumerate(orb):
    byE.setdefault(sum(s[0]), []).append(i)
print('orbit enumeration', round(time.time() - t0, 1), 's; orbits', len(orb),
      {E: len(v) for E, v in sorted(byE.items())}, flush=True)
folder = Path('../rowcost_out'); folder.mkdir(exist_ok=True)
random.seed(7)
picks = [(E, i) for E in (12, 14, 16) for i in random.sample(byE[E], {12: 2, 14: 3, 16: 5}[E])]
res = []
for E, i in picks:
    t = time.time()
    slice3.run(Q(2), 8, 16, job=((0, i), len(orb) + 1, folder, f'probe{i}'))
    dt = time.time() - t
    res.append((E, i, dt))
    print('row', i, 'E', E, 'seconds', round(dt, 1), flush=True)
json.dump(dict(orbits={E: len(v) for E, v in byE.items()}, rows=res), open('../rowcost.json', 'w'), indent=1)

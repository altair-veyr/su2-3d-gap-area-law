"""Referee probe at beta=2: P=8, R=12 (all E=12 neutral orbits), sharded with slice3's own job
mechanism. Measures the in-space variance through E=12 and the certified R=12 tail. cwd = seed-3x3 copy."""
import sys, os, json
sys.path.insert(0, os.getcwd())
from pathlib import Path
from slice3 import run, Q
folder = Path('../r12_out').resolve(); folder.mkdir(exist_ok=True)
mode = sys.argv[1]
total = 3
part = 'merge' if mode == 'merge' else divmod(int(mode), total)
res = run(Q(2), 8, 12, job=(part, total, folder, 'r12'))
if mode == 'merge':
    json.dump(res, open(folder / 'raw.json', 'w'), indent=2)
    print(res)

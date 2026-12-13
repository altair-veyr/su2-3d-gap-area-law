"""One point from archived geometry, without writing the author's directory."""
import sys
import json
from pathlib import Path
from fractions import Fraction
root = Path(__file__).resolve().parents[1]/'lemma-M'
sys.path.insert(0,str(root))
import cert_traces as ct
assert (root/'out/cert_struct_EP8_N10.pkl').is_file(), 'Archived geometry required'
out = ct.certify(Fraction(3,2),ct.precompute())
old = json.loads((root/'out/cert2_300_200.json').read_text())
for k in ('F','G','Y4_0','Y4_1','sectors','eta_hi'):
    assert out[k] == old[k], k
    if k != 'sectors':
        print(k,out[k])
print('All sector diagnostics identical')

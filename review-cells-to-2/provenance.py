"""Referee (RCE): provenance of cells-to-2/out. Recompute run_par keys and queue3 keys locally and compare with .ok / complete files."""
import hashlib,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
C=ROOT/'cells-to-2'; S=ROOT/'seed-3x3'; F=ROOT/'full-band-corrected/code'; OUT=C/'out'
files=[C/'run.py',C/'run_par.py',*sorted(S.glob('*.py')),*sorted(F.glob('*.py'))]
blob=b''.join(p.read_bytes() for p in files)
pairs=[(1827,1855),(1855,1882),(1882,1907),(1907,1930),(1930,1951),(1951,1970),(1970,1986),(1986,2000)]
ok=True
for i,j in pairs+[(1810,1827)]:
    key=hashlib.sha256(blob+str((i,j,False,24)).encode()).hexdigest()
    d=OUT/str(i)
    names=['mid'] if i==1810 else ['bridge','ray','mid']+[f'c{k}' for k in range(48)]
    bad=[n for n in names if not (d/(n+'.ok')).is_file() or (d/(n+'.ok')).read_text()!=key]
    if i!=1810 and (not (d/'complete').is_file() or (d/'complete').read_text()!=key): bad.append('complete')
    # queue3 key: as adapted in run_par (files + bridge json)
    if i!=1810:
        # queue3 key as adapted by run_par: sha256(str((P,R,TOTAL)) + files + bridge json)[:20] = .jsonl prefix
        from fractions import Fraction as Q
        br=d/('bridge_'+str(Q(i,1000)).replace('/','_')+'.json')
        h=hashlib.sha256(str((8,16,24)).encode())
        for p in files+[br]: h.update(p.read_bytes())
        q=h.hexdigest()[:20]
        js=sorted(d.glob('*.jsonl'))
        prefixes={p.name.split('_')[0] for p in js}
        if prefixes!={q} or len(js)!=48: bad.append('jsonl key')
        print(i,'run_par key ok' if not bad else ('BAD',bad),'| jsonl',len(js),'prefix',prefixes,'recomputed queue3 key',q)
    else:
        print(i,'run_par key ok' if not bad else ('BAD',bad))
    ok&=not bad
print('ALL KEYS MATCH LOCAL SOURCES' if ok else 'KEY MISMATCH')

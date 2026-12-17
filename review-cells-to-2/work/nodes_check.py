"""RCE referee: for each new node (P=8, R=16): (1) coverage of the 48 row files (each orbit row exactly once,
in its residue class mod 24, finite, lo<=hi, right length); (2) rebuild raw.json/ref.json with the author's
merge (slice3.run merge mode, read-only on the rows) + refine, compare with cells-to-2/out/<node>/{raw,ref}.json
except seconds/rss; (3) .done markers / merge logs scanned separately (see README).
cwd = review-cells-to-2/work. Usage: python nodes_check.py [nodes...]"""
import sys,os,json,math,shutil,time
from pathlib import Path
from fractions import Fraction as Q
sys.path.insert(0,os.getcwd())
from slice3 import run, orbit
from refine import refine
OUT=Path('../../cells-to-2/out').resolve()
KEYS=dict(l.split() for l in """1827 73a1e9ecdc6b3472c63c
1855 59a9375040d43ed407ca
1882 d821bf1847af7e311550
1907 7bfc176ac60b57c2f4ce
1930 732d5f7fe8cb1c48d1a1
1951 bb74b946ed5187f313ed
1970 24aafe33be9b8d2b8b70
1986 0e332ee050f9d8264249""".splitlines())
TOTAL=24
nodes=sys.argv[1:] or list(KEYS)
orb=orbit(16,0); n=sum(sum(s[0])<=8 for s,_ in orb); E=[sum(s[0]) for s,_ in orb]
print('orbits',len(orb),'states',sum(len(g) for _,g in orb),'n',n,flush=True)
strip=lambda d:{k:v for k,v in d.items() if k not in ('seconds','rss')}
for i in nodes:
    t0=time.time(); key=KEYS[i]; src=OUT/i
    for m in (0,1):
        files=sorted(src.glob(f'{key}_{m}_*.jsonl')); assert len(files)==TOTAL
        got=set(); byE={}
        for f in files:
            j=int(f.stem.split('_')[-1])
            for line in open(f):
                k,vals=json.loads(line)
                assert k not in got and k%TOTAL==j and len(vals)==n, (i,m,k)
                assert all(math.isfinite(a) and math.isfinite(b) and a<=b for a,b in vals)
                got.add(k); byE[E[k]]=byE.get(E[k],0)+1
        assert got==set(range(n,len(orb))),'coverage'
        print(i,f'm={m}: 48/2 files, {len(got)} rows, per E {dict(sorted(byE.items()))}',flush=True)
    b=Q(int(i),1000); bj='bridge_'+str(b).replace('/','_')+'.json'
    shutil.copy(src/bj,bj)
    res=run(b,8,16,job=('merge',TOTAL,src,key))
    rd=Path(f'rebuild_{i}'); rd.mkdir(exist_ok=True)
    json.dump(res,open(rd/'raw.json','w'),indent=2)
    refine(rd/'raw.json',rd/'ref.json')
    same=[strip(json.load(open(rd/f)))==strip(json.load(open(src/f))) for f in ('raw.json','ref.json')]
    print(i,'rebuild raw/ref identical (except seconds/rss):',same,f'{time.time()-t0:.0f}s',flush=True)

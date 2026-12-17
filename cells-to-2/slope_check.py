"""Recompute slope by grouping label histograms and differentiating the Bessel series."""
from run import *
from ray import Torus,Multiplier,I,labels,states,isum,single,fb
from collections import defaultdict
from math import factorial,prod,fsum
m=json.loads((HERE/'mid1805.json').read_text())
t=Torus(6,6)
g=Multiplier([I(Q(x)) for x in m['gamma']])
groups=defaultdict(list)
seen=set()
for key,size in labels(t,5):
    if key in seen: continue
    seen.add(key)
    a=[0]*72
    for i,j in key: a[i]=j
    lab=tuple(a)
    for s in states(t,lab):
        groups[tuple(sorted(a))].append(size*fb.sq(isum(single(t,s,g))).lo)
c=Q(m['beta'])
def pair(j):
    terms=[(c/2)**(j+2*k)/factorial(k)/factorial(j+1+k) for k in range(32)]
    return float(sum(terms)),float(sum((j+2*k)*x for k,x in enumerate(terms))/sum(terms)/c)
p=[pair(j) for j in range(11)]
w={a:fsum(v)*prod(p[j][0]/p[0][0] for j in a) for a,v in groups.items()}
n=fsum(w.values())
s=fsum(v*fsum(p[j][1] for j in a) for a,v in w.items())/n
print('numerical only',len(w),n,s)
assert abs(n-m['num_lo'])<1e-10 and abs(s-m['slope'][0])<1e-10

"""Referee (RCE) tangent check: partial Rayleigh numerator num(x) at an endpoint x, with the gamma of the cell
centre (mid.json) kept FIXED, using the author's kernels (ray.py loop, gamma not recomputed).
Usage (cwd = review-cells-to-2/work): python endpoint_num.py MID.json X OUT.json
Output: num interval at X. Compared in tangent_check.py with the tangent L(X) used by collect.py."""
import sys,json,time,resource
from kernel import *
import fourbyfour as fb
from ray import labels
from fractions import Fraction as Q
mid=json.load(open(sys.argv[1])); x=Q(sys.argv[2]); out=sys.argv[3]
t0=time.monotonic()
t=Torus(mid['L'],mid['L']); fb.T=t; fb.BETA=x
degree=mid['degree']; gam=[Q(g) for g in mid['gamma']]
r=[from_frac_pair(r_ratio(i,x)) for i in range(2*degree+1)]
F=Multiplier([I(g) for g in gam])
terms=[]; seen=set()
for key,size in labels(t,degree):
    if key in seen: continue
    seen.add(key)
    a=[0]*t.E
    for i,j in key: a[i]=j
    lab=tuple(a)
    w=weight(lab,r)*size
    for s in states(t,lab):
        terms.append(w*fb.sq(isum(single(t,s,F))))
num=isum(terms)
res=dict(mid=sys.argv[1],x=str(x),degree=degree,orbits=len(seen),num_lo=num.lo,num_hi=num.hi,
         seconds=time.monotonic()-t0,rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
print(res); json.dump(res,open(out,'w'),indent=1)

"""One-sided cells. Run from repository root with -B."""
from fractions import Fraction as Q
import json, runpy
from math import factorial
from pathlib import Path
from functools import cache

ref = runpy.run_path("band-grid-2/ff-referee-grid.py")
lo, hi, exp, up, show = (ref[k] for k in ('log_lo','log_up','exp_up','_ceil_q','ceil9'))
opus = runpy.run_path("review-opus/ff_map_check.py")
rows = {Q(r['beta']): r for r in map(json.loads, Path('band-grid-2/points-final.log').read_text().splitlines())}
a,b = Q('1.80'),Q('1.85')
V=[8,16,32,64]

@cache
def norm(t,upper):
    u=t*t/4
    assert u<1
    s=sum(u**k/(factorial(k)*factorial(k+1)) for k in range(21))
    return hi(up(s+2*u**21/(factorial(21)*factorial(22)))) if upper else lo(ref['_floor_q'](s))

@cache
def P(t,i,h):
    return (hi if h else lo)(Q(rows[t]['traces'][i]['P'][h]))+3*V[i]*norm(t,h)

@cache
def lower(i,t):
    return max(P(a,i,0)+(t-a)*(P(a,i,0)-P(s,i,1))/(a-s)
               for s in map(Q,['1.70','1.75','1.78','1.79','1.795']) if s in rows)

def chord(x,y,t):
    return x+(y-x)*(t-a)/(b-a)

@cache
def charge(i,j,t):
    def endpoint(s):
        return (P(s,i,1)+hi(Q(rows[s]['r_upper'][j])) if j>=0 else
                hi(Q(rows[s]['odd_422_upper']))+3*V[i]*norm(s,1))+V[i]*s
    x,y=endpoint(a),endpoint(b)
    assert y>x
    return chord(x,y,t)+(y-x)*(t-a)*(b-t)/(2*a*a*lo(b/a))-V[i]*t

def cell(t):
    # one fixed lower affine support per denominator, chosen at t
    def support(i,s):
        return P(a,i,0)+(s-a)*(lower(i,t)-P(a,i,0))/(t-a)
    xy=[up(max(2*chord(P(a,i,1),P(b,i,1),s)-support(i+1,s) for s in (a,t))) for i in range(3)]
    # concavity remainder bounded on whole cell at t (t <= midpoint)
    assert t<=(a+b)/2
    def ratio(i,j,k,d):
        pad=charge(i,j,t)-chord(charge(i,j,a),charge(i,j,b),t)
        return up(exp(up(k*pad+max(k*chord(charge(i,j,a),charge(i,j,b),s)-support(d,s) for s in (a,t)))))
    rr=[ratio(i,j,1,i) for j,i in enumerate([0,1,2,2,1])]
    inputs=xy+rr+[3*ratio(1,-1,4,3)]
    f=opus['ff'](*inputs)['total']
    g=ref['ff'](*inputs)
    assert abs(f-g)<Q('1e-18')
    print(t,*(show(x) for x in inputs),show(max(f,g)))
    return max(f,g)

print('beta x y z r0 r1 r2 r3 r4 R2 Delta4 (upper)')
for n,goal in [(10,'.050'),(35,'.069'),(42,'.075'),(43,'.077'),(50,'.084')]:
    bound=cell(a+Q(n,10000))
    assert bound<Q(goal)

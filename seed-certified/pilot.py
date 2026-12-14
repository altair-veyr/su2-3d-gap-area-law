"""Exact one-link contraction and dense frontier sizes. No large allocations."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import factorial as fac,comb,prod
from collections import Counter
import json

b=Q(34,15)
# exp(b)<10 from a geometric tail
assert sum(b**i/fac(i) for i in range(15))+b**15/fac(15)/(1-b/16)<10
for k in range(4,40):
    eps=10*b**(k+1)/fac(k+1)/(1-b/(k+2))
    if eps<1 and 3072*eps/(1-eps)<Q(1,1000): break
def ceil12(x): return -(-x*10**12//1)
print('beta',b,'k',k,'eps and log K error upper in 1e-12',ceil12(eps),ceil12(3072*eps/(1-eps)))
D=15**k*fac(k)
coef=[34**i*15**(k-i)*(fac(k)//fac(i)) for i in range(k+1)]
L=4**(2*k)*fac(2*k+1)
def moment(a):
    if any(i%2 for i in a): return 0
    m=sum(a)//2
    return (L//(4**m*fac(m+1)))*prod(fac(i)//fac(i//2) for i in a)
def convolution(u,v):
    w=[0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v): w[i+j]+=x*y
    return w
def fourth(u):
    v=convolution(u,u)
    return convolution(v,v)
for aligned in (False,True):
    z=sum(prod(coef[i] for i in a)*moment([sum(a)] if aligned else a)
          for a in product(range(k+1),repeat=4))
    if aligned:
        check=sum(x*comb(i,i//2)//(i//2+1)*(L//(2**i)) for i,x in enumerate(fourth(coef)) if i%2==0)
    else:
        u=[coef[i]*fac(i)//fac(i//2) for i in range(0,k+1,2)]
        check=sum(x*(L//(4**i*fac(i+1))) for i,x in enumerate(fourth(u)))
    assert z==check
    print('aligned',aligned,'Taylor integral floor,ceil in 1e-12',z*10**12//(D**4*L),ceil12(Q(z,D**4*L)))
def plan(t):
    shape=(8,8,t)
    # Fix open temporal links and a tree on the initial slice.
    def keep(x,d):
        i,j,h=x
        if d==2:return h==t-1
        if h:return True
        return i==7 if d==0 else i!=0 or j==7
    def step(x,d):
        return tuple((v+(i==d))%shape[i] for i,v in enumerate(x))
    faces=[]
    for h,j,i in product(range(t),range(8),range(8)):
        x=(i,j,h)
        for a,c in combinations(range(3),2):
            faces.append([(y,d) for y,d in [(x,a),(step(x,a),c),(step(x,c),a),(x,c)] if keep(y,d)])
    left=Counter(l for f in faces for l in f)
    assert len(left)==128*t+1 and set(left.values())=={4}
    norm=sum(coef[i]*64**i for i in range(k+1))
    bits=(norm**len(faces)*L**len(left)).bit_length()+1
    active=set()
    peak=0
    updates=0
    for f in faces:
        size=prod(comb((4-left[l])*k+4,4) for l in active)
        peak=max(peak,size)
        updates+=size*sum((4**max(0,len(f)-1))**i for i in range(k+1))
        for l in f:
            left[l]-=1
            if left[l]: active.add(l)
            else: active.remove(l)
    assert not active
    print('T',t,'bits',bits,'peak slots log10 floor',len(str(peak))-1,
          'two buffers bytes log10 floor',len(str(2*peak*((bits+7)//8)))-1,
          'updates log10 floor',len(str(updates))-1,
          'core h log10 floor at 1e9/s',len(str(updates//(3600*10**9)))-1)
    return dict(shape=shape,beta=str(b),degree=k,order='h,j,i;01,02,12',bits=bits,
                peak_slots=str(peak),updates=str(updates),status='infeasible')
with open('jobs.json','w') as f: json.dump([plan(2),plan(8)],f,indent=2)

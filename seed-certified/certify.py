"""Run from seed-certified, with assertions on. Exact endpoints after JSON import."""
import json
from fractions import Fraction as Q
from pathlib import Path
from math import factorial,isqrt

assert __debug__
G=10**12
def up(x):
    return Q(-(-x*G//1),G)
def fmt(x):
    a=int(up(x)*G)
    assert a>=0
    return '%d.%012d'%divmod(a,G)
def sqrtup(x):
    m=isqrt(int(x*G*G))
    return Q(m+(m*m<x*G*G),G)
def logup(x):
    assert 1<=x<2
    t=(x-1)/(x+1)
    return up(2*(t+t**3/3+t**5/5+t**7/(7*(1-t*t))))
def W(a):
    assert 1<=a<2
    return up(1/(1-(a-1)**2/2))

def two(tag,beta):
    f='fourbyfour_'+tag+'_K6_E12.json'
    t='twobytwo_'+tag+'_N10_EP8.json'
    data,ray=[json.loads(Path(x).read_text()) for x in (t,f)]
    assert Q(data['beta'])==Q(ray['beta'])==beta
    s=data['sectors']
    def hi(m):
        return Q(s[f'0,{m}']['Y4'][1])+sum(Q(s[f'{i},{m}']['A4_hi']) for i in [1,2,3])
    z=(hi(0)**2+hi(1)**2)/2
    mu=Q(ray['m0']['mu'][0])
    assert mu>1
    e=logup(z*z/mu**4)
    print('n=2',beta,2/beta,'Z422+,twist+,Z442+,1/mu+,e+,margin-',*(fmt(v) for v in (hi(0),hi(1),z,1/mu,e,Q(1,20)-e)))
    assert e<Q(1,20)
    if beta==Q(6,5):
        for x in (t,f):
            old=json.loads((Path('../full-band-corrected/out')/x).read_text())
            new=json.loads(Path(x).read_text())
            for d in (old,new): d.pop('time_s',None)
            assert old==new
        print('archive match except time')
def three(a):
    w=W(a)
    b=up(a*a*w)
    power=up(a**36*w**18*W(b)**9)
    h=power
    for _ in range(4): h=sqrtup(h)
    assert h<2
    r=up(2/(1+Q(isqrt(int((2/h-1)*G*G)),G))-1)
    # independent checks via polynomial comparisons
    assert h**16>=power and 0<=r<1 and (1+r)**2>=h*(1+r*r)
    e=logup(1+sqrtup(r**3))*2
    assert (sum((e/2)**k/factorial(k) for k in range(1,11)))**2>=r**3
    return h,r,e

two('b1.20',Q(6,5))
two('ray',Q(17,15))
print('n=3 beta t A+ H+ r+ e+ e_plain+')
seen=set()
for line in Path('../band-grid-2/runs/points-final.log').read_text().splitlines():
    d=json.loads(line)
    beta=Q(d['beta'])
    if not Q(5,3)<=beta<=Q(9,5): continue
    f,a,c=d['traces'][1:]
    z=f['Z']
    q=(Q(z[0][1])-Q(z[2][0]))/2
    o=Q(d['odd_422_upper'])
    x=Q(a['P'][1])+2*o**2+q**2
    y=Q(a['Z'][0][1])
    lo=Q(c['Z'][0][0])
    A=up(min(x,y)**2/lo)
    h,r,e=three(A)
    plain=three(up(y*y/lo))[-1]
    print(beta,3/beta,*(fmt(v) for v in (A,h,r,e,plain)))
    if e<Q('0.0758'): seen.add(beta)
    if beta==Q('1.7'):
        assert e<Q('.044')
assert seen==set(map(Q,['1.69','1.70','1.71','1.75']))

# Independent sufficient inequalities at beta 17/10 with no new flux estimate.
row,=[json.loads(l) for l in Path('../band-grid-2/points-final.log').read_text().splitlines()
      if json.loads(l)['beta']=='17/10']
a,c=row['traces'][2:]
raw=Q(a['Z'][0][1])**2/Q(c['Z'][0][0])
delta=Q(row['FF_upper'])
# exp(delta) <= 1/(1-delta)
h=Q('1.1675')
r=Q('.085')
assert raw**72/(1-delta)**9<h**32
assert h*(1+r*r)<(1+r)**2 and 4*r**3<Q('.05')**2
print('independent FF check',h,r)

# Independent coarse check, replacing A4 by S2^2, no logarithm or grid.
for tag,limit in [('ray',Q('.00421')),('b1.20',Q('.0064'))]:
    s=json.load(open('twobytwo_'+tag+'_N10_EP8.json'))['sectors']
    mu=Q(json.load(open('fourbyfour_'+tag+'_K6_E12.json'))['m0']['mu'][0])
    t=[Q(s[f'0,{m}']['Y4'][1])+sum(Q(s[f'{i},{m}']['S2'][1])**2 for i in [1,2,3]) for m in (0,1)]
    assert sum(x*x for x in t)**2 < 4*mu**4*(1+limit+limit**2/2)
    print('independent S2 check',tag,limit)
a=Q('1.06')
b=a*a*W(a)
c=b*b*W(b)
assert W(c)<1+Q('.05')
print('n=4 sufficient A',a, 'W(C) upper',fmt(W(c)))

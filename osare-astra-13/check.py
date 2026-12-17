"""Exact rational upper bounds. No third-party dependencies."""
from fractions import Fraction as F
from math import isqrt
P=10**22

def up(x):
    return F(-(-x*P//1),P)

def expU(x):
    assert 0<=x<=1
    v=F(2)
    for i in range(32,0,-1):
        v=1+x*v/i
    return up(v)

def neglog(r):
    # range reduction, atanh series
    k=0
    while r<F(1,2):
        k+=1
        r*=2
    def series(t):
        return 2*sum(t**i/i for i in range(1,61,2))
    l=k*series(F(1,3))+series((1-r)/(1+r))
    return l,up(l+(k+1)*F(3,3**61))

def b(r):
    assert 0<r<=F(1,4)
    h=sum((-r)**i/(i+1) for i in range(11))
    return up((1+r)/(1-r)*((1+r*r)*h+r*neglog(r)[1]))

def radius(a):
    assert 1<a<2
    r=up(2*P/F(P+isqrt(int(P*P*(2/a-1))))-1)
    assert r<=F(1,4) and (1+r)**2>=a*(1+r*r)
    return r

def power(x,n):
    # enclose x^(1+1/n) by grid search
    y=x**(n+1)
    lo,hi=0,2*P
    target=y.numerator*P**n
    while hi-lo>1:
        m=(lo+hi)//2
        if m**n*y.denominator>=target: hi=m
        else: lo=m
    assert lo**n*y.denominator<target<=hi**n*y.denominator
    return F(lo,P),F(hi,P)

def step(r,n):
    for _ in range(2):
        a=power((1+r)**2,n)[1]/(1+power(r*r,n)[0])
        r=radius(up(a))
    return power(r,n)[1]

def floor6(x):
    return '%d.%06d'%divmod(x*10**6//1,10**6)

def run(x,s,end):
    r=radius(expU(F(x)))
    early=F(100)
    for n in range(s,end):
        r=step(r,n)
        early=min(early,neglog(r)[0]/(n+1))
    u=up(r*expU(b(r)/end))
    c=b(r)+b(u)
    assert r*expU(c/end)<=F(1,4)
    g=neglog(r)[0]-c*end/(end-1)
    assert g>0
    print(x,s,end,floor6(min(early,g/end)),floor6(s*min(early,g/end)))
print('x s end gap s*gap (lower)')
for x,s in [('0.055112',3),('0.07583',3),('0.11',3),('0.12',4),('0.125',6)]:
    run(x,s,50)
for x,s in [('0.05',100),('0.07583',100),('0.12',100),('0.13',3000),('0.1301',20000)]:
    run(x,s,s)
r=radius(expU(F('0.07583')))
for n in range(3,6):
    r=step(r,n)
assert (1+r)**2/(1+r*r)<1+F('0.0388')+F('0.0388')**2/2+F('0.0388')**3/6
print('doubling 3 -> 6 OK')

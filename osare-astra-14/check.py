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
    early=neglog(r)[0]/s
    for n in range(s,end):
        r=step(r,n)
        early=min(early,neglog(r)[0]/(n+1))
    u=up(r*expU(b(r)/end))
    c=b(r)+b(u)
    assert r*expU(c/end)<=F(1,4)
    g=neglog(r)[0]-c*end/(end-1)
    assert g>0
    print(x,s,end,floor6(min(early,g/end)),floor6(s*min(early,g/end)))
    mu=min(early,g/end)
    assert 2*s*mu>F('2.562')
    r=radius(expU(F(x)))
    assert r<=F('.0284')
    for n in range(s,2*s):
        r=step(r,n)
    assert r<F('.01')
    print("R_L upper grid numerator",int(r*P))
    for n in range(2*s,4*s):
        r=step(r,n)
    assert r<F(".005")

for x,s in [('.055112',3),('.044889',4)]:
    run(x,s,50)

# Rational checks for the tube estimates
D=F
def E(x):
    return expU(x/16)**16
def below(x,y):
    # exp(-x) < y from Taylor lower bound
    a=t=F(1)
    for i in range(1,60):
        t=t*x/i
        a+=t
    assert a*y>1
m=D('2.562')
p=D('.026')
below(2*m,D(".01"))
below(4*m,D(".0025"))
below(6*m,D('.002')*p)
below(3*m/2,p*D('.83'))
assert D('.83')**16<D('.052')
assert D('.01')**6<D('.052')*p**4
assert E(D('.48'))<D('1.62')
A=D('1.62')*D('2.01')**4*D('.18')**4
assert A<D('.028')
assert (2*A+D('.052'))/D('.9')<D('.18')
assert E(D('.1013')*36)*p<1
for r,z,cap,den in [(D('.0284'),D('.0284')**2,D('.06'),D('.883')),
                    (D('.001'),D('.001'),D('.01'),D('.9'))]:
    assert 1-((1-2*z)/(1+r))**2<cap
    assert 1-2*r-cap>=den
assert 3*D('.0284')**2/D('.883')<D('.003')
print('tube checks OK')

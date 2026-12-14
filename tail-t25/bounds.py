"""Exact rational upper bounds, no floating point."""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import json
G=10**62
def ceil(x): return -(-x.numerator//x.denominator)
def up(x): return Q(ceil(x*G),G)
def root(x): return Q(isqrt(int(x*G**2)),G)
def show(x,d=12):
    a=ceil(x*10**d)
    return f'{a//10**d}.{a%10**d:0{d}}'
def exp_hi(x):
    assert 0<=x<1
    return up(sum(x**k/factorial(k) for k in range(19))+2*x**19/factorial(19))
def c(b,j=0):
    # c0 and its derivative (j=1)
    def term(k):
        return (b/2)**(2*k)/factorial(k)/factorial(k+1)*(2*k/b if j else 1)
    assert 0<b<=12
    t=sum(term(k) for k in range(41))
    return t,t+2*term(41)
def r(A):
    assert 1<=A<2
    return up(2/(1+root(2/A-1))-1)
def power(x,a):
    # Upper bound x^a by integer bisection
    p,q=a.numerator,a.denominator
    y=x**p
    lo,hi=0,2*G
    assert y<=2**q
    while hi-lo>1:
        m=(lo+hi)//2
        if m**q*y.denominator>=G**q*y.numerator:hi=m
        else:lo=m
    return Q(hi,G)
def transfer(x,s,n):
    A=exp_hi(x)
    a=Q(n,s)
    for i in range(2): A=power(1+r(A),2*a)
    t=power(r(A),a)
    return 2*(t-t*t/2+t**3/3)
def step(A):
    def W(x):
        assert 1<=x<2
        return up(1/(1-(x-1)**2/2))
    a=W(A); B=A*A*a; b=W(B); C=B*B*b; w=W(C)
    return w,up(a**4*b*b*w-1)
def tail(x,L):
    A=exp_hi(x)
    while True:
        A,d=step(A);L*=2
        if A<=1+Q(1,10**20):
            assert step(Q(1)+Q(1,10**20))[0]<=1+Q(1,10**20)
            assert step(Q(1)+Q(1,10**20))[1]<=Q(2,10**39)
            return L,up((d+Q(2,7*10**39))/8)
def main():
    path=Path('../band-grid-2/runs')
    cells=[json.loads(l) for l in (path/'cells-final.log').read_text().splitlines()]
    b=Q('1.6')
    for cell in cells:
        a,end=map(Q,cell['cell'])
        assert a==b<end and Q(cell['FF_upper'])<=Q('.04489')
        b=end
    assert b==Q('1.8')
    data={Q(p['beta']):p for p in map(json.loads,(path/'points-final.log').read_text().splitlines())}
    def z(t,i):
        return Q(data[t]['traces'][3]['Z'][0][i])*c(t)[i]**192
    a=Q('.05')
    d=Q('.04043')
    assert Q(data[b]['FF_upper'])<=d
    B=up((z(b-a,1)*z(b+a,1)/z(b,0)**2)**2*exp_hi(d/2))
    print('B <=',show(B))
    assert B<=Q('1.437')
    h=Q('.00725')
    x=2*Q('.012309597711')+4*(B-1)*(h/a)**2
    print('h',show(h),'e4 <=',show(x))
    assert x<=Q('.0615')
    for s,n,y in [(4,5,'.04489'),(4,5,'.0615'),(3,5,'.067'),(3,6,'.064'),(3,7,'.058'),(3,8,'.051'),(4,8,'.064')]:
        u=transfer(Q(y),s,n)
        print('s n e_s cap e_n upper',s,n,y,show(u))
        assert u<Q('.05')
    print("e8 <= exp(e8)-1 <=",show(step(exp_hi(Q(".0615")))[0]-1))
    assert z(b-a,1)*z(b+a,1)<=Q("1.09")**2*z(b,0)**2
    # delta4 by telescoping and symmetric extrapolation
    def delta4(x,d):
        A=exp_hi(x); total=d/8
        for j in range(1,8):
            A,v=step(A); total+=v/8**(j+1)
        assert A<=1+Q(1,10**20)
        return total+Q(1,10**39)
    D4=max(delta4(Q(".04489"),Q(".04489")),2*delta4(Q(".01231"),d)+Q(".18")*(h/a)**2)
    print("delta4 <=",show(D4),"K5 <=",show(Q("1.808")*125*(root(2*D4*Q(5,4)**3)+Q(1,G))))
    L,t=tail(Q('.0615'),4)
    print('L',L,'delta <=',show(t,48))
    N=L*5//4
    D=t*Q(5,4)**3
    K=Q('1.808')*N**3*(root(2*D)+Q(1,G))
    print('N',N,'delta <=',show(D,48),'K <=',show(K,16))
    # Coarse K from link conditional and Jensen
    assert c(Q(12),1)[1] < Q('.88')*c(Q(12))[0]
    assert c(Q('1.6'))[0]>exp_hi(Q('.30'))
    for N in range(5,9):
        print('N, K max',N,show(min(Q(3),Q(2*N,5))*N**3*(Q('.88')-Q(1,8)*(1-Q(1,N))),4))
if __name__=='__main__':main()

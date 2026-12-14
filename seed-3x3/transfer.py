"""Fixed-beta 3 -> 5 bound, with independent rational root brackets."""
from fractions import Fraction as Q
import math,json,sys
import setup3
from chain import log_up
from ivl import I
scale=10**30
def power(x,n):
    x=x**n
    lo,hi=0,scale
    while Q(hi,scale)**3<x: hi*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if Q(m,scale)**3>=x: hi=m
        else: lo=m
    return Q(hi,scale)
def r(x):
    assert 1<=x<2
    return 2/(1+Q(math.isqrt(int((2/x-1)*scale**2)),scale))-1
def transfer(x):
    for _ in range(2):
        x=power(1+r(x),10)
    return 2*log_up(1+power(r(x),5))
def sensitivity():
    s=json.load(open('ref2.json'))
    M=Q(json.load(open('ray6.json'))['mu_lo'])
    for k in (4,5,6):
        v=Q(k,1000)
        H=0
        for m in '01':
            d=s[m]
            lo,hi=map(Q,d['mu'][1:-1].split(','))
            L=hi+v/(lo-Q(d['nu_hi']))
            U=(L**6+Q(d['excitedN_hi']))*(1+Q(s['eta_hi']))**54
            H+=U**2/2
        print('beta=2 if both V <=',v,'e3 ceiling',I(2*log_up(H/M**3)).fmt(12))
if __name__=='__main__':
    sensitivity()
    for path in sys.argv[1:]:
        data=json.load(open(path))
        M=Q(json.load(open('ray'+path[4:]))['mu_lo'])
        H=sum(Q(data[m]['Z_hi'])**2 for m in '01')/2
        print(data['beta'],'e5 upper',I(transfer((H/M**3)**2)).fmt(12))

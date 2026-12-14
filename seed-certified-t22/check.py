"""Coarse cross-check on the same archives. FF in exponential variables."""
from fractions import Fraction as Q
import json
from pathlib import Path
assert __debug__
def ceiling(x): return Q(-(-x*10**17//1),10**17)
def exp_hi(s):
    assert 0<=s<1
    return ceiling(1+s+s*s/2/(1-s/3))
def G(e,r):
    v=e*(1+r*r)-1
    assert 0<=v<1
    return ceiling(1/(1-v*v))
seen=set()
for l in Path('../band-grid-2/points-final.log').read_text().splitlines():
    d=json.loads(l)
    if d['beta'] not in ['8/5','9/5']:continue
    x,y,z=map(exp_hi,map(Q,d['x_y_z_upper']))
    i,j,k,m,n=map(Q,d['r_upper'])
    u,v,a=G(x,i),G(y,j),G(z,k)
    B=z*z*a*(1+m*m)**2
    r=2*k*k*v
    b=G(B,r)
    C=B*B*b*(1+(2*m*m*v)**2)**2
    h=G(y*y*v*(1+n*n)**2,2*j*j*u)
    A=C*(1+2*r*r*h)**2
    w=(A-1)**2/2
    assert 0<w<1
    t,s,_,c=[q['Z'] for q in d['traces']]
    o=(Q(s[0][1])**2-Q(s[1][0])**3/Q(t[1][1])**2)/2
    # Z488 >= Z444^4 exp(-Delta/2), Delta < .05 from FB cells.
    E=w/(1-w)+4*o**8/(Q(c[0][0])**4*Q('0.975'))
    limit=Q('.00105' if d['beta']=='8/5' else '.0125')
    assert E<limit
    print(d['beta'],'e4 <',limit)
    seen.add(d['beta'])
assert seen=={'9/5','8/5'}
# Independent coarse bounds on A from the printed, outward U0,U1,1/mu.
for beta,u,v,m,limit in [
 ('9/10','1.016330','.997749','.993157','.0008'),
 ('4/5','1.009471','.997702','.996488','.00035'),
 ('27/20','1.114572','1.022185','.938650','.005'),
 ('6/5','1.064213','1.006927','.966825','.0013')]:
    a=((Q(u)**2+Q(v)**2)/2)**2*Q(m)**4
    if Q(beta)<1:
        assert a<1+Q(limit)
    else:
        W=lambda x:1/(1-(x-1)**2/2)
        b=a*a*W(a)
        r=Q('.018' if beta=='27/20' else '.0074')
        assert a**36*W(a)**18*W(b)**9<((1+r)**2/(1+r*r))**16
        assert 4*r**3<Q(limit)**2
    print(beta,'e <',limit)

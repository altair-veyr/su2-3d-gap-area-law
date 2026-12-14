"""From this directory, python -B, assertions required."""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import json,sys,hashlib
assert __debug__
fb=Path('../full-band-corrected')
sys.path.insert(0,str(fb.resolve()))
import ray44
from ff_map_check import ff,exp_up
inputs=set()
inputs.add(Path('../band-grid-2/points-final.log'))
def read(path):
    inputs.add(path)
    return path.read_text()
G=10**14
def up(x): return Q(-(-x*G//1),G)
def fmt(x):
    assert x>=0
    return '%d.%014d'%divmod(int(up(x)*G),G)
def show(*xs):return ' '.join(map(fmt,xs))
def logup(x):
    assert 1<=x<2
    t=(x-1)/(x+1)
    return up(2*(t+t**3/3+t**5/5+t**7/(7*(1-t*t))))
def W(a):
    assert 1<=a<2
    return up(1/(1-(a-1)**2/2))
def root(x):
    k=isqrt(int(x*G*G))
    return Q(k+(k*k<x*G*G),G)
def small(beta):
    tag='b%.2f'%float(beta)
    t=json.loads(read(fb/'out'/f'twobytwo_{tag}_N10_EP8.json'))
    assert Q(t['beta'])==beta
    if beta==Q('1.35'):
        d=json.loads(read(fb/'out/ray44_i1.3500.json'))
        assert Q(d['anchor_beta'])==beta
        mu=Q(ray44.mu_piece(d,0,beta,beta))
    else:
        d=json.loads(read(fb/'out'/f'fourbyfour_{tag}_K6_E12.json'))
        assert Q(d['beta'])==beta
        mu=Q(d['m0']['mu'][0])
    s=t['sectors']
    def hi(m):
        return Q(s[f'0,{m}']['Y4'][1])+sum(Q(s[f'{i},{m}']['A4_hi']) for i in [1,2,3])
    z=(hi(0)**2+hi(1)**2)/2
    assert mu>1
    print(' U0 U1 Z442 1/mu upper',show(hi(0),hi(1),z,1/mu))
    return up(z*z/mu**4)
def three(a):
    w=W(a)
    b=up(a*a*w)
    power=up(a**36*w**18*W(b)**9)
    h=power
    for _ in range(4):h=root(h)
    assert h<2
    r=up(2/(1+Q(isqrt(int((2/h-1)*G*G)),G))-1)
    assert h**16>=power and 0<=r<1 and (1+r)**2>=h*(1+r*r)
    e=2*logup(1+root(r**3))
    print(' A H r upper',show(a,h,r))
    return e
def four(beta):
    d,=[x for x in map(json.loads,read(Path('../band-grid-2/runs/points-final.log')).splitlines()) if Q(x['beta'])==beta]
    r=list(map(Q,d['r_upper']))
    f=ff(*map(Q,d['x_y_z_upper']),*r,Q(d['R2_upper']))
    assert f['total']<=Q(d['FF_upper'])
    rb=2*r[2]**2*exp_up(f['gy'])
    rc=2*rb**2*exp_up(f['h'])
    A=up(exp_up(f['C1'])*(1+rc)**2)
    neutral=logup(W(A))
    u,v,_,c=[q['Z'] for q in d['traces']]
    o=(Q(v[0][1])**2-Q(v[1][0])**3/Q(u[1][1])**2)/2
    zlo=Q(c[0][0])**4*(1-f['total']/2)
    assert zlo>1 and 0<o<1
    charged=up(4*o**8/zlo)
    print(' FF C1 rc A neutral O822 charged upper',show(f['total'],f['C1'],rc,A,neutral,o,charged))
    return min(neutral+charged,Q(d['FF_upper']))
for t in (Q(20,9),Q(5,2)):
    print('t',t)
    for n,fun in enumerate([lambda b: logup(small(b)),lambda b:three(small(b)),four],2):
        e=fun(n/t)
        assert e<Q('.05')
        print('n beta e+ margin-',n,n/t,show(e,Q('.05')-e))
for p in [fb/'ray44.py',*sorted((fb/'code').glob('*.py'))]:
    inputs.add(p)
Path('inputs.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p}\n' for p in sorted(inputs)))

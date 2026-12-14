"""Numerics and model scenarios only."""
import ast,json,math,hashlib
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import quad
files=[]
def read(p):
    p=Path(p)
    files.append(p)
    return p.read_text()
data=json.loads(read('../osare-astra-6/plaquettes.json'))
def integrate(n,b):
    m=2*n
    a,c=[data[f'{m}x{i}x{m}'] for i in [n,m]]
    assert a.keys()==c.keys()
    keys=sorted(a,key=float)
    x=np.array([0,*map(float,keys)])
    assert b<=x[-1]
    y=np.array([0]+[a[k][0]-c[k][0] for k in keys])*24*n**3
    err=np.array([0]+[math.hypot(a[k][1],c[k][1]) for k in keys])*24*n**3
    w=CubicSpline(x,np.eye(len(x))).integrate(0,b)
    grid=np.r_[x[x<b],b]
    val=w@y
    assert abs(val-quad(CubicSpline(x,y),0,b,points=grid[:-1])[0])<1e-10
    return val,np.linalg.norm(w*err),np.trapezoid(np.interp(grid,x,y),grid)-val
rows=[]
for k,v in json.loads(read('../coverage-map/map7_deltas.json')).items():
    n,b,g=ast.literal_eval(k)
    if g=='G2' and n>=4 and v['d']>3*v['e']:rows.append((n,b,v['d'],v['e']))
k=.633383
n,b,d,s=np.array(sorted(rows)).T
x=n/(b-k)
X=np.column_stack([x**0,x,x*x])
w=d/s
p=np.linalg.lstsq(X*w[:,None],np.log(d)*w,rcond=None)[0]
print('G2 M1 N range coefficients chi2',len(x),min(x),max(x),p,np.sum(((X@p-np.log(d))*w)**2))
def logphi(x):return p[0]+x*(p[1]+x*p[2])
def logM(t):return logphi(t)-logphi(4/(4/t-k))
bounds=[float(l.split()[6]) for l in Path('certificate.txt').read_text().splitlines() if l.startswith('n beta e+ margin- 4 ')]
assert len(bounds)==2
for t,E in zip([20/9,2.5],bounds):
    M=math.exp(logM(t))
    drift=math.exp(logphi(t))*(1-1/M)
    print('t nominal ell seed ell inf M drift E+drift M*E',t,3.972*t*(1+.9*t/4),3.972*t,M,drift,E+drift,M*E)
    for h in (.05,.0758):
        for factor in (12,12.2,M):
            print('h factor allowed seed clearance',h,factor,h/factor,h/factor-E)
    for n in [4,6]:print('N n beta direct sigma trap-direct',n,n/t,*integrate(n,n/t))
print('S scan beta t log10(M) log10(M*8*z_upper^2)')
pts=[json.loads(l) for l in read('../band-grid-2/runs/points-final.log').splitlines()]
zs={Q(d['beta']):float(d['x_y_z_upper'][2]) for d in pts if Q(d['beta'])<=Q('1.8')}
for path in sorted(Path('../full-band-corrected/out').glob('chain_b*.json')):
    d=json.loads(read(path))
    if Q(d['beta'])>Q('.633383'):zs.setdefault(Q(d['beta']),float(Q(d['inputs']['zh'])))
for b,z in sorted(zs.items()):
    t=4/float(b)
    assert z>0
    print(b,t,logM(t)/math.log(10),logM(t)/math.log(10)+math.log10(8*z*z))
Path('scenario.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p}\n' for p in sorted(files)))

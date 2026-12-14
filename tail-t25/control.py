"""Numerical checks and sensitivity scenarios, one thread."""
import numpy as np
from scipy.special import iv
from scipy.interpolate import CubicSpline
from scipy.integrate import quad
from pathlib import Path
import math,json,csv
def read(p):return Path('../'+p).read_text()
print('N: OSA6 direct e6, stat, trapezoid minus spline')
data=json.loads(read('osare-astra-6/plaquettes.json'))
u,v=[data[f'12x{i}x12'] for i in [6,12]]
assert u.keys()==v.keys()
keys=sorted(u,key=float)
x=np.array([0,*map(float,keys)])
g=np.array([0]+[u[i][0]-v[i][0] for i in keys])*5184
se=np.array([0]+[math.hypot(u[i][1],v[i][1]) for i in keys])*5184
w=CubicSpline(x,np.eye(len(x))).integrate(0,2.4)
grid=np.r_[x[x<2.4],2.4]
print(w@g,np.linalg.norm(w*se),np.trapezoid(np.interp(grid,x,g),grid)-w@g)
print('N: base beta z sigma parity proxy sigma(indep.)')
for row in json.loads(read('seed-up/out/ffc_summary.json')):
    s=row['n']; key=str((2*s,s,s))
    y,z=row['ds'][1:]; sy,sz=row['errors']['ds'][1:]
    t=math.exp(row['logr'][key]['1']*2)
    st=row['errors']['logr'][key]['1']
    print(s,row['beta'],z,sz,z+2*(y+math.log((1+t)/2)),math.hypot(sz,2*sy,4*t*st/(1+t)))
# Square slices only. First two masses from the text table, absent in CSV.
rows=[(2.0719,3.5203,.0277),(2.2301,3.2925,.0211)]
for s in (4,6):
    for d in csv.DictReader(read(f'coverage-map/out4_flux_energies_n{s}.csv').splitlines()):
        if int(d['Lx'])==int(d['Ly'])==2*s:
            rows.append(tuple(float(d[k]) for k in ('beta','E_G','err_G')))
b,m,err=np.array(sorted(rows)).T
def spec(n,mass,flat=False):
    p=4*np.sin(np.pi*np.arange(2*n)/(2*n))**2
    en=mass if flat else np.arccosh(np.cosh(mass)+(p[:,None]+p)/2)
    t=np.broadcast_to(np.exp(-n*en),(2*n,2*n))
    return 2*np.log1p(t.sum())-np.log1p((t*t).sum())
print('N/S n beta mass sd e central sd low high shifted-model')
for n in range(5,13):
    beta=.4*n
    i=np.clip(b.searchsorted(beta)-1,0,len(b)-2)
    a=(beta-b[i])/(b[i+1]-b[i])
    mu=(1-a)*m[i]+a*m[i+1]
    sig=math.hypot((1-a)*err[i],a*err[i+1])
    estimate=spec(n,mu)
    print(n,*('%.5g'%x for x in (beta,mu,sig,estimate,(spec(n,mu-sig)-spec(n,mu+sig))/2,
           spec(n,mu*1.1),spec(n,mu*.9,True),spec(n,6.344/(beta-.633383)))))
print('Independent check: Haar integration for B, direct fractional transfer')
def c(b):return quad(lambda u:2/np.pi*np.sin(u)**2*np.exp(b*np.cos(u)),0,np.pi)[0]
z=[v*c(b)**192 for b,v in [(1.75,2.64305232679058),(1.8,2.956334078781296),(1.85,3.607677687559315)]]
B=(z[0]*z[2]/z[1]**2)**2*np.exp(.04043/2)
def odds(x):return np.expm1(x)/(1+np.sqrt(1-np.expm1(x)**2))
x=.0615
for _ in range(2):x=2.5*np.log1p(odds(x))
print(B,2*np.log1p(odds(x)**1.25))
assert abs(B-1.436628124932)<2e-11 and 2*np.log1p(odds(x)**1.25)<.049739108113

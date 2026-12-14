"""FF-budget scenarios adapted to e(s) with Rayleigh on (2s)^2 only."""
from math import comb,log
from scipy.special import iv
from pathlib import Path
import json
def u(b):return iv(2,b)/iv(1,b)
def tau(f,b,k):
    w=[(i+1)**2*iv(i+1,b)/iv(1,b) for i in range(100)]
    return f*sum(w[k+1:])*sum(w)**(f-1)
def trial(b):return .1211*(b/1.75)**(log(.1659/.1211)/log(2/1.75))
jobs=[]
for n,s,target in [(5,3,.067),(6,3,.064),(7,3,.058),(8,3,.051),(8,4,.064)]:
    b=.4*n
    f=s*s
    E=next(e for e in range(2,50,2) if f*u(b)**(e+2)<=4*u(1.5)**10)
    path=Path(f'../ff-budget/out/c{s}x{s}_E{20 if s==3 else 22}.txt')
    counts=[int(l.split()[0]) for l in (r[5:] for r in path.read_text().splitlines() if r.startswith('E='))]
    K=next(k for k in range(1,100) if tau(f,b,k)<=tau(4,1.5,8))
    R=next(k for k in range(1,100) if 4*f*trial(b)**(k+1)<=64*trial(1.5)**5)
    D=sum(counts[:E+1]) if E<len(counts) else None
    h=20/3600*f/4
    hours=[D*1.5/(8*f)*h*((K+1)/9)**4,D/f*h*((K+1)/9)**6*{5:3,6:4,7:7,8:10}[n]] if D else None
    ray=comb(4*f,R)/(4*f)*7e-5/3600 if R<4*f else None
    jobs.append(dict(n=n,beta=round(b,1),base=s,target_e=target,orbit_floor=((1<<(2*n*n))+32*n*n-1)//(32*n*n),
            E=E,neutral=D,face=K,GiB=80*(K+1)**(2*s)/2**30,Temple_core_h=hours,Rayleigh_degree=R,
            Rayleigh_top_core_h=ray))
print(json.dumps(jobs,indent=2))

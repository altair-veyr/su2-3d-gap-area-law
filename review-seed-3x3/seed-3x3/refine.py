"""Refine saved Temple calculations with sector-resolved second moments."""
from slice3 import *
from ivl import frac_hi
from finish import finish

def charged(b,N,m,e,E):
    r=[from_frac_pair(r_ratio(i,b)) for i in range(N+1)]
    f=Multiplier([(-1)**(m*k)*(k+1)*v for k,v in enumerate(r)])
    st=list(basis(E,e))
    @lru_cache(None)
    def val(j,x):
        return isum(single(T,(j,x),f))
    def entry(s,t):
        return isum(I(*sd_interval(k))*val(j,x) for j,x,k in product(T,s,t))
    return isum(len(g)*weight(s[0],r)*weight(t[0],r)*sq(entry(s,t))
                for s,g in orbit(E,e) for t in st)

def caps(b):
    with open('bridge_'+str(b).replace('/','_')+'.json') as f: data=json.load(f)
    assert Q(data['beta'])==b
    z=[I(*x) for m in '01' for x in data['Z'][m]]
    def power(x):
        return I(x.hi)*I(x.hi).sqrt()
    return [isum(power((z[0]+a*z[1]+c*z[2]+a*c*z[3])/4) for a in (1,-1)) for c in (1,-1)]

def refine(file,out):
    s=json.load(open(file))
    b=Q(s['beta'])
    even,odd=caps(b)
    em=I(1-Q(s['eta_hi']))**18
    even,odd=even/em,odd/em
    s.update(evenN_hi=even.hi,oddN_hi=odd.hi)
    for m in (0,1):
        rec=s[str(m)]
        C=charged(b,s['N'],m,1,5)
        mu=I(*map(Q,rec['mu'][1:-1].split(',')))
        X=even-mu**2-I(C.lo)
        assert X.hi>0 and odd.hi>=C.lo
        nu=I(X.hi).sqrt()
        assert mu.lo>nu.hi
        lam=mu+I(rec['var_hi'])/(mu-nu)
        exc=I(X.hi)**3+2*odd**3
        U=(lam**6+exc)*I(1+Q(s['eta_hi']))**54
        rec.update(chargedN_lo=C.lo,nu_hi=nu.hi,lambdaN_hi=lam.hi,Z_hi=U.hi,excitedN_hi=exc.hi)
    with open(out,'w') as f: json.dump(s,f,indent=2)

if __name__=='__main__':
    refine(*sys.argv[1:3])
    finish(sys.argv[2],sys.argv[3])

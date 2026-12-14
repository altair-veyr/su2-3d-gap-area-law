"""Independent rational checks of sector recombination and threshold."""
import json,sys,math
from fractions import Fraction as Q
def root(x):
    return Q(math.isqrt(int(x*10**60))+1,10**30)
def check(sf,rf):
    s=json.load(open(sf))
    ray=json.load(open(rf))
    assert ray['beta']==s['beta'] and ray['L']==6
    bridge=json.load(open('bridge_'+s['beta'].replace('/','_')+'.json'))
    assert bridge['beta']==s['beta']
    z=[list(map(Q,v)) for m in '01' for v in bridge['Z'][m]]
    eta=Q(s['eta_hi'])
    for c,key in [(1,'evenN_hi'),(-1,'oddN_hi')]:
        t=0
        for a in [1,-1]:
            v=sum(max(sgn*x for x in pair) for sgn,pair in zip([1,a,c,c*a],z))/4
            t+=v*root(v)
        assert t/(1-eta)**18<=Q(s[key])
    U=[]
    for m in '01':
        x=s[m]
        mu,h=map(Q,x['mu'][1:-1].split(','))
        v=Q(x['var_hi'])
        nu=Q(x['nu_hi'])
        y=Q(s['evenN_hi'])-mu**2-Q(x['chargedN_lo'])
        assert nu**2>=y and mu>nu
        lam=h+v/(mu-nu)
        assert lam<=Q(x['lambdaN_hi'])
        exc=y**3+2*Q(s['oddN_hi'])**3
        assert exc<=Q(x['excitedN_hi'])
        U.append(Q(x['Z_hi']))
        assert (lam**6+exc)*(1+eta)**54<=U[-1]
    ratio=sum(x*x for x in U)/(2*Q(ray['mu_lo'])**3)
    target=Q(67,2000)
    lower=sum(target**k/math.factorial(k) for k in range(10))
    print(sf,rf,'independent sufficient test',ratio<=lower,'ratio ceil 1e-10',math.ceil(10**10*ratio))
if __name__=='__main__': check(*sys.argv[1:])

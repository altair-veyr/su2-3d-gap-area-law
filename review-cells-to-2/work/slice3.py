"""Translation invariant Ritz subspace and full-space Temple residual."""
from kernel import *
from fractions import Fraction as Q
import json,sys,time,math,resource
from bessel import wilson_min,wilson_tail_sup
from amplitudes import product
from su2exact import sd_interval
from fourbyfour import sq
from spinnet import canonical
from collections import defaultdict

def orbit(E,e):
    d=defaultdict(list)
    for s in basis(E,e):
        d[canonical(T,s)].append(s)
    return sorted(d.items(),key=lambda z:(sum(z[0][0]),z[0]))

def ceiling(b):
    with open('bridge_'+str(b).replace('/','_')+'.json') as f: data=json.load(f)
    assert Q(data['beta'])==b
    z=[I(*x) for m in '01' for x in data['Z'][m]]
    u=[]
    for a,c in it.product([1,-1],repeat=2):
        v=(z[0]+a*z[1]+c*z[2]+a*c*z[3])/4
        u.append(I(v.hi)*I(v.hi).sqrt())
    return isum(u)

def run(b,P,R,N=11,job=None,extra=None):
    start=time.monotonic()
    assert 0<b<=2 and 0<=P<=R<=16 and R%2==P%2==0 and 8<=N<=16
    r=[from_frac_pair(r_ratio(i,b)) for i in range(2*N+1)]
    assert r_ratio(1,b)[0]>=b/6
    alpha=r[1]**(R+2)
    a=[(k+1)*r[k] for k in range(N+1)]
    c=[isum(x*y for k,x in enumerate(a) for l,y in enumerate(a) if adm(k,l,j)) for j in range(2*N+1)]
    tau=wilson_tail_sup(b,N)
    eta=tau/(wilson_min(b)-tau)
    assert 0<eta<Q(1,1000)
    cap=ceiling(b)/I(1-eta)**18
    orb=orbit(R,0)
    n=sum(sum(s[0])<=P for s,_ in orb)
    if extra:
        assert not job and (P,R,N)==(8,10,11)
        old=json.load(open(extra)) if extra!='collect' else dict(P=P,R=R,N=N,beta=b)
        assert (old['P'],old['R'],old['N'],Q(old['beta']))==(P,R,N,b)
        remaining=[(s,g) for s,g in orbit(12,0) if sum(s[0])==12]
        orb=orb[:n]+[(s,g) for s,g in remaining if max(s[0])==1]
        rho=I(max([weight(s[0],r).hi for s,g in remaining if max(s[0])>1]))/alpha
        # Include E >=14 with outward multiplication.
        rho=I(max(rho.hi,(r[1]**14/alpha).hi))
        assert 0<rho.lo<=rho.hi<1
    d=[weight(s[0],r) for s,_ in orb]
    mult=[len(g) for _,g in orb]
    root=[I(x).sqrt() for x in mult]
    def matrix(m,second=False):
        F=Multiplier([(-1)**(m*k)*x for k,x in enumerate(c if second else a)])
        @lru_cache(120000)
        def amp(J,x):
            return isum(single(T,(J,x),F))
        def entry(s,t):
            return isum(I(*sd_interval(k))*amp(J,x) for J,x,k in product(T,s,t))
        rows=[]
        if job and not second:
            part,total,folder,key=job
            if part=='merge':
                stored={}
                for j in range(total):
                    with open(folder/f'{key}_{m}_{j}.jsonl') as f:
                        for line in f:
                            k,values=json.loads(line)
                            assert k not in stored and k%total==j and len(values)==n
                            stored[k]=[I(*x) for x in values]
                assert set(stored)==set(range(n,len(orb)))
            else:
                if part[0]!=m: return
                path=folder/f'{key}_{m}_{part[1]}.jsonl'
                done=set()
                if path.exists():
                    with open(path) as f:
                        for line in f:
                            k,values=json.loads(line)
                            assert k not in done and k%total==part[1] and len(values)==n
                            done.add(k)

        for i,(s,_) in enumerate(orb[:n] if second else orb):
            if job and not second:
                if part=='merge':
                    if i>=n:
                        rows.append(stored[i])
                        continue
                elif i<n or i%total!=part[1] or i in done:
                    continue
            row=[]
            for j,(t,g) in enumerate(orb[:n]):
                if j<i:
                    val=isum(entry(t,u) for u in orb[i][1])*root[j]/root[i] if mult[i]<len(g) else isum(entry(s,u) for u in g)*root[i]/root[j]
                elif j==i:
                    val=isum(entry(s,u) for u in g)
                else:
                    val=None
                row.append(val)
            if job and not second and part!='merge':
                with open(path,'a') as f:
                    print(json.dumps([i,[[v.lo,v.hi] for v in row]],allow_nan=False),file=f)
            else:
                rows.append(row)
            if i%20==0: print('progress',m,second,i,amp.cache_info(),round(time.monotonic()-start,1),flush=True)
        amp.cache_clear()
        if job and not second and part!='merge': return
        for i in range(n):
            for j in range(i): rows[j][i]=rows[i][j]
        amp.cache_clear()
        return rows
    out=dict(beta=str(b),N=N,P=P,R=R,orbits=len(orb),states=sum(mult),S2N_hi=cap.hi,eta_hi=I(eta).hi)
    for m in range(2):
        M=matrix(m)
        if M is None: continue
        if not extra: B=matrix(m,True)
        # uncertified power iteration, only choosing a vector
        y=[1.]+[0.]*(n-1)
        for _ in range(30):
            z=[math.fsum(x.mid()*v.mid()*w for x,v,w in zip(row,d,y)) for row in M[:n]]
            y=[v/z[0] for v in z]
        u=[x*w for x,w in zip(d,y)]
        norm=isum(x*w for x,w in zip(u,y))
        h=[isum(x*w for x,w in zip(row,u)) for row in M]
        mu=isum(x*w for x,w in zip(h,u))/norm
        if extra=='collect':
            out.update(extra_E12=sum(mult[n:]),rho_hi=rho.hi)
            out[str(m)]=dict(mu=mu.fmt(14),vector=y,mass_hi=(isum(sq(x) for x in h[n:])/norm).hi)
            continue
        if extra:
            prev=old[str(m)]
            assert prev['mu']==mu.fmt(14)
            # Original interval operations imply var_hi - tail_hi >= inP/norm - mu^2.
            mass=isum(sq(x) for x in h[n:])/norm
            tail=rho*I(prev['tail_hi'])+(1-rho)*alpha*mass
            var=I(prev['var_hi'])-I(prev['tail_hi'])+tail
            out.update(extra_E12=sum(mult[n:]),rho_hi=rho.hi,source=extra)
        else:
            full=isum(x*y1*y2 for row,y1 in zip(B,u) for x,y2 in zip(row,u))
            tail=alpha*(full-isum(sq(x) for x in h))/norm
            assert tail.hi>=0
            A=isum(x*sq(w) for x,w in zip(d,h))/norm+I(0.,tail.hi)
            var=A-sq(mu)
        nu2=cap-sq(mu)
        nu=nu2.sqrt()
        assert mu.lo>nu.hi and var.hi>=0
        lam=mu+I(0.,var.hi)/(mu-nu)
        upper=(lam**6+nu2**3)*I(1+eta)**54
        out[str(m)]=dict(mu=mu.fmt(14),tail_hi=tail.hi,var_hi=var.hi,nu_hi=nu.hi,lambdaN_hi=lam.hi,
            Z_lo=(mu**6*I(1-eta)**54).lo,Z_hi=upper.hi,excitedN_hi=(nu2**3).hi)
        print(out[str(m)],flush=True)
    out.update(seconds=time.monotonic()-start,rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return out

if __name__=='__main__':
    b,P,R,file=sys.argv[1:5]
    result=run(Q(b),int(P),int(R),extra=sys.argv[5] if len(sys.argv)>5 else None)
    with open(file,'w') as f: json.dump(result,f,indent=2)

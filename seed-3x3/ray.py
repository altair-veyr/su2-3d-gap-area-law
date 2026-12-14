"""Product Rayleigh, orbit sums over all intertwiners per link assignment."""
from kernel import *
import fourbyfour as fb
from fractions import Fraction as Q
import sys,time,json,resource

def maps(t):
    for flip,a,b in it.product(range(2),[1,-1],[1,-1]):
        for dx,dy in map(t.xy,range(t.F)):
            def move(i):
                x,y=t.xy(i)
                if flip: x,y=y,x
                return t.vid(a*x+dx,b*y+dy)
            yield tuple(move(i) for i in range(t.F))

def labels(t,degree):
    edges={tuple(sorted(f)):i for i,f in enumerate(t.link_faces)}
    actions=list(maps(t))
    linkmaps=[tuple(edges[tuple(sorted((p[i],p[j])))] for i,j in t.link_faces) for p in actions]
    found=set()
    for k in range(degree+1):
        for faces in it.combinations_with_replacement(range(t.F),k):
            if faces in found: continue
            found.update(tuple(sorted(p[i] for i in faces)) for p in actions)
            heights=[faces.count(i) for i in range(t.F)]
            opts=[range(abs(heights[i]-heights[j]),heights[i]+heights[j]+1,2) for i,j in t.link_faces]
            seen=set()
            for lab in it.product(*opts):
                key=tuple((j,v) for j,v in enumerate(lab) if v)
                if key in seen: continue
                imgs={tuple(sorted((p[j],v) for j,v in key)) for p in linkmaps}
                seen.update(imgs)
                yield min(imgs),len(imgs)

def run(b,degree,L,file,shift=4):
    start=time.monotonic()
    t=Torus(L,L)
    assert 3<=L<=6 and 1<=degree<=6 and 0<b<=2
    fb.T=t
    fb.BETA=b
    r=[from_frac_pair(r_ratio(i,b)) for i in range(2*degree+1)]
    # Fixed trial, inspired by the first correction from D.
    trial=b+Q(shift)*Q(r[1].lo)**5
    gam=[Q(1)]+[(k+1)*Q(float(r_ratio(k,trial)[0])).limit_denominator(10**12) for k in range(1,7)]
    F=Multiplier([I(x) for x in gam])
    den=fb.denominator(gam,False)
    assert den.lo>0
    count,terms={},[]
    seen=set()
    for key,size in labels(t,degree):
        if key in seen: continue
        seen.add(key)
        a=[0]*t.E
        for i,j in key: a[i]=j
        lab=tuple(a)
        w=weight(lab,r)*size
        for s in states(t,lab):
            terms.append(w*fb.sq(isum(single(t,s,F))))
            count[sum(a)]=count.get(sum(a),0)+size
        if len(seen)%100==0:
            print(len(seen),len(terms),time.monotonic()-start,flush=True)
            with open(file+'.partial','w') as f:
                json.dump(dict(beta=str(b),degree=degree,L=L,orbits=len(seen),mu_lo=(isum(terms)/den).lo),f)
    num=isum(terms)
    out=dict(beta=str(b),degree=degree,L=L,orbits=len(seen),count=count,gamma=list(map(str,gam)),num=num.fmt(14),
        den=den.fmt(14),mu_lo=(num/den).lo,seconds=time.monotonic()-start,rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(out)
    with open(file,'w') as f: json.dump(out,f,indent=2)

if __name__=='__main__':
    b,d,L,file=sys.argv[1:5]
    run(Q(b),int(d),int(L),file,sys.argv[5] if len(sys.argv)>5 else 4)

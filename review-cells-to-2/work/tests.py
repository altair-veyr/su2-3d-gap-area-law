from slice3 import *
import amplitudes as base
import fourbyfour as fb
from spinnet import enumerate_states
from pathlib import Path
from ray import labels

def overlap(a,b):
    assert max(a.lo,b.lo)<=min(a.hi,b.hi),(a,b)

def tests():
    assert [len(list(basis(8,e))) for e in range(4)]==[274,84,84,240]
    assert len(list(basis(12,0)))==7213
    for e in range(4):
        for lab,x in basis(7,e):
            assert sum(lab)%2==((e&1)^(e>>1))
            for i in range(3):
                assert T.sector(T.translate(lab,x,i,i)[0])==e
    assert set(enumerate_states(T,5))==set(it.chain.from_iterable(basis(5,e) for e in range(4)))
    print('3x3 shells, small exhaustive basis and cuts OK')
    b=Q(3,2)
    a=[(k+1)*from_frac_pair(r_ratio(k,b)) for k in range(7)]
    F=Multiplier(a)
    for L in (2,3,4):
        t=Torus(L,L)
        for f in (0,1):
            lab=tuple(int(i in dict(t.boundary[f])) for i in range(t.E))
            s=next(states(t,lab))
            for x,y in zip(single(t,s,F),base.single(t,s,F)): overlap(x,y)
            overlap(isum(single(t,s,F)),isum(single(t,t.translate(*s,1,1),F)))
    folder=Path('../full-band-corrected/out')
    rec=json.load(open(folder/'fourbyfour_b1.50_K6_E12.json'))['m0']
    gamma=list(map(Q,rec['gamma']))
    fb.T=Torus(4,4)
    fb.BETA=b
    overlap(fb.denominator(gamma,False),I(*rec['den']))
    # D4 sum versus every individual assignment in the same family
    t=fb.T
    fast=[]; slow=[]
    r=[from_frac_pair(r_ratio(k,b)) for k in range(7)]
    for key,n in labels(t,2):
        lab=tuple(dict(key).get(i,0) for i in range(t.E))
        fast.extend(n*weight(lab,r)*sq(isum(single(t,s,F))) for s in states(t,lab))
    for f,g in it.combinations_with_replacement(range(t.F),2):
        A,B=set(dict(t.boundary[f])),set(dict(t.boundary[g]))
        for occ in it.product([0,2],repeat=len(A&B)):
            lab=tuple(dict(zip(sorted(A&B),occ)).get(i,int(i in A^B)) for i in range(t.E))
            if f==g and sum(lab)==0: continue
            slow.extend(weight(lab,r)*sq(isum(base.single(t,s,F))) for s in states(t,lab))
    slow.append(sq(isum(single(t,((0,)*t.E,(0,)*t.V),F))))
    for f in range(t.F):
        lab=tuple(int(i in dict(t.boundary[f])) for i in range(t.E))
        slow.extend(weight(lab,r)*sq(isum(base.single(t,s,F))) for s in states(t,lab))
    overlap(isum(fast),isum(slow))
    print('2x2/3x3/4x4 sparse vs original amplitudes, translation, 4x4 denominator and D4 OK')
    # 2x2 Tr3 lies between Tr4^(3/4) and sqrt(Tr2 Tr4)
    ref=json.load(open(folder/'twobytwo_b1.50_N10_EP8.json'))['sectors']
    for m in '01':
        z=I(*json.load(open('bridge_3_2.json'))['Z'][m][0])
        u=isum(I(*ref[e+','+m]['S2']) for e in '0123')
        v=I(*ref['0,'+m]['Y4'])+isum(I(0.,ref[e+','+m]['A4_hi']) for e in '123')
        overlap(z,I((v**3).sqrt().sqrt().lo,(u*v).sqrt().hi))
    print('2x2 Tr3 vs archived Tr2, Tr4 OK')
    # Perturbative check via exact compressed vacuum and 9 plaquettes.
    for b in (Q(1,5),Q(1,10)):
        a=[(k+1)*from_frac_pair(r_ratio(k,b)) for k in range(7)]
        F=Multiplier(a)
        u=a[1]/2
        vacuum=next(basis(0,0))
        plaq=next(s for s in basis(4,0) if sum(s[0])==4)
        A=isum(single(T,vacuum,F))
        delta=isum((a[k]/(k+1))**9 for k in range(1,7))
        overlap(A,1+delta)
        B=isum(single(T,plaq,F))
        coeff=9*u**4*sq(B)/u**6
        print(b,'(vacuum-1)/u^9',(delta/u**9).fmt(7),'mix/u^6',coeff.fmt(8))
        assert abs(coeff.mid()-36)<1e-4 and abs((delta/u**9).mid()-1)<0.02
if __name__=='__main__': tests()

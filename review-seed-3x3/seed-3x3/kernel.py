"""Odd torus basis and sparse face sum, adapted from full-band-corrected."""
import setup3
import itertools as it
import numpy as np
from lattice import Torus
from spinnet import vertex_options
from amplitudes import regions, prefactor, sixj_table, Multiplier
from ivl import I, vmul, vsum, isum, from_frac_pair
from bessel import r_ratio
from su2exact import adm
from functools import lru_cache

T=Torus(3,3)
options=lru_cache(None)(vertex_options)

def states(t,lab):
    return ((lab,x) for x in it.product(*(options(*(lab[i] for i in v)) for v in t.legs)))

def basis(E,e):
    for bits in it.product(range(2),repeat=8):
        mask=(0,)+bits
        p=[mask[i]^mask[j] for i,j in T.link_faces]
        for x in range(3):
            p[T.h(x,0)]^=e&1
            p[T.v(0,x)]^=e>>1
        for n in range((E-sum(p))//2+1):
            for links in it.combinations_with_replacement(range(18),n):
                a=p.copy()
                for j in links: a[j]+=2
                yield from states(T,tuple(a))

def weight(lab,r):
    w=I(1.)
    for j in lab:
        if j: w=w*r[j]
    return w

def grids(t,lab,K):
    reg,sizes=regions(t,lab)
    links=[(reg[i],reg[j],n) for (i,j),n in zip(t.link_faces,lab) if n]
    # Extend along the most constrained frontier first.
    order=[sizes.index(max(sizes))]
    while len(order)<len(sizes):
        order.append(max(set(range(len(sizes)))-set(order),
            key=lambda u:sum((i==u and j in order) or (j==u and i in order) for i,j,n in links)))
    check=[[] for i in order]
    for i,j,n in links:
        check[max(order.index(i),order.index(j))].append((i,j,n))
    a=[0]*len(order)
    def extend(b):
        if b==len(a):
            yield tuple(a)
            return
        u=order[b]
        low,high,step=0,K,1
        for i,j,n in check[b]:
            if i==j:
                if n%2: return
                low=max(low,n//2)
            else:
                x=a[i if j==u else j]
                low=max(low,abs(n-x))
                high=min(high,n+x)
                step=2
                parity=(n+x)%2
        if step==2: low+=(low-parity)%2
        for k in range(low,high+1,step):
            a[u]=k
            if all(adm(a[i],a[j],n) for i,j,n in check[b]):
                yield from extend(b+1)
    return reg,sizes,extend(0)

def single(t,psi,F,twist_face=0):
    labels,xs=psi
    K=F.K
    reg,sizes,seq=grids(t,labels,K)
    r=len(sizes)
    ev,od=[],[]
    while True:
        batch=list(it.islice(seq,8192))
        if not batch: break
        grid=np.asarray(batch).T
        lo = np.ones(grid.shape[1])
        hi = np.ones(grid.shape[1])
        for v in range(t.V):
            nE, nN, nW, nS = (labels[l] for l in t.legs[v])
            x = xs[v]
            kNE, kNW, kSW, kSE = (grid[reg[f]] for f in t.corners[v])
            t1lo, t1hi = sixj_table(nE, nN, x, K)
            t2lo, t2hi = sixj_table(nW, nS, x, K)
            lo, hi = vmul(lo, hi, t1lo[kNW, kSE, kNE], t1hi[kNW, kSE, kNE])
            lo, hi = vmul(lo, hi, t2lo[kSE, kNW, kSW], t2hi[kSE, kNW, kSW])
        for R in range(r):
            flo, fhi = F.lo[grid[R]], F.hi[grid[R]]
            for _ in range(sizes[R]):
                lo, hi = vmul(lo, hi, flo, fhi)
        par = grid[reg[twist_face]] % 2
        ev.append(vsum(lo[par==0],hi[par==0]))
        od.append(vsum(lo[par==1],hi[par==1]))
    pre=prefactor(t,psi)
    return isum(ev)*pre,isum(od)*pre

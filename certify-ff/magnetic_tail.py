"""ALT complement via magnetic marginals and a tilted electric remainder."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import prod

from cff2 import I, Rectangle, electric_moments, c0, eta, geometric


@cache
def geometry_data(lengths, cutoff):
    from shell4 import geometry
    lattice = geometry(lengths)
    boundaries = [sum(1<<e for e,_ in lattice.face_cycle(p)) for p in range(lattice.AREA)]
    seams, cycles = [], []
    for axis in (0,1):
        seams.append(sum(1<<e for e in range(axis,lattice.LINKS,2)
                         if lattice.xy(e//2)[axis] == lengths[axis]-1))
        cycles.append(sum(1<<e for e in range(axis,lattice.LINKS,2)
                          if lattice.xy(e//2)[1-axis]==0))
    parity = {0}
    for cycle in boundaries[:-1]+cycles:
        parity |= {mask^cycle for mask in parity}
    vertices = [tuple(lattice.step(v,d)[0] for d in range(4)) for v in range(lattice.AREA)]
    dual = [(lattice.left_face(e,1),lattice.left_face(e,-1)) for e in range(lattice.LINKS)]
    links = range(lattice.LINKS)
    increments = {k:list(combinations_with_replacement(links,k)) for k in range(cutoff//2+1)}

    @cache
    def singlet(a,b,c,d):
        low, high = max(b-a,d-c), min(a+b,c+d)
        return 0 if (a+b+c+d)%2 or high<low else 1+(high-low)//2

    @cache
    def regions(mask):
        regs = sorted(lattice.regions(mask),key=int.bit_count,reverse=True)
        owner = {p:i for i,r in enumerate(regs) for p in range(lattice.AREA) if r>>p&1}
        return tuple(r.bit_count() for r in regs), [(e,owner[p],owner[q]) for e,(p,q) in enumerate(dual)
                                                    if owner[p]!=owner[q]]

    grouped = Counter()
    for mask in sorted(parity):
        energy = mask.bit_count()
        if energy > cutoff:
            continue
        c = sum(((mask&s).bit_count()%2)<<j for j,s in enumerate(seams))
        base = [mask>>e&1 for e in links]
        for k in range((cutoff-energy)//2+1):
            for inc in increments[k]:
                ns = base.copy()
                support = mask
                for e in inc:
                    ns[e] += 2
                    support |= 1<<e
                dim = 1
                for edges in vertices:
                    dim *= singlet(*sorted(ns[e] for e in edges))
                    if not dim:
                        break
                if not dim:
                    continue
                sizes, adj = regions(support)
                reached = {0}
                tree = []
                for _ in sizes[1:]:
                    n, child = min((ns[e], b if a in reached else a) for e,a,b in adj
                                   if (a in reached)!=(b in reached))
                    reached.add(child)
                    tree.append((sizes[child],n))
                spins = tuple(sorted(n for n in ns if n))
                grouped[c,spins,sizes[0],tuple(sorted(tree))] += dim
    return grouped


@cache
def tail_data(lengths,beta,t,q,cutoff):
    from cff2 import ratio

    tilt = 3
    area = lengths[0]*lengths[1]
    eps = eta(beta)
    spatial = Rectangle(lengths,t*beta,0)
    scale = ((1+eps)**t*c0(t*beta)/c0(beta)**t)**area
    full, spin_tail = electric_moments(lengths,beta,t,q,tilt)
    vac = sum(spatial.powers(area)) + geometric(t*beta,len(spatial.r)-4,0,area)
    groups = geometry_data(lengths,cutoff)
    prefix = [I(0) for _ in range(4)]
    terms = [I(0) for _ in range(4)]

    @cache
    def magnetic(root,tree):
        value = (sum((j+1)**2 * r for j,r in enumerate(spatial.powers(root)))
                 + geometric(t*beta,len(spatial.r)-4,2,root))
        for size,n in tree:
            value *= sum((j+1)*spatial.powers(size)[j] for j in range(0,min(2*n+1,len(spatial.r)),2))
        return value

    for (c,spins,root,tree),count in groups.items():
        w = count*prod(ratio(n,beta)**t for n in spins)
        if max(spins,default=0)<=q:
            prefix[c] += w*prod(n+1 for n in spins)*tilt**sum(spins)
        if sum(spins)>=6:
            terms[c] += w*magnetic(root,tree)
    mis = [(scale*(terms[c]+vac*((full[c]-prefix[c])/tilt**(cutoff+2)+spin_tail))).upper()
           for c in range(4)]
    return mis

"""Cross-check transfer orientation, shell counts and selected strand entries."""
from fractions import Fraction
from itertools import product

from cff2 import I, Rectangle, electric_moments, ratio, states
from magnetic_tail import geometry_data
from shell4 import ShellRectangle, geometry, shell_states, state_loops, vacuum_shell6
from certify import N


def intersect(a,b):
    assert max(a.lo,b.lo) <= min(a.hi,b.hi), (a.fmt(),b.fmt())


def electric_check(lengths,beta):
    # Enumerate spin-0/1 link labels without a transfer-matrix factorization.
    lat = geometry(lengths)
    incident = [tuple(lat.step(v,d)[0] for d in range(4)) for v in range(lat.AREA)]
    seams = [sum(1<<e for e in range(axis,lat.LINKS,2)
                 if lat.xy(e//2)[axis]==lengths[axis]-1) for axis in (0,1)]
    direct = [I(0) for _ in range(4)]
    for mask in range(1<<lat.LINKS):
        degrees = [sum(mask>>e&1 for e in edges) for edges in incident]
        if any(d%2 for d in degrees):
            continue
        multiplicity = 2**degrees.count(4)
        c = sum(((mask&s).bit_count()%2)<<j for j,s in enumerate(seams))
        direct[c] += multiplicity*(2*ratio(1,beta)**3)**mask.bit_count()
    row,_ = electric_moments(lengths,beta,3,1)
    for a,b in zip(direct,row):
        intersect(a,b)


def matrix_check(lengths,beta,m):
    closed = Rectangle(lengths,beta,m)
    engine = ShellRectangle(lengths,beta,m)
    a = geometry(lengths).AREA
    basis = states(lengths,2)
    representative = [basis[0],basis[1],basis[2],basis[1+a],
                      basis[2+a],basis[-1],basis[-2],basis[-lengths[0]-1]]
    for s,t in product(representative,repeat=2):
        if s[-1]==t[-1]:
            strands = state_loops(s,lengths)+state_loops(t,lengths)
            intersect(closed.pair(s,t),engine.evaluate(strands))
    chosen = shell_states(lengths,2)
    for c in range(4):
        count = sum(dim for (cc,_,_,_),dim in geometry_data(lengths,4).items() if cc==c)
        assert count == sum(state[-1]==c and state[3]*state[4]<=4 for state in chosen)
    if lengths==(2,2) and m==0:
        data = geometry_data(lengths,6)
        assert len(vacuum_shell6()) == sum(dim for (c,ns,_,_),dim in data.items() if c==0 and sum(ns)==6)
        lattice = geometry(lengths)
        exact = [I(1)]+[I(0)]*N
        haar = lattice.Engine([1]+[0]*N,(I,exact))
        haar.magnetic = 0
        for terms in vacuum_shell6():
            intersect(sum(x*y*haar.evaluate(a+b) for (x,a),(y,b) in product(terms,repeat=2)),I(1))


if __name__ == "__main__":
    beta = Fraction(3,2)
    for lengths in ((2,2),(2,4)):
        electric_check(lengths,beta)
        for m in (0,1):
            matrix_check(lengths,beta,m)
        print(lengths,"direct electric enumeration, shell dimensions and magnetic entries agree",flush=True)

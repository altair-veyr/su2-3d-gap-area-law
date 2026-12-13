"""Orthonormal E=4 parity graphs, including the two four-valent intertwiners."""
from itertools import combinations
from functools import cache
from pathlib import Path
import types

from cff2 import I, Rectangle, states
from certify import N, S


@cache
def geometry(lengths):
    width, height = lengths
    source_path = Path(__file__).with_name("strand_source.py")
    if not source_path.exists():
        source_path = Path(__file__).resolve().parents[1] / "su2-tail/rigorous/strands.py"
    source = source_path.read_text()
    assert source.count("AREA = SIDE*SIDE\n") == 1
    assert source.count("(y % SIDE)*SIDE") == 1
    source = source.replace("SIDE = 3\nAREA = SIDE*SIDE\n", f"SIDE = {width}\nHEIGHT = {height}\nAREA = SIDE*HEIGHT\n")
    source = source.replace("(y % SIDE)*SIDE", "(y % HEIGHT)*SIDE")
    # Include the spatial seam sign in one region, in interval arithmetic.
    needle = "w = self.weight(chis, sizes, assign)"
    assert source.count(needle) == 1
    source = source.replace(needle, needle+"\n                w *= (-1)**(self.magnetic*assign[next(k for k in range(R) if regs[k]&1)])")
    module = types.ModuleType("rectangle_strands")
    exec(compile(source,str(source_path),"exec"),module.__dict__)
    # TINY selects work only, and the engine explicitly encloses the omissions.
    module.TINY = 1e-12
    return module


def state_loops(s, lengths):
    lattice = geometry(lengths)
    kind, axis, p, n, _, _ = s
    if n == 0:
        return ()
    if kind == "plaq":
        return ((n,lattice.face_cycle(p)),)
    x,y = (0,p) if axis == 0 else (p,0)
    v = lattice.vid(x,y)
    cycle = []
    for _ in range(lengths[axis]):
        e, sign, v = lattice.step(v,axis)
        cycle.append((e,sign))
    return ((n,tuple(cycle)),)


def mask_of(cycles):
    return sum(1<<e for _,cycle in cycles for e,_ in cycle)


def shell_states(lengths, cutoff):
    lattice = geometry(lengths)
    chosen = states(lengths,cutoff)
    existing = {mask_of(state_loops(s,lengths)) for s in chosen if s[3]==1}
    seams = [sum(1<<e for e in range(axis,lattice.LINKS,2)
                 if lattice.xy(e//2)[axis] == lengths[axis]-1) for axis in (0,1)]
    for edges in combinations(range(lattice.LINKS),4):
        mask = sum(1<<e for e in edges)
        if mask in existing:
            continue
        vertices = [v for e in edges for v in lattice.link_ends(e)]
        if any(vertices.count(v)%2 for v in set(vertices)):
            continue
        c = sum(((mask&s).bit_count()%2)<<axis for axis,s in enumerate(seams))
        start = next((v for v in vertices if vertices.count(v)==4),min(vertices))
        remaining = list(edges)
        loops = []
        while remaining:
            if all(start not in lattice.link_ends(e) for e in remaining):
                start = lattice.link_ends(remaining[0])[0]
            current = start
            cycle = []
            while True:
                e = next(e for e in remaining if current in lattice.link_ends(e))
                remaining.remove(e)
                a,b = lattice.link_ends(e)
                cycle.append((e,1 if current==a else -1))
                current = b if current==a else a
                if current == start:
                    break
            loops.append((1,tuple(cycle)))
        product = tuple(loops)
        chosen.append((((I(1),product),),0,mask,1,4,c))
        if vertices.count(start)==4:
            assert len(loops)==2
            joined = ((1,loops[0][1]+loops[1][1]),)
            root = I(3).sqrt()
            chosen.append((((I(2)/root,joined),(-I(1)/root,product)),0,mask,1,4,c))
    return chosen


class ShellRectangle(Rectangle):
    def __init__(self,lengths,beta,magnetic):
        super().__init__(lengths,beta,magnetic)
        lattice = geometry(lengths)
        self.engine = lattice.Engine([float(a.lo/S) for a in self.r[:N+1]], (I,self.r[:N+1]))
        self.engine.magnetic = magnetic

    @cache
    def terms(self,state):
        if isinstance(state[0],str):
            return ((I(1),state_loops(state,self.lengths)),)
        return state[0]

    @cache
    def evaluate(self,strands):
        return self.engine.evaluate(strands)

    def pair(self,row,col):
        if isinstance(row[0],str) and isinstance(col[0],str):
            return super().pair(row,col)
        return sum(a*b*self.evaluate(tuple(sorted(u+v)))
                   for a,u in self.terms(row) for b,v in self.terms(col))


def inverse(cycle):
    return tuple((e,-s) for e,s in reversed(cycle))


@cache
def vacuum_shell6():
    """The neutral E=6 space on 2x2 consists of 24 one-dimensional patterns."""
    lengths = (2,2)
    lattice = geometry(lengths)
    seams = [sum(1<<e for e in range(axis,lattice.LINKS,2)
                 if lattice.xy(e//2)[axis]==1) for axis in (0,1)]
    states6 = []
    inv_sqrt3 = I(1)/I(3).sqrt()
    for edges in combinations(range(lattice.LINKS),4):
        mask = sum(1<<e for e in edges)
        if any((mask&s).bit_count()%2 for s in seams):
            continue
        deg = [sum(v in lattice.link_ends(e) for e in edges) for v in range(lattice.AREA)]
        if any(d%2 for d in deg):
            continue
        for link in range(lattice.LINKS):
            if link in edges:
                continue
            start,end = lattice.link_ends(link)
            if deg[start]!=2 or deg[end]!=2:
                continue

            def follow(p,e):
                current = p
                previous = None
                path = []
                while True:
                    a,b = lattice.link_ends(e)
                    path.append((e,1 if a==current else -1))
                    current = b if a==current else a
                    if current in (start,end):
                        return tuple(path),current
                    previous = e
                    e = next(e for e in edges if e!=previous and current in lattice.link_ends(e))

            left,right = [follow(start,e) for e in edges if start in lattice.link_ends(e)]
            if left[1]==end:
                assert right[1]==end
                a,b = left[0],right[0]
                forward,back = ((link,1),),((link,-1),)
                product = ((1,a+back),(1,forward+inverse(b)))
                outer = ((1,a+inverse(b)),)
                expr = ((2*inv_sqrt3,product),(-inv_sqrt3,outer))
            else:
                assert right[1]==start
                inner = next(e for e in edges if end in lattice.link_ends(e))
                cycle,finish = follow(end,inner)
                assert finish==end
                a = left[0]
                product = ((1,a),(1,cycle))
                joined = ((1,a+((link,1),)+cycle+((link,-1),)),)
                expr = ((2*inv_sqrt3,joined),(-inv_sqrt3,product))
            states6.append(expr)
    assert len(states6)==24
    return tuple(states6)

"""Subtract a certified mixed-eigenvalue sum from projected purity."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from fractions import Fraction
from pathlib import Path
from itertools import combinations
from multiprocessing import get_context
import runpy

import numpy as np
from cff2 import I, eta, ratio, sandwich, trace
from shell4 import ShellRectangle, geometry, shell_states

rectangles6 = runpy.run_path(str(Path(__file__).with_name("temple-cff3.py")))["rectangles6"]


def even_graphs(lengths, energy):
    """One normalized product of simple characters per neutral parity graph."""
    lat = geometry(lengths)
    endpoints = [lat.link_ends(e) for e in range(lat.LINKS)]
    parity = [(1<<a)^(1<<b) for a,b in endpoints]
    charge = [1<<(e%2) if lat.xy(e//2)[e%2] == lengths[e%2]-1 else 0
              for e in range(lat.LINKS)]
    for edges in combinations(range(lat.LINKS),energy):
        odd = winding = 0
        for e in edges:
            odd ^= parity[e]
            winding ^= charge[e]
        if odd or winding:
            continue
        remaining = set(edges)
        loops = []
        while remaining:
            start = endpoints[min(remaining)][0]
            current = start
            seen = {start:0}
            path = []
            unused = remaining.copy()
            while True:
                e = min(e for e in unused if current in endpoints[e])
                a,b = endpoints[e]
                path.append((e,1 if a == current else -1))
                unused.remove(e)
                current = b if a == current else a
                if current in seen:
                    cycle = tuple(path[seen[current]:])
                    remaining.difference_update(e for e,_ in cycle)
                    loops.append((1,cycle))
                    break
                seen[current] = len(path)
        yield ((I(1),tuple(loops)),)


def translation_tables(lengths):
    lat = geometry(lengths)
    dual = [[] for _ in range(lat.AREA)]
    for edge in range(lat.LINKS):
        a,b = (lat.left_face(edge,sign) for sign in (1,-1))
        dual[a].append((b,edge))
        dual[b].append((a,edge))
    paths = {0:0}
    queue = [0]
    for face in queue:
        for neighbor,edge in dual[face]:
            if neighbor not in paths:
                paths[neighbor] = paths[face]^(1<<edge)
                queue.append(neighbor)
    for dx in range(lengths[0]):
        for dy in range(lengths[1]):
            permutation = []
            for edge in range(lat.LINKS):
                x,y = lat.xy(edge//2)
                permutation.append(2*lat.vid(x+dx,y+dy)+edge%2)
            yield permutation, paths[lat.vid(dx,dy)]


class TranslationRectangle(ShellRectangle):
    """Reuse translation-equivalent integrals with a magnetic seam move."""
    def __init__(self,lengths,beta,magnetic):
        super().__init__(lengths,beta,magnetic)
        self.translations = tuple(translation_tables(lengths))

    @cache
    def canonical(self,strands):
        def canonical_cycle(cycle):
            reverse = tuple((edge,-sign) for edge,sign in reversed(cycle))
            return min(path[i:]+path[:i] for path in (cycle,reverse)
                       for i in range(len(path)))

        def moved(permutation,seam):
            loops = []
            parity = 0
            for spin,cycle in strands:
                translated = tuple((permutation[edge],sign) for edge,sign in cycle)
                if self.magnetic and spin%2:
                    parity ^= sum((seam>>edge)&1 for edge,_ in translated)%2
                loops.append((spin,canonical_cycle(translated)))
            return tuple(sorted(loops)),parity

        return min(moved(perm,seam) for perm,seam in self.translations)

    def evaluate(self,strands):
        key,parity = self.canonical(strands)
        return (-1)**parity*super().evaluate(key)


def evaluate_key(key):
    return ShellRectangle.evaluate(SPATIAL, key)


def parallel_matrix(spatial, basis, jobs):
    global SPATIAL
    SPATIAL = spatial
    matrix = np.empty((len(basis),len(basis)),dtype=object)
    pending = {}
    keys = set()
    for i, row in enumerate(basis):
        for j, col in enumerate(basis[:i+1]):
            if isinstance(row[0],str) and isinstance(col[0],str):
                matrix[i,j] = matrix[j,i] = spatial.pair(row,col)
                continue
            terms = []
            for a, u in spatial.terms(row):
                for b, v in spatial.terms(col):
                    key, parity = spatial.canonical(tuple(sorted(u+v)))
                    terms.append((a*b*(-1)**parity,key))
                    keys.add(key)
            pending[i,j] = terms
    ordered = sorted(keys, key=lambda terms: (
        -len({edge for _, loop in terms for edge, _ in loop}), terms))
    results = {}
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context("fork")) as pool:
        for index, (key, value) in enumerate(zip(ordered,pool.map(evaluate_key,ordered)),1):
            results[key] = value
            if index % 100 == 0:
                print('magnetic integrals',spatial.magnetic,index,'/',len(ordered),flush=True)
    for (i,j), terms in pending.items():
        matrix[i,j] = matrix[j,i] = sum(a*results[key] for a,key in terms)
    return matrix


def mixed_pairs(beta, magnetic, extra=True, energy=0, symmetries=False, jobs=1):
    lengths = (2,4)
    spatial = (TranslationRectangle if symmetries else ShellRectangle)(lengths,beta,magnetic)
    basis = [s for s in shell_states(lengths,2) if s[-1] == 0]
    roots = [(ratio(s[3],beta)**s[4]).sqrt() for s in basis]
    if energy:
        for e in range(6,energy+1,2):
            graphs = list(even_graphs(lengths,e))
            print("parity graphs",e,len(graphs),flush=True)
            basis += [(terms,0,index,0,0,0) for index,terms in enumerate(graphs)]
            roots += [ratio(1,beta)**(e//2)]*len(graphs)
    elif extra:
        loops = list(rectangles6(lengths))
        basis += [(terms,0,index,0,0,0) for index,terms in enumerate(loops)]
        roots += [ratio(1,beta)**3]*len(loops)
    matrix = parallel_matrix(spatial,basis,jobs) if jobs > 1 else spatial.matrix(basis)
    h = sandwich(matrix,np.array(roots,dtype=object))
    h2 = h@h
    # (Tr H²)² - Tr H⁴ = 2 sum_{i<j} lambda_i(H)^2 lambda_j(H)^2.
    # Min-max and exact-versus-truncated comparison bound the same sum for T.
    difference = trace(h2)**2-trace(h2@h2)
    minors = 2*sum(h2[i,i]*h2[j,j]-h2[i,j]*h2[j,i]
                   for i in range(len(h2)) for j in range(i))
    assert max(difference.lo,minors.lo) <= min(difference.hi,minors.hi)
    correction = (max(difference.lower(),minors.lower(),key=lambda x:x.lo)
                  /(1+eta(beta))**32).lower()
    return correction


def check_parallel_matrix(beta, jobs):
    lengths = (2,4)
    graphs = list(even_graphs(lengths,10))
    simple = [row for row in shell_states(lengths,2) if row[-1] == 0][:2]
    basis = simple + [(terms,0,i,0,0,0) for i,terms in enumerate(graphs[:2])]
    for magnetic in (0,1):
        spatial = TranslationRectangle(lengths,beta,magnetic)
        parallel = parallel_matrix(spatial,basis,jobs)
        serial = spatial.matrix(basis)
        for actual, expected in zip(parallel.flat,serial.flat):
            assert max(actual.lo,expected.lo) <= min(actual.hi,expected.hi)
        print('serial/parallel matrix overlap',magnetic,'entries',parallel.size,flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--beta",type=Fraction,default=Fraction(7,4))
    parser.add_argument("--no-rectangles",action="store_true")
    parser.add_argument("--energy",type=int,choices=(6,8,10),default=0)
    parser.add_argument("--strand-tiny",type=float,default=1e-12,
                        help="heuristic cutoff; omitted terms are enclosed")
    parser.add_argument("--translations",action="store_true")
    parser.add_argument("--jobs",type=int,default=1)
    parser.add_argument("--check-matrix",action="store_true")
    args = parser.parse_args()
    assert 1 <= args.jobs <= 14 and (args.jobs == 1 or args.translations)
    geometry((2,4)).TINY = args.strand_tiny
    if args.check_matrix:
        check_parallel_matrix(args.beta,args.jobs)
        raise SystemExit(0)
    for m in (0,1):
        interval = mixed_pairs(args.beta,m,not args.no_rectangles,args.energy,args.translations,args.jobs)
        print(f"mixed {args.beta} {m} {interval.fmt(15)[0]}",flush=True)

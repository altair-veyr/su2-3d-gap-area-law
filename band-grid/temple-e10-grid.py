"""Complete E=10 residual projection for a trial vector in the CFF3 space."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import prod
from pathlib import Path
import resource
import runpy

import numpy as np
from cff2 import I, Interval, S, c0, eta, ratio, sandwich
from shell4 import ShellRectangle, shell_states, vacuum_shell6

module = runpy.run_path(str(Path(__file__).resolve().parents[1]/'certify-ff'/'basis-e10.py'))
LAT, INCIDENT, basis = (module[k] for k in ('LAT', 'INCIDENT', 'basis'))
configurations = module['configurations']
HERE = Path(__file__).resolve().parent
ZERO = I(0)
FACES = tuple(LAT.face_cycle(p) for p in range(LAT.AREA))
ADJACENT = tuple(tuple(p for p, face in enumerate(FACES) if any(e == link for e, _ in face))
                 for link in range(LAT.LINKS))


def already_in_trial(row):
    energy, spins, _ = row
    if energy < 8:
        return True
    return any(spins == tuple(2 if e in face_edges else 0 for e in range(LAT.LINKS))
               for face_edges in (set(e for e, _ in face) for face in FACES))


def kernel(state, loops):
    """Haar integral of a normalized spin-network function times characters."""
    _, spins, channels = state
    tensors = []
    legs = defaultdict(list)
    next_index = 0

    def labels(n):
        nonlocal next_index
        result = list(range(next_index, next_index+n))
        next_index += n
        return result

    ends = {}
    for e, spin in enumerate(spins):
        if spin:
            a, b, dual = labels(3)
            legs[e].append((spin, a, b))
            ends[e, 1], ends[e, -1] = a, dual
            c, _ = LAT.conj_matrix(spin)
            tensors.append((c, np.zeros_like(c), [b, dual]))
    for edges, channel in zip(INCIDENT, channels):
        active = [(e, sign) for e, sign in edges if spins[e]]
        if active:
            inv = LAT.invariants(tuple(spins[e] for e, _ in active))[..., channel]
            tensors.append((inv, LAT.inv_rad(inv, len(active)), [ends[x] for x in active]))
    for spin, cycle in loops:
        indices = labels(len(cycle))
        for i, (e, sign) in enumerate(cycle):
            a, b = indices[i], indices[(i+1)%len(cycle)]
            if sign < 0:
                row, col = labels(2)
                c, ci = LAT.conj_matrix(spin)
                tensors.append((ci, np.zeros_like(ci), [col, a]))
                tensors.append((c, np.zeros_like(c), [b, row]))
                a, b = row, col
            legs[e].append((spin, a, b))
    for link in legs.values():
        inv = LAT.invariants(tuple(spin for spin, _, _ in link))
        if not inv.shape[-1]:
            return ZERO
        k, = labels(1)
        rad = LAT.inv_rad(inv, len(link))
        tensors.extend((inv, rad, [item[side] for item in link]+[k]) for side in (1, 2))
    if not tensors:
        return I(1)
    mid, rad = LAT.contract(tensors)
    m, r = Fraction(mid), Fraction(rad)
    return Interval(I(m-r).lo, I(m+r).hi)


def multiply_magnetic(state, loops, coeff, omitted):
    _, spins, _ = state
    active = [[spin] if spin else [] for spin in spins]
    for spin, cycle in loops:
        for e, _ in cycle:
            active[e].append(spin)
    # Allowed combinations of adjacent face labels on each link.
    allowed = []
    for edge in active:
        total, largest = sum(edge), max(edge, default=0)
        allowed.append(tuple(tuple(b for b in range(len(coeff))
                                   if (total+a+b)%2 == 0
                                   and 2*max(largest,a,b) <= total+a+b)
                             for a in range(len(coeff))))
    last = [[(e,a) for e,(a,b) in enumerate(ADJACENT) if b == p] for p in range(4)]
    result = [ZERO]*len(coeff[0])
    faces = [0]*4

    def visit(p):
        if p == 4:
            face_loops = tuple((n, FACES[i]) for i,n in enumerate(faces) if n)
            integral = kernel(state, loops+face_loops)
            if integral.lo or integral.hi:
                for j in range(len(result)):
                    w = prod(coeff[n][j] for n in faces)
                    if j%2 and faces[0]%2:
                        w = -w
                    result[j] += w*integral
            return
        candidates = set(range(len(coeff)))
        for e,a in last[p]:
            candidates.intersection_update(allowed[e][faces[a]])
        for n in sorted(candidates):
            faces[p] = n
            visit(p+1)

    visit(0)
    # The normalized network has L1 norm at most one by Cauchy–Schwarz
    # on Haar probability measure. Only the characters need pointwise caps.
    dim = prod(n+1 for n,_ in loops)
    normal = I(prod(n+1 for n in spins)).sqrt()
    return tuple(normal*x + Interval(-r.hi*dim, r.hi*dim) for x,r in zip(result,omitted))


def projection(state):
    sums = [ZERO]*len(TRIAL)
    for loops, amplitudes in TERMS:
        entries = multiply_magnetic(state, loops, COEFF, OMITTED)
        for k, (entry, amp) in enumerate(zip(entries, amplitudes)):
            sums[k] += entry*amp
    return tuple(Interval(max(0,(x**2).lo),(x**2).hi) for x in sums)


def prepare(beta, magnetic, traces, translate):
    rectangle = ShellRectangle
    if translate:
        rectangle = runpy.run_path(str(HERE.parent/'certify-ff'/'purity-cff3.py'))['TranslationRectangle']
    space = rectangle((2,2), beta, magnetic)
    second = rectangle((2,2), 2*beta, magnetic)
    states = [s for s in shell_states((2,2),2) if s[-1] == 0]
    weights = [ratio(s[3],beta)**s[4] for s in states]
    r = ratio(1,beta)
    assert r.lo >= I(beta/6).hi
    states += [(terms,0,i,0,0,0) for i,terms in enumerate(vacuum_shell6())]
    weights += [r**4*ratio(2,beta)]*len(vacuum_shell6())
    roots = np.array([w.sqrt() for w in weights], dtype=object)
    w = space.matrix(states)
    h = sandwich(w,roots)
    numeric = np.array([[x.lo/S for x in row] for row in h])
    vector = np.linalg.eigh((numeric+numeric.T)/2)[1][:,-1]
    scale = 10**12
    v = np.array([I(Fraction(round(x*scale),scale)) for x in vector],dtype=object)
    u = roots*v
    hv = h@v
    norm = v@v
    mu = (v@hv)/norm
    eps = eta(beta)
    mag = (c0(2*beta)/c0(beta)**2*(1+eps)**2/(1-eta(2*beta)))**4
    z = mag*(u@second.matrix(states)@u)-(w@u)@(w@u)
    residual = traces[(2,2),magnetic,2][0].upper()*(1+eps)**8-mu.lower()**2
    gap = (mu-residual.sqrt().upper()).lower()
    assert gap.lo > 0
    terms = defaultdict(lambda: ZERO)
    for state, amp in zip(states,u):
        for coeff, loops in space.terms(state):
            terms[tuple(sorted(loops))] += amp*coeff
    inside = sum((x-mu*y)**2 for x,y in zip(hv,v))
    print('prepared',beta,magnetic,'rayleigh',mu.fmt(12),'W leakage cap',
          z.fmt(12)[1],flush=True)
    return dict(terms), (norm,mu,eps,z,residual,gap,inside,r)


def cap(record, correction, tail):
    norm,mu,eps,z,residual,gap,inside,_ = record
    variance = (inside+correction+tail*z)/norm
    top = (mu+variance.upper()/gap).upper()
    return variance, ((top**4+residual.upper()**2)/(1-eps)**16).upper()


def memory_limit():
    # Bound total virtual memory of 14 workers by 21 GiB.
    cap = 1536 * 1024**2
    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))


def prepare_task(task):
    return prepare(*task)


def main():
    parser = ArgumentParser()
    parser.add_argument('--beta', nargs='+', default=['1.75'])
    parser.add_argument('--jobs', type=int, default=14)
    parser.add_argument('--face-cutoff', type=int, default=8)
    parser.add_argument('--baseline-only', action='store_true')
    parser.add_argument('--translate-trial', action='store_true')
    parser.add_argument('--cfb-traces', action='store_true')
    parser.add_argument('--refine-e12', action='store_true',
                        help='also enumerate the first excluded electric shell')
    args = parser.parse_args()
    from assemble import combine
    from certify import N
    assert 0 <= args.face_cutoff <= N
    assert 1 <= args.jobs <= 27
    if not args.cfb_traces:
        parser.error("use --cfb-traces for the grid inputs")
    trace_files = [HERE/'runs'/point/f'{tag}.log'
                   for point in args.beta for tag in ('refined','columns','q11','q12')]
    for path in trace_files:
        if not path.with_suffix('.log.ok').is_file():
            raise FileNotFoundError(f'Incomplete trace input {path}')
    traces = combine(trace_files)
    args.beta = list(map(Fraction, args.beta))
    global TRIAL, TERMS, COEFF, OMITTED
    tasks = [(beta,m,traces[beta],args.translate_trial) for beta in args.beta for m in (0,1)]
    with ProcessPoolExecutor(max_workers=min(len(tasks),args.jobs),
                             initializer=memory_limit) as pool:
        trial = list(pool.map(prepare_task,tasks))
    TRIAL = [record for _,record in trial]
    keys = sorted(set().union(*(terms.keys() for terms,_ in trial)))
    TERMS = [(key,tuple(terms.get(key,ZERO) for terms,_ in trial)) for key in keys]
    complete = list(basis(10))
    counts = {e:sum(row[0]==e for row in complete) for e in range(0,11,2)}
    assert sum(already_in_trial(row) for row in complete) == 39
    print('neutral by energy',counts,'trial terms',len(TERMS),flush=True)
    for k,record in enumerate(TRIAL):
        print('baseline',args.beta[k//2],k%2,cap(record,ZERO,record[-1]**8)[1].fmt(12)[1],flush=True)
    if args.baseline_only:
        return
    COEFF = [tuple((a+1)*ratio(a,beta) for beta in args.beta for _ in (0,1))
             for a in range(args.face_cutoff+1)]
    OMITTED = []
    for beta in args.beta:
        # A plaquette of spin a contributes coefficient (a+1)r_a
        # and a character of supremum norm a+1.
        weights_abs = [(a+1)**2*ratio(a,beta) for a in range(N+1)]
        full = sum(weights_abs,ZERO)
        rest = sum(weights_abs[args.face_cutoff+1:],ZERO)
        OMITTED += [(4*rest*full**3).upper()]*2
    rows = [row for row in complete if not already_in_trial(row)]
    shells10 = [spins for energy, charge, spins, _ in configurations(10)
                if energy == 10 and charge == 0]
    assert len(shells10) == 208
    labels = ('e8-r10', 'e8-refined', 'e10-r12')
    shells12 = []
    if args.refine_e12:
        labels += ('e10-refined',)
        shells12 = [spins for energy, charge, spins, _ in configurations(12)
                    if energy == 12 and charge == 0]
        print('neutral E12 configurations', len(shells12), flush=True)
    tails = []
    for beta in args.beta:
        r = ratio(1,beta)
        exact10 = max((prod(ratio(a,beta) for a in spins if a).upper()
                       for spins in shells10),key=lambda iv:iv.hi)
        refined = max(exact10, (r**12).upper(), key=lambda iv:iv.hi)
        assert refined.hi <= (r**10).lo
        tail = (r**10, refined, r**12)
        if args.refine_e12:
            exact12 = max((prod(ratio(a,beta) for a in spins if a).upper()
                           for spins in shells12), key=lambda x:x.hi)
            refined12 = max(exact12, (r**14).upper(), key=lambda x:x.hi)
            assert refined12.hi <= (r**12).lo
            tail += (refined12,)
        tails.append(tail)
        print('electric tails', beta, [tail.fmt(14)[1] for tail in tails[-1]], flush=True)

    correction = [[ZERO]*len(labels) for _ in TRIAL]
    weights = [tuple(prod(ratio(a,beta) for a in row[1] if a) for beta in args.beta)
               for row in rows]

    def report(indices):
        for k, record in enumerate(TRIAL):
            for j in indices:
                variance, upper = cap(record, correction[k][j], tails[k//2][j])
                print('beta', args.beta[k//2], 'magnetic', k%2, labels[j],
                      'variance upper', variance.fmt(12)[1],
                      'upper fourth', upper.fmt(12)[1], flush=True)

    e8_count = sum(row[0] <= 8 for row in rows)
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=memory_limit) as pool:
        for i, (sq,w) in enumerate(zip(pool.map(projection, rows, chunksize=1), weights), 1):
            for k, value in enumerate(sq):
                for j in range(0 if i <= e8_count else 2, len(labels)):
                    correction[k][j] += value*(w[k//2]-tails[k//2][j])
            if i == e8_count:
                report((0,1))
            if i%20 == 0:
                print('projected', i, '/', len(rows), flush=True)
    report(range(2,len(labels)))


if __name__ == '__main__':
    main()

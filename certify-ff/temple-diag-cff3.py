"""Diagnostic copy of temple-cff3.py: prints variance components (in-basis vs E>=8 tail)."""
from argparse import ArgumentParser
from fractions import Fraction

from itertools import combinations

import numpy as np
from cff2 import I, Interval, S, c0, eta, ratio, sandwich
from shell4 import ShellRectangle, geometry, shell_states, vacuum_shell6


def rectangles6(lengths):
    lattice = geometry(lengths)
    faces = [dict(lattice.face_cycle(p)) for p in range(lattice.AREA)]
    seen = set()
    for a,b in combinations(faces,2):
        shared = a.keys() & b.keys()
        if len(shared) != 1:
            continue
        union = a.keys() ^ b.keys()
        mask = sum(1<<e for e in union)
        if mask in seen:
            continue
        seen.add(mask)
        cycle = tuple(lattice.cycle_from_mask(mask))
        assert len(cycle) == 6 and {e for e,_ in cycle} == union
        yield ((I(1), ((1,cycle),)),)


def upper_fourth(beta, magnetic, second_cap, lengths=(2,2), add_rectangles=True):
    area = lengths[0]*lengths[1]
    eps = eta(beta)
    space = ShellRectangle(lengths, beta, magnetic)
    second = ShellRectangle(lengths, 2*beta, magnetic)
    basis = [s for s in shell_states(lengths, 2) if s[-1] == 0]
    weights = [ratio(s[3], beta)**s[4] for s in basis]
    r = ratio(1,beta)
    if lengths == (2,2):
        extra = vacuum_shell6()
        omitted = 8
        extra_weight = r**4*ratio(2,beta)
    else:
        extra = list(rectangles6(lengths)) if add_rectangles else []
        omitted = 6
        extra_weight = r**6
    basis += [(terms, 0, index, 0, 0, 0) for index, terms in enumerate(extra)]
    weights += [extra_weight]*len(extra)
    roots = np.array([w.sqrt() for w in weights], dtype=object)
    W = space.matrix(basis)
    H = sandwich(W, roots)
    numeric = np.array([[v.lo/S for v in row] for row in H])
    vector = np.linalg.eigh((numeric+numeric.T)/2)[1][:,-1]
    scale = 10**12
    v = np.array([I(Fraction(round(x*scale),scale)) for x in vector], dtype=object)
    norm = v@v
    hv = H@v
    mu = (v@hv)/norm
    # The remaining electric eigenvalues are bounded by r_1 to the omitted energy.
    mag_scale = (c0(2*beta)/c0(beta)**2*(1+eps)**2/(1-eta(2*beta)))**area
    u = roots*v
    variance = (sum((component-mu*coefficient)**2
                    for component,coefficient in zip(hv,v))
                +r**omitted*(mag_scale*(u@second.matrix(basis)@u)
                                   -(W@u)@(W@u)))/norm
    # second_cap bounds the exact trace; the operator quadratic form comparison
    # bounds the truncated trace by multiplying each eigenvalue by (1+eps)^area.
    total = (second_cap*(1+eps)**(2*area)).upper()
    residual = (total-mu.lower()**2).upper()
    other = residual.sqrt().upper()
    gap = (mu-other).lower()
    assert gap.lo > 0
    print("DBG mu",mu.fmt(8),"var inbasis",(sum((c-mu*k)**2 for c,k in zip(hv,v))/norm).fmt(6),"tail",(r**omitted*(mag_scale*(u@second.matrix(basis)@u)-(W@u)@(W@u))/norm).fmt(6),"r",r.fmt(6),"eps",eps.fmt(6),"magscale",mag_scale.fmt(6),"total",total.fmt(8),"gap",gap.fmt(6))
    top = (mu+variance.upper()/gap).upper()
    result = ((top**4+residual**2)/(1-eps)**(4*area)).upper()
    print('section', lengths, 'magnetic', magnetic, 'dimension', len(basis), 'rayleigh', mu.fmt(12),
          'variance upper', variance.fmt(12)[1], 'upper fourth', result.fmt(12)[1],
          flush=True)
    return result


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--beta', default='1.75', type=Fraction)
    parser.add_argument('--rectangular', action='store_true')
    parser.add_argument('--no-rectangles', action='store_true')
    args = parser.parse_args()
    from assemble import combine
    from pathlib import Path
    traces = combine([Path(f'cff2-{label}.log') for label in ('refined','columns','q11')])[args.beta]
    for m in (0,1):
        if args.rectangular:
            a,b = (traces[(2,2),bg,4] for bg in (0,1))
            cap = ((a[0]+b[0]+(-1)**m*(a[2]+b[2]))/2).upper()
            upper_fourth(args.beta, m, cap, (2,4), not args.no_rectangles)
        else:
            upper_fourth(args.beta, m, traces[(2,2),m,2][0].upper())

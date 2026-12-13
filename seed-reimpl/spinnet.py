"""Enumeration of the orthonormal spin-network basis on an L1 x L2 torus.

A basis state is (labels, xs): doubled spins n_l >= 0 on the 2*L1*L2 links and, at every
vertex, the doubled intermediate spin x of the coupling ((n_E n_N) x, (n_W n_S) x; 0).
Completeness (Peter-Weyl + gauge projection): these states span the gauge-invariant
L^2 space; distinct (labels, xs) are orthonormal (checked numerically in tests).
The electric energy is E = sum_l n_l and the electric eigenvalue is prod_l r_{n_l}.
"""
from su2exact import adm


def vertex_options(nE, nN, nW, nS):
    lo = max(abs(nE - nN), abs(nW - nS))
    hi = min(nE + nN, nW + nS)
    return [x for x in range(lo, hi + 1) if adm(nE, nN, x) and adm(nW, nS, x)]


def enumerate_labels(T, Emax, Emin=0):
    """All admissible link labelings with Emin <= E <= Emax (E even automatically)."""
    order = []
    for v in range(T.V):
        E, N, W, S = T.legs[v]
        order += [E, N]
    # vertex completion: after assigning position i, which vertices become complete
    assigned_at = {l: i for i, l in enumerate(order)}
    complete = [[] for _ in order]
    for v in range(T.V):
        last = max(assigned_at[l] for l in T.legs[v])
        complete[last].append(v)
    labels = [0] * T.E
    out = []

    def rec(i, budget):
        if i == len(order):
            if T.E and sum(labels) >= Emin:
                out.append(tuple(labels))
            return
        l = order[i]
        for n in range(0, budget + 1):
            labels[l] = n
            ok = True
            for v in complete[i]:
                if not vertex_options(*(labels[q] for q in T.legs[v])):
                    ok = False
                    break
            if ok:
                rec(i + 1, budget - n)
        labels[l] = 0

    rec(0, Emax)
    return out


def enumerate_states(T, Emax, sector=None, Emin=0):
    import itertools
    states = []
    for labels in enumerate_labels(T, Emax, Emin):
        if sector is not None and T.sector(labels) != sector:
            continue
        opts = [vertex_options(*(labels[l] for l in T.legs[v])) for v in range(T.V)]
        for xs in itertools.product(*opts):
            states.append((labels, tuple(xs)))
    return states


def canonical(T, state):
    labels, xs = state
    best = None
    for dx in range(T.L1):
        for dy in range(T.L2):
            c = T.translate(labels, xs, dx, dy)
            if best is None or c < best:
                best = c
    return best

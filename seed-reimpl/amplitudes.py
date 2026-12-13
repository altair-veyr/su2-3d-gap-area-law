"""Exact-structure evaluation of 2D lattice integrals with spin-network insertions.

single(psi, F):  E_F[psi] = int psi(U) prod_p F_p(U_p) dU  on the L1 x L2 torus, where every
plaquette function is a finite character sum F_p = sum_{k<=K} f_k chi_k (the plaquette in
`twist_face` uses f_k (-1)^k).  The result is returned as the pair (even, odd) of the
contributions with k(twist_face) even / odd, so that untwisted = even+odd, twisted = even-odd.

Formula (derived in README, validated against finite-group Haar integration in tests):
  int psi prod_p chi_{k_p}(U_p) dU = sigma(psi) prod_l sqrt(n_l+1)
        * prod_v sqrt(x_v+1) {nE nN x; kNW kSE kNE} {nW nS x; kSE kNW kSW},
  sigma(psi) = prod_v (-1)^{(nE+nN-x_v)/2}, all labels doubled, 6j in Wigner normalization.
Faces separated only by links with n_l = 0 must carry equal k (region structure).

product(s, t):  psi_s psi_t = sum_{J,x} kappa * psi_{J,x}  (pointwise product of two normalized
spin networks), kappa = prod_l sqrt((a+1)(b+1)/(J+1)) prod_v c1*cA*cB with 9j symbols.
"""
import numpy as np
import itertools
from fractions import Fraction
from functools import lru_cache
from su2exact import sixj, ninej, sd_interval, sd_mul, adm
from ivl import I, vmul, vsum
from spinnet import vertex_options


_tables = {}


def sixj_table(n1, n2, x, K):
    """lo/hi arrays T[a,b,c] = {n1 n2 x; a b c}, a,b,c <= K."""
    key = (n1, n2, x, K)
    if key in _tables:
        return _tables[key]
    lo = np.zeros((K + 1, K + 1, K + 1))
    hi = np.zeros((K + 1, K + 1, K + 1))
    if adm(n1, n2, x):
        for c in range(K + 1):
            for b in range(K + 1):
                if not adm(n1, b, c):
                    continue
                for a in range(K + 1):
                    if adm(a, n2, c) and adm(a, b, x):
                        l, h = sd_interval(sixj(n1, n2, x, a, b, c))
                        lo[a, b, c], hi[a, b, c] = l, h
    _tables[key] = (lo, hi)
    return lo, hi


def prefactor(T, psi):
    labels, xs = psi
    sign = 1
    D = Fraction(1)
    for v in range(T.V):
        nE, nN, nW, nS = (labels[l] for l in T.legs[v])
        x = xs[v]
        sign *= (-1) ** ((nE + nN - x) // 2)
        D *= x + 1
    for n in labels:
        D *= n + 1
    return I(*sd_interval((Fraction(sign), D)))


def regions(T, labels):
    parent = list(range(T.F))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for l in range(T.E):
        if labels[l] == 0:
            p, q = T.link_faces[l]
            a, b = find(p), find(q)
            if a != b:
                parent[a] = b
    roots = sorted(set(find(f) for f in range(T.F)))
    idx = {r: i for i, r in enumerate(roots)}
    reg = [idx[find(f)] for f in range(T.F)]
    sizes = [reg.count(i) for i in range(len(roots))]
    return reg, sizes


class Multiplier:
    """Plaquette function sum_{k<=K} f_k chi_k with interval coefficients (lo, hi floats)."""

    def __init__(self, coeffs, name=''):
        self.K = len(coeffs) - 1
        self.lo = np.array([c.lo for c in coeffs])
        self.hi = np.array([c.hi for c in coeffs])
        self.name = name


def single(T, psi, F, twist_face=0):
    labels, xs = psi
    K = F.K
    reg, sizes = regions(T, labels)
    r = len(sizes)
    grid = np.indices((K + 1,) * r).reshape(r, -1)
    mask = np.ones(grid.shape[1], dtype=bool)
    for l in range(T.E):
        n = labels[l]
        if n:
            p, q = T.link_faces[l]
            a, b = grid[reg[p]], grid[reg[q]]
            mask &= (np.abs(a - b) <= n) & (n <= a + b) & ((a + b + n) % 2 == 0)
    grid = grid[:, mask]
    if grid.shape[1] == 0:
        return I(0.0), I(0.0)
    lo = np.ones(grid.shape[1])
    hi = np.ones(grid.shape[1])
    for v in range(T.V):
        nE, nN, nW, nS = (labels[l] for l in T.legs[v])
        x = xs[v]
        kNE, kNW, kSW, kSE = (grid[reg[f]] for f in T.corners[v])
        t1lo, t1hi = sixj_table(nE, nN, x, K)
        t2lo, t2hi = sixj_table(nW, nS, x, K)
        lo, hi = vmul(lo, hi, t1lo[kNW, kSE, kNE], t1hi[kNW, kSE, kNE])
        lo, hi = vmul(lo, hi, t2lo[kSE, kNW, kSW], t2hi[kSE, kNW, kSW])
    for R in range(r):
        flo, fhi = F.lo[grid[R]], F.hi[grid[R]]
        for _ in range(sizes[R]):
            lo, hi = vmul(lo, hi, flo, fhi)
    par = grid[reg[twist_face]] % 2
    pre = prefactor(T, psi)
    ev = vsum(lo[par == 0], hi[par == 0]) * pre
    od = vsum(lo[par == 1], hi[par == 1]) * pre
    return ev, od


@lru_cache(maxsize=None)
def kappa_vertex(a, b, J, x):
    """Local 9j coefficient (exact (S,D)) for the product decomposition at one vertex.
    a=(aE,aN,aW,aS,y), b=(bE,bN,bW,bS,z), J=(JE,JN,JW,JS), x."""
    aE, aN, aW, aS, y = a
    bE, bN, bW, bS, z = b
    JE, JN, JW, JS = J
    c1 = sd_mul((Fraction(x + 1), Fraction(1)), ninej(y, y, 0, z, z, 0, x, x, 0))
    cA = sd_mul((Fraction(1), Fraction((y + 1) * (z + 1) * (JE + 1) * (JN + 1))),
                ninej(aE, aN, y, bE, bN, z, JE, JN, x))
    cB = sd_mul((Fraction(1), Fraction((y + 1) * (z + 1) * (JW + 1) * (JS + 1))),
                ninej(aW, aS, y, bW, bS, z, JW, JS, x))
    return sd_mul(c1, cA, cB)


def product(T, s, t):
    """Yield (J_labels, xs, kappa as exact (S,D))."""
    (la, xa), (lb, xb) = s, t
    Jopts = [list(range(abs(la[l] - lb[l]), la[l] + lb[l] + 1, 2)) for l in range(T.E)]
    for J in itertools.product(*Jopts):
        link = (Fraction(1), Fraction(1))
        for l in range(T.E):
            link = sd_mul(link, (Fraction(1), Fraction((la[l] + 1) * (lb[l] + 1), J[l] + 1)))
        per_vertex = []
        for v in range(T.V):
            legs = T.legs[v]
            Jv = tuple(J[l] for l in legs)
            av = tuple(la[l] for l in legs) + (xa[v],)
            bv = tuple(lb[l] for l in legs) + (xb[v],)
            opts = []
            for x in vertex_options(*Jv):
                kv = kappa_vertex(av, bv, Jv, x)
                if kv[0] != 0:
                    opts.append((x, kv))
            if not opts:
                break
            per_vertex.append(opts)
        else:
            for combo in itertools.product(*per_vertex):
                xs = tuple(c[0] for c in combo)
                val = sd_mul(link, *(c[1] for c in combo))
                yield tuple(J), xs, val

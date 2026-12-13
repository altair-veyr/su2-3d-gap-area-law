"""Reference (floating point, VALIDATION ONLY) evaluation of spin-network functions on a
torus and of Haar integrals through finite subgroups of SU(2) (exact designs):
the average over 2I equals the Haar integral for every matrix coefficient of D^n with
n <= 11 (doubled), over 2T for n <= 5.  With a spanning tree gauge-fixed to 1, a
gauge-invariant integrand whose per-link total doubled spin is <= 11 (resp. 5) is
integrated exactly (up to rounding).
"""
import numpy as np
import itertools
from ref import rep, eps, four_valent, char
import string


def psi_eval(T, labels, xs, U):
    """Normalized spin network: prod sqrt(n+1) * contraction. U: (batch, E, 2, 2)."""
    batch = U.shape[0]
    letters = iter(string.ascii_letters)
    a = {}   # link -> source index letter
    b = {}   # link -> target index letter
    ops, subs = [], []
    for l in range(T.E):
        a[l], b[l] = next(letters), next(letters)
        ops.append(rep(labels[l], U[:, l]))
        subs.append('Z' + a[l] + b[l])
    for v in range(T.V):
        E, N, W, S = T.legs[v]
        nE, nN, nW, nS = (labels[l] for l in (E, N, W, S))
        Phi = four_valent(nE, nN, nW, nS, xs[v])
        iota = np.einsum('ia,jb,abcd->ijcd', eps(nE), eps(nN), Phi)
        ops.append(iota)
        subs.append(a[E] + a[N] + b[W] + b[S])
    expr = ','.join(subs) + '->Z'
    val = np.einsum(expr, *ops, optimize='greedy')
    norm = np.prod([np.sqrt(n + 1) for n in labels])
    return val * norm


def plaq_hol(T, U, f):
    M = None
    for l, s in T.boundary[f]:
        X = U[:, l] if s > 0 else np.conj(np.swapaxes(U[:, l], -1, -2))
        M = X if M is None else M @ X
    return M


def haar_points(T, G, chunk=200000):
    """Yield batches U (batch, E, 2, 2) enumerating G^{free links}, tree links = 1."""
    free = [l for l in range(T.E) if l not in T.tree]
    nG = len(G)
    total = nG ** len(free)
    idx = np.arange(total)
    for start in range(0, total, chunk):
        ii = idx[start:start + chunk]
        U = np.zeros((len(ii), T.E, 2, 2), dtype=complex)
        U[:, :, 0, 0] = 1
        U[:, :, 1, 1] = 1
        rem = ii.copy()
        for l in free:
            U[:, l] = G[rem % nG]
            rem //= nG
        yield U, total


def integrate(T, G, func, chunk=200000):
    acc = 0.0
    tot = None
    for U, total in haar_points(T, G, chunk):
        acc += func(U).sum()
        tot = total
    return acc / tot

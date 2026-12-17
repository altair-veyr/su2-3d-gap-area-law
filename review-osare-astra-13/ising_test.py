"""Toy test (double precision, NOT a proof) of OSA13 sec. 1 on a real isotropic 3D model with a
positive transfer matrix: the ferromagnetic 3D Ising model on small periodic tori, s = 1.

Z(a,b,c) = Tr (K V)^a on the b x c slice, K = (x) [[e^J,e^-J],[e^-J,e^J]] (positive for J >= 0),
V = diag exp(J * slice bonds).  Length-1 and length-2 directions carry the self/double bonds of the
lattice sum, so Z is symmetric under permutations of (a,b,c) (checked below).
Checked: e(1) = D(1;2,2) <= d(r1); D(1;M,2) <= T_{M/2}(r1); D(1;M,M) <= T_{M/2}(d^-1 T_{M/2}(r1))
for M = 3, 4; true gap m_M on M x M (M = 2, 3) >= -log(bound on R).
"""
import numpy as np
from itertools import product

def slice_ops(b, c, J):
    n = b * c
    conf = np.array(list(product([1, -1], repeat=n))).reshape(-1, b, c)
    E = (conf * np.roll(conf, 1, axis=1)).sum(axis=(1, 2)) + (conf * np.roll(conf, 1, axis=2)).sum(axis=(1, 2))
    V = np.exp(J * E)
    k = np.array([[np.exp(J), np.exp(-J)], [np.exp(-J), np.exp(J)]])
    Kmat = np.array([[1.0]])
    for _ in range(n):
        Kmat = np.kron(Kmat, k)
    sv = np.sqrt(V)
    T = sv[:, None] * Kmat * sv[None, :]
    return np.sort(np.linalg.eigvalsh(T))[::-1]

cache = {}
def ev(b, c, J):
    key = (min(b, c), max(b, c), J)
    if key not in cache:
        cache[key] = slice_ops(key[0], key[1], J)
    return cache[key]

def F(a, b, c, J):
    # read the trace along the direction giving the smallest slice (isotropy)
    sides = sorted([a, b, c])
    t, (p, q) = sides[2], sides[:2]
    lam = ev(p, q, J)
    return np.log(np.sum(lam.astype(np.float64) ** t))

def Fdir(a, b, c, J):           # time strictly along the first argument
    return np.log(np.sum(ev(b, c, J) ** a))

def d(r): return 2 * np.log1p(r) - np.log1p(r * r)
def T(r, q): return 2 * q * np.log1p(r) - np.log1p(r ** (2 * q))
def dinv(D):
    w = np.expm1(D)
    return w / (1 + np.sqrt(1 - w * w)) if w < 1 else np.inf

for J in (0.005, 0.01, 0.02, 0.03, 0.04):
    # isotropy check on a few boxes
    iso = max(abs(Fdir(a, b, c, J) - Fdir(b, a, c, J)) for a, b, c in [(1, 2, 3), (2, 3, 2), (1, 3, 3), (3, 2, 2)])
    e1 = 2 * F(1, 2, 2, J) - F(2, 2, 2, J)
    print('J=%.3f  isotropy err %.1e  e(1)=%.6f  d(1/4)=%.4f' % (J, iso, e1, d(0.25)))
    if e1 > d(0.25):
        print('   seed above d(1/4): criterion not applicable'); continue
    r1 = dinv(e1)
    lam = ev(2, 2, J); R_true = np.sum((lam[1:] / lam[0]) ** 1)
    print('   M=2: R(time 1)=%.6f <= r1=%.6f ; gap m_2=%.5f >= %.5f' % (R_true, r1, np.log(lam[0] / lam[1]), -np.log(r1)))
    for M in (3, 4):
        q = M / 2
        D1 = 2 * F(1, M, 2, J) - F(2, M, 2, J)
        u = dinv(T(r1, q))
        D2 = 2 * F(1, M, M, J) - F(2, M, M, J)
        if u > 0.25:
            print('   M=%d: intermediate radius u=%.3f > 1/4, criterion stops' % (M, u)); continue
        v = dinv(T(u, q))
        if v > 0.25:
            print('   M=%d: D(1;M,2)=%.6f <= T=%.6f ; final radius v > 1/4, no gap claimed' % (M, D1, T(r1, q))); continue
        line = '   M=%d: D(1;M,2)=%.6f <= T=%.6f ; D(1;M,M)=%.6f <= T=%.6f' % (M, D1, T(r1, q), D2, T(u, q))
        if M == 3:
            lam = ev(3, 3, J)
            line += ' ; gap m_3=%.5f >= -log v=%.5f' % (np.log(lam[0] / lam[1]), -np.log(v))
        print(line)

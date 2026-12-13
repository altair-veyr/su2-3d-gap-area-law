"""Floating-point reference model of SU(2) spin networks (VALIDATION ONLY, not rigorous).

Doubled labels n = 2j; basis index i = 0..n  <->  m = j - i  (2m = n - 2i).
D^n(U) is built as the symmetric power of U in the Condon-Shortley basis
e_m = x^{j+m} y^{j-m} / sqrt((j+m)!(j-m)!).
"""
import numpy as np
from math import factorial, sqrt
from functools import lru_cache
import itertools


def rep(n, U):
    """D^n(U) for a batch U of shape (..., 2, 2); returns (..., n+1, n+1)."""
    U = np.asarray(U, dtype=complex)
    batch = U.shape[:-2]
    out = np.zeros(batch + (n + 1, n + 1), dtype=complex)
    a, c = U[..., 0, 0], U[..., 1, 0]   # image of x: a x + c y
    b, d = U[..., 0, 1], U[..., 1, 1]   # image of y: b x + d y
    # powers
    for col in range(n + 1):           # column <-> m = j - col: x^{n-col} y^{col}
        px = n - col
        py = col
        # (a x + c y)^px (b x + d y)^py ; coefficient of x^p y^{n-p}
        poly = np.zeros(batch + (n + 1,), dtype=complex)  # index p = power of x
        for k1 in range(px + 1):
            t1 = factorial(px) / (factorial(k1) * factorial(px - k1)) * a ** k1 * c ** (px - k1)
            for k2 in range(py + 1):
                t2 = factorial(py) / (factorial(k2) * factorial(py - k2)) * b ** k2 * d ** (py - k2)
                poly[..., k1 + k2] += t1 * t2
        for row in range(n + 1):       # row <-> x^{n-row} y^{row}
            p = n - row
            out[..., row, col] = poly[..., p] * sqrt(factorial(p) * factorial(n - p)) / sqrt(
                factorial(px) * factorial(py))
    return out


@lru_cache(maxsize=None)
def cg(n1, i1, n2, i2, N, I):
    """<j1 m1 j2 m2 | J M> with doubled labels and basis indices."""
    m1x2 = n1 - 2 * i1
    m2x2 = n2 - 2 * i2
    Mx2 = N - 2 * I
    if m1x2 + m2x2 != Mx2:
        return 0.0
    if (n1 + n2 + N) % 2 or not abs(n1 - n2) <= N <= n1 + n2:
        return 0.0
    j1, j2, J = n1 / 2, n2 / 2, N / 2
    m1, m2, M = m1x2 / 2, m2x2 / 2, Mx2 / 2
    f = lambda x: factorial(int(round(x)))
    pre = sqrt((2 * J + 1) * f(J + j1 - j2) * f(J - j1 + j2) * f(j1 + j2 - J) / f(j1 + j2 + J + 1))
    pre *= sqrt(f(J + M) * f(J - M) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2))
    s = 0.0
    for k in range(0, 200):
        args = [k, j1 + j2 - J - k, j1 - m1 - k, j2 + m2 - k, J - j2 + m1 + k, J - j1 - m2 + k]
        if any(x < -1e-9 for x in args):
            if j1 + j2 - J - k < 0 or j1 - m1 - k < 0 or j2 + m2 - k < 0:
                break
            continue
        den = 1
        for x in args:
            den *= f(x)
        s += (-1) ** k / den
    return pre * s


def cg_tensor(n1, n2, N):
    T = np.zeros((n1 + 1, n2 + 1, N + 1))
    for i1 in range(n1 + 1):
        for i2 in range(n2 + 1):
            for I in range(N + 1):
                T[i1, i2, I] = cg(n1, i1, n2, i2, N, I)
    return T


def eps(n):
    """eps_{m m'} = (-1)^{j-m} delta_{m,-m'}  (index i <-> m = j - i, so j - m = i)."""
    E = np.zeros((n + 1, n + 1))
    for i in range(n + 1):
        E[i, n - i] = (-1) ** i
    return E


def four_valent(nE, nN, nW, nS, x):
    """All-ket invariant |(nE nN)x (nW nS)x; 0> as array (E,N,W,S)."""
    A = cg_tensor(nE, nN, x)       # (E,N,mu)
    B = cg_tensor(nW, nS, x)       # (W,S,mu')
    Z = cg_tensor(x, x, 0)[:, :, 0]  # (mu, mu')
    return np.einsum('abm,cdn,mn->abcd', A, B, Z)


def random_su2(rng, size):
    q = rng.normal(size=(size, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    a = q[:, 0] + 1j * q[:, 1]
    b = q[:, 2] + 1j * q[:, 3]
    U = np.zeros((size, 2, 2), dtype=complex)
    U[:, 0, 0] = a
    U[:, 0, 1] = -np.conj(b)
    U[:, 1, 0] = b
    U[:, 1, 1] = np.conj(a)
    return U


def binary_icosahedral():
    """The 120 unit quaternions of 2I, as SU(2) matrices."""
    phi = (1 + 5 ** 0.5) / 2
    pts = set()
    def add(q):
        pts.add(tuple(round(x, 12) for x in q))
    for s in itertools.product((1, -1), repeat=4):
        add(tuple(0.5 * x for x in s))
    for i in range(4):
        for s in (1, -1):
            q = [0, 0, 0, 0]
            q[i] = s
            add(q)
    # even permutations of (0, ±1, ±phi, ±1/phi)/2
    base = (0, 1, phi, 1 / phi)
    perms = [p for p in itertools.permutations(range(4))
             if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in perms:
        for s in itertools.product((1, -1), repeat=3):
            v = [0.0] * 4
            vals = [0, s[0] * 1, s[1] * phi, s[2] / phi]
            for k in range(4):
                v[p[k]] = vals[k] / 2
            add(v)
    qs = np.array(sorted(pts))
    assert len(qs) == 120, len(qs)
    return quats_to_su2(qs)


def binary_tetrahedral():
    pts = set()
    for s in itertools.product((1, -1), repeat=4):
        pts.add(tuple(0.5 * x for x in s))
    for i in range(4):
        for s in (1, -1):
            q = [0.0] * 4
            q[i] = s
            pts.add(tuple(q))
    qs = np.array(sorted(pts))
    assert len(qs) == 24
    return quats_to_su2(qs)


def quats_to_su2(qs):
    a = qs[:, 0] + 1j * qs[:, 1]
    b = qs[:, 2] + 1j * qs[:, 3]
    U = np.zeros((len(qs), 2, 2), dtype=complex)
    U[:, 0, 0] = a
    U[:, 0, 1] = -np.conj(b)
    U[:, 1, 0] = b
    U[:, 1, 1] = np.conj(a)
    return U


def char(n, U):
    return np.trace(rep(n, U), axis1=-2, axis2=-1)


def quaternion_q8():
    qs = []
    for i in range(4):
        for s in (1, -1):
            q = [0.0] * 4
            q[i] = s
            qs.append(q)
    return quats_to_su2(np.array(qs))

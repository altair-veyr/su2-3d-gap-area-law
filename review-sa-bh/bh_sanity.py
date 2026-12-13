#!/usr/bin/env python3
"""RBH -- floating-point sanity tests (label: numerical) of the abstract inequalities on which the
BH chain rests.  Not a proof: random instances that would expose a wrong direction or a wrong
constant.  Written from scratch for this review.

T1  Lemma 18.10(b),(c) [lem:seq]: eta <= varpi(e^D-1), D' <= 2 log(1+eta^2) <= omega(D)  (D<log 2)
T2  eq:hold (Lemma 18.11 proof): sum_i <e_i,A^p B* C^q B e_i> <= ||B||^2 (Tr A^s)^{p/s} (Tr C^s)^{q/s}
T3  eq:hold2 with two operators B1, B2 (modulus bound)
T4  Lemma 18.21 [lem:hinge] on finite-dimensional examples built from a positive 'chessboard' form
T5  Lemma 18.10(g): Casimir term on an explicit separable 'datum' (product of 1D transfer spectra)
"""
import numpy as np

rng = np.random.default_rng(20261205)
varpi = lambda x: x / (1 + np.sqrt(1 - x * x))
omega = lambda d: 2 * varpi(np.expm1(d)) ** 2
bad = 0

# T1
n_ok = 0
for _ in range(200000):
    k = rng.integers(2, 12)
    kap = np.sort(rng.random(k) ** rng.uniform(0.5, 30))[::-1]
    kap[0] = 1.0
    p = lambda M: np.sum(kap ** M)
    eta, s2, s4 = kap[1:].sum(), (kap[1:] ** 2).sum(), (kap[1:] ** 4).sum()
    # kappa_0 = 1, so p_1 = 1+eta, p_2 = 1+s2, p_4 = 1+s4; log1p avoids cancellation at tiny D
    Dv = 2 * np.log1p(eta) - np.log1p(s2)
    if not (1e-300 < Dv < np.log(2)):
        continue
    Dp = 2 * np.log1p(s2) - np.log1p(s4)
    n_ok += 1
    if eta > varpi(np.expm1(Dv)) * (1 + 1e-9) or Dp > omega(Dv) * (1 + 1e-9) + 1e-300:
        bad += 1
print(f"T1 lem:seq  instances={n_ok}  violations={bad}")

# T2/T3
def psd(n, r):
    X = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
    return X @ X.conj().T
v2 = v3 = 0
for _ in range(3000):
    n = rng.integers(2, 9)
    A, C = psd(n, rng.integers(1, n + 1)), psd(n, rng.integers(1, n + 1))
    A /= np.linalg.norm(A, 2); C /= np.linalg.norm(C, 2)
    B1 = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    B2 = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    p, q = int(rng.integers(1, 6)), int(rng.integers(1, 6)); s = p + q
    mp = np.linalg.matrix_power
    lhs = np.trace(mp(A, p) @ B1.conj().T @ mp(C, q) @ B1).real
    TrAs, TrCs = np.trace(mp(A, s)).real, np.trace(mp(C, s)).real
    rhs = np.linalg.norm(B1, 2) ** 2 * TrAs ** (p / s) * TrCs ** (q / s)
    if lhs < -1e-10 or lhs > rhs * (1 + 1e-9) + 1e-12:
        v2 += 1
    lhs2 = abs(np.trace(mp(A, p) @ B1.conj().T @ mp(C, q) @ B2))
    rhs2 = np.linalg.norm(B1, 2) * np.linalg.norm(B2, 2) * TrAs ** (p / s) * TrCs ** (q / s)
    if lhs2 > rhs2 * (1 + 1e-9) + 1e-12:
        v3 += 1
print(f"T2 eq:hold  violations={v2}   T3 eq:hold2 violations={v3}")

# T4 hinge: N(G) = (sum over 8 'copies' structure) realised as N(1+tG)^8 = E[(1+tG)^8]-type
# Model: a probability vector mu on a finite set, G real; N(G) = (E_mu G^8)^{1/8}, g(G)=E_mu G.
# Then N(1+tG)^8 = E(1+tG)^8 <= 1 + 8t g + R(|t| N(G)) holds (moment inequality), |g|<=N.
# s = another probability vector with s(G) <= Q N(G) is enforced by s = density h dmu with
# ||h||_{8/7} <= Q (Holder).  Check |s(G)-g(G)| <= 4.84 sqrt(Q(Q-1)) N(G).
v4 = 0; tested = 0
for _ in range(20000):
    m = rng.integers(2, 10)
    mu = rng.random(m); mu /= mu.sum()
    h = 1 + rng.normal(scale=rng.uniform(0, 0.3), size=m); h = np.clip(h, 0, None)
    h /= (h * mu).sum()
    Q = ((h ** (8 / 7) * mu).sum()) ** (7 / 8)
    if not (1 <= Q <= 1.11):
        continue
    tested += 1
    for _ in range(5):
        G = rng.normal(size=m)
        NG = ((G ** 8 * mu).sum()) ** 0.125
        diff = abs((h * mu * G).sum() - (mu * G).sum())
        if diff > 4.84 * np.sqrt(Q * (Q - 1)) * NG * (1 + 1e-9) + 1e-14:
            v4 += 1
print(f"T4 hinge (L^8 model) instances={tested}  violations={v4}")

# T5: separable datum Z(n1,n2,n3) = prod over 3 directions? use the 'sheets'-free product
# Z = prod_mu (1+q^{n_mu})^{|n|/n_mu}  (Prop. 18.6(a)); check 0 <= eps(A,B) <= (A+B) delta_c(N)/N^2
q = 0.6
F = lambda n1, n2, n3: sum((n1 * n2 * n3 / nm) * np.log1p(q ** nm) for nm in (n1, n2, n3))
P = 0.0  # inf F/|n| = 0 here (F>0 decreasing to 0)
v5 = 0
for N in range(3, 12):
    dc = F(N, N, N) - N ** 3 * P
    for A in range(N, 40):
        for B in range(N, 40):
            # lambda0 over (A,B): log lambda0 = lim_s F(s,A,B)/s = A*B*(log1p(q^A)/A + log1p(q^B)/B)
            eps = A * B * (np.log1p(q ** A) / A + np.log1p(q ** B) / B) - A * B * P
            if eps < -1e-14 or eps > (A + B) * dc / N ** 2 * (1 + 1e-12):
                v5 += 1
print(f"T5 Casimir bound on the product datum  violations={v5}")

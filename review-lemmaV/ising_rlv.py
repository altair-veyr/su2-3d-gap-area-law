#!/usr/bin/env python3
"""review-lemmaV/ising_rlv.py -- controllo numerico [N] indipendente di C.1(a), C.1(b) e Lemma V (d = 2)
su Ising 2D periodico, Z(n1, w) = Tr T_w^{n1} esatto (matrice di trasferimento simmetrica, 2^w stati).
Non e' un certificato: verifica segni, fattori e la direzione delle disuguaglianze. Accoppiamenti separati
K1 (temporale) e K2 (spaziale) per ottenere <A> come derivata logaritmica."""
import numpy as np, itertools, sys
def tmat(w, K1, K2):
    s = np.array(list(itertools.product([-1, 1], repeat=w)), dtype=float)
    sp = (s * np.roll(s, -1, axis=1)).sum(1) if w > 1 else np.zeros(len(s))
    if w == 2: sp = sp  # periodic width 2: the two bonds coincide geometrically; ok as torus definition
    inter = s @ s.T
    T = np.exp(K1 * inter + 0.5 * K2 * (sp[:, None] + sp[None, :]))
    dT1 = inter * T                        # dT/dK1
    return T, dT1
def data(n1, w, K1, K2):
    T, dT1 = tmat(w, K1, K2)
    lam, U = np.linalg.eigh(T)
    lam = lam[::-1]; U = U[:, ::-1]
    lmax = lam[0]; r = lam / lmax
    B = n1 * np.log(lmax) + np.log(np.sum(r ** n1))
    # <s s temporal> = (1/(n1 w)) dB/dK1 = Tr(T^{n1-1} dT1) / (w Z)
    Tn1 = (U * r ** (n1 - 1)) @ U.T
    A = np.trace(Tn1 @ dT1) / lmax / np.sum(r ** n1) / w
    return B, r, A
def main(K):
    B = {}; A = {}; R = {}
    for n1 in range(1, 17):
        for w in range(2, 9):
            B[n1, w], R[n1, w], A[n1, w] = data(n1, w, K, K)
    Bs = lambda a, b: B[(a, b)] if (a, b) in B else B[(b, a)]
    D2 = lambda m: 4 * Bs(m, m) - Bs(2 * m, 2 * m)
    m = 2
    eta = np.exp(4 * D2(m) + D2(2 * m)) - 1
    worst_a = worst_b = 0.0
    for t in range(2, 5):
        for w in range(2, 9):
            d = 2 * B[t, w] - B[2 * t, w]
            nu = np.sum(R[t, w][1:] ** t)
            worst_a = max(worst_a, nu / (np.exp(d) - 1))
            worst_b = max(worst_b, d / (4 * D2(m) + D2(2 * m)))
    vals = [A[n1, w] for n1 in range(4, 9) for w in range(4, 9)]
    spread = max(vals) - min(vals)
    return D2(2), D2(4), eta, worst_a, worst_b, spread, 8 * eta
if __name__ == "__main__":
    out = []
    out.append("Ising 2D, m = 2: C.1(a) rapporto max nu/(e^d-1); C.1(b) rapporto max d/(4D(2)+D(4)); Lemma V: spread <A> su tori [4,8]^2 vs 4d*eta")
    out.append("   K      D(2)        D(4)        eta(2)      C1a_max  C1b_max   spread<A>    4d*eta    ok")
    for K in [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.44, 0.5, 0.6, 0.8]:
        d2, d4, eta, wa, wb, sp, bound = main(K)
        ok = wa <= 1 + 1e-12 and wb <= 1 + 1e-12 and sp <= bound
        out.append(f"  {K:4.2f}  {d2:.4e}  {d4:.4e}  {eta:.4e}  {wa:.4f}   {wb:.4f}   {sp:.4e}  {bound:.4e}  {ok}")
    print("\n".join(out)); open(sys.argv[1], "w").write("\n".join(out) + "\n")

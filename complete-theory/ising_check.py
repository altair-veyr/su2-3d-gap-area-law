#!/usr/bin/env python3
"""complete-theory/ising_check.py -- controllo numerico [N] del Lemma V sul modello di Ising 2D.

Ising 2D (d = 2), accoppiamento K > 0 isotropo, tori (t, s) con matrice di trasferimento simmetrica
T_s = V^{1/2} W V^{1/2} (definita positiva, nucleo > 0): stesse ipotesi strutturali del lemma.
Controlla, per m = 2 e tutte le scatole con lati in [2m, 4m] = [4, 8]:
  (i)   d_1(m, s) <= 2^d Delta(m) + Delta(2m)            per s in [m, 4m]
  (ii)  nu_s(m) := Z_s(m)/lambda_0^m - 1 <= exp(d_1(m,s)) - 1
  (iii) |<A>_(t,s) - <A>_(t',s')| <= 4 d ||A|| eta,  eta = exp(2^d Delta(m) + Delta(2m)) - 1,
        A = sigma_0 sigma_1 (legame spaziale, ||A|| = 1, sta in un cubo di lato <= m).
Virgola mobile (numpy, doppia precisione): e' un controllo di coerenza, non un certificato.
"""
import numpy as np, itertools, sys

def transfer(s, K):
    n = 2 ** s
    spins = np.array([[1 - 2 * ((i >> j) & 1) for j in range(s)] for i in range(n)], dtype=float)
    Es = K * np.sum(spins * np.roll(spins, -1, axis=1), axis=1) if s > 2 else \
         (K * np.sum(spins * np.roll(spins, -1, axis=1), axis=1))   # s = 2: i due legami periodici contano entrambi
    if s == 1:
        Es = K * np.ones(n)
    w = np.array([[np.exp(K), np.exp(-K)], [np.exp(-K), np.exp(K)]])
    W = np.array([[1.0]])
    for _ in range(s):
        W = np.kron(W, w)
    V = np.exp(Es / 2)
    T = (V[:, None] * W) * V[None, :]
    A = spins[:, 0] * spins[:, 1 % s]
    return T, A

def run(K):
    d, m = 2, 2
    lam, vec, Adiag = {}, {}, {}
    for s in range(1, 9):
        T, A = transfer(s, K)
        l, v = np.linalg.eigh(T)
        assert l.min() > -1e-9 * l.max()
        lam[s], vec[s], Adiag[s] = np.clip(l, 0, None), v, A
    def B(t, s):
        l = lam[s]; return t * np.log(l.max()) + np.log(np.sum((l / l.max()) ** t))
    def expA(t, s):
        l, v, A = lam[s], vec[s], Adiag[s]
        w = (l / l.max()) ** t
        diag = np.einsum('ir,i,ir->r', v, A, v)
        return float(np.sum(w * diag) / np.sum(w))
    Delta = lambda n: 4 * B(n, n) - B(2 * n, 2 * n)
    D1, D2 = Delta(m), Delta(2 * m)
    bound_d = 2 ** d * D1 + D2
    eta = np.expm1(bound_d)
    ok1 = ok2 = True; worst1 = worst2 = 0.0
    for s in range(m, 4 * m + 1):
        d1 = 2 * B(m, s) - B(2 * m, s)
        nu = np.sum((lam[s] / lam[s].max()) ** m) - 1
        ok1 &= d1 <= bound_d + 1e-12; worst1 = max(worst1, d1 / bound_d)
        ok2 &= nu <= np.expm1(d1) + 1e-12; worst2 = max(worst2, nu / np.expm1(d1))
    vals = {(t, s): expA(t, s) for t in range(2 * m, 4 * m + 1) for s in range(2 * m, 4 * m + 1)}
    spread = max(vals.values()) - min(vals.values())
    ok3 = spread <= 4 * d * eta + 1e-12
    print(f"K={K:5.2f}  Delta(2)={D1:.3e}  Delta(4)={D2:.3e}  eta={eta:.3e}  "
          f"(i) {ok1} (max rapporto {worst1:.3f})  (ii) {ok2} (max rapporto {worst2:.3f})  "
          f"(iii) scarto max={spread:.3e} <= 4d*eta={4*d*eta:.3e}: {ok3}")
    return ok1 and ok2 and ok3

if __name__ == "__main__":
    print("== Controllo [N] del Lemma V, Ising 2D, m = 2, scatole con lati in [4, 8] ==")
    allok = all([run(K) for K in (0.01, 0.02, 0.03, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.44, 0.60)])
    print("TUTTE LE DISUGUAGLIANZE RISPETTATE" if allok else "VIOLAZIONE TROVATA")

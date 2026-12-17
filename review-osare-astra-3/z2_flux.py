#!/usr/bin/env python3
"""Controllo [N] su gauge Z2 3D delle disuguaglianze NUOVE usate dal Teorema del flusso (OSA3 §1)
che non erano gia' nel controllo z2_sanity di bh-foundation. Trasferimento esatto sullo spazio delle orbite
(review-fluxfree/z2_check.py, importato in sola lettura). Virgola mobile double: non e' una prova.

 G2  V2(ii) generalizzata, m > n:  (m-n) eps <= log(1+r_n) - log(1-2 z(t,m,N))     [OSA3, "seconda disuguaglianza"]
 EV  nucleo di A <= e^delta - 1:   (Z + Z^-)/2 >= lambda_0(Sigma)^{n1}  (tempo lungo 1)  [S2 + D1]
 DL  delta(L,m,L) <= (m/L) delta_L, forma senza P:  F(L,m,L) <= (m/L) F(L,L,L), m/L reale
 AW  allargamento in forma A (P si cancella):  a_-(W,m,W) <= a_-(L,m,L)^{(W/L)^2}, W/L non intero
 BM  meccanismo della base con P^ >= P (test piu' severo del necessario):
         a_-(3,m,3) <= (Z(2,m,2) - e^{4 m P^})^{9/4},  P^ = log lambda_0(3x3)/9 >= P
 OD  energia dispari:  (lambda_odd/lambda_0)^M <= z_-(M,M,M) (1 + r_M)   [punto 2 del teorema]
Uso: OMP_NUM_THREADS=3 .venv/bin/python -B review-osare-astra-3/z2_flux.py
"""
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "review-fluxfree"))
import numpy as np
from z2_check import Zall, sector_data

TW, Z0 = (0, 1, 0), (0, 0, 0)       # twist: colonna di placchette del piano (1,3), lungo la direzione 2
betas = (0.2, 0.35, 0.5, 0.65, 0.8, 1.0)
res = {}


def rec(name, margin):
    r = res.setdefault(name, [0, 0, float("inf")])
    r[0] += 1
    r[1] += (margin < -1e-10)
    r[2] = min(r[2], margin)


_z = {}


def ZZ(d, beta, i=None):
    k = (tuple(d), beta, i)
    if k not in _z:
        _z[k] = Zall(tuple(d), beta, i)
    return _z[k]


def col(t, N, beta):
    """sezione (t,N), tempo lungo la colonna (direzione 2): lam0, lam_-, rapporti termici."""
    lam0, _ = sector_data(t, N, beta, 0)
    lam1, _ = sector_data(t, N, beta, 1)
    lam0 = np.clip(lam0, 0, None)
    l0 = lam0.max()
    rat = np.sort(lam0)[:-1] / l0
    return l0, np.clip(lam1, 0, None).max(), rat


for beta in betas:
    # G2
    for (t, N) in ((2, 2), (2, 3), (3, 2), (3, 3)):
        l0, lm, rat = col(t, N, beta)
        eps = math.log(l0 / lm)
        for n in range(2, 7):
            rn = float((rat ** n).sum())
            for m in range(n + 1, n + 9):
                Z = ZZ((t, m, N), beta, 1)
                zm = 0.5 * (1 - Z[TW] / Z[Z0])
                rec("G2 (m-n)eps <= log(1+r_n) - log(1-2z(m))", math.log1p(rn) - math.log(1 - 2 * zm) - (m - n) * eps)
    # EV, tempo lungo 1: fetta (n2,n3)
    for (n2, n3) in ((2, 2), (2, 3), (3, 2), (2, 4), (4, 2), (3, 3)):
        lam, _ = sector_data(n2, n3, beta, 0)
        l0 = np.clip(lam, 0, None).max()
        for n1 in range(2, 9):
            Z = ZZ((n1, n2, n3), beta, 0)
            rec("EV (Z+Z^-)/2 >= lambda0^n1  (=> A <= e^delta - 1)", math.log(0.5 * (Z[Z0] + Z[TW])) - n1 * math.log(l0))
    # DL
    for L in (2, 3):
        lam, _ = sector_data(L, L, beta, 0)
        lam = np.clip(lam, 0, None)
        FLL = math.log((lam ** L).sum())
        for m in range(L, 13):
            rec("DL F(L,m,L) <= (m/L) F(L,L,L)", (m / L) * FLL - math.log((lam ** m).sum()))
    # AW e BM con W = 3, L = 2 (kappa = 9/4)
    l33, _ = sector_data(3, 3, beta, 0)
    Phat = math.log(np.clip(l33, 0, None).max()) / 9
    for m in range(2, 9):
        Z2 = ZZ((2, m, 2), beta, 1)
        Z3 = ZZ((3, m, 3), beta, 1)
        a2 = 0.5 * (Z2[Z0] - Z2[TW])
        a3 = 0.5 * (Z3[Z0] - Z3[TW])
        rec("AW a_-(3,m,3) <= a_-(2,m,2)^(9/4)  [log]", 2.25 * math.log(a2) - math.log(a3))
        base = Z2[Z0] - math.exp(4 * m * Phat)
        if base > 0:
            rec("BM a_-(3,m,3) <= (Z(2,m,2) - e^{4mP^})^(9/4)  [log]", 2.25 * math.log(base) - math.log(a3))
        else:
            rec("BM a_-(3,m,3) <= (Z(2,m,2) - e^{4mP^})^(9/4)  [log]", -1.0)
    # OD, M = 2, 3: tempo lungo 1, fetta MxM; settore dispari = autovettori con <S_k> = -1
    for M in (2, 3):
        lam, diag = sector_data(M, M, beta, 0)
        lam = np.clip(lam, 0, None)
        l0 = lam.max()
        odd = lam[diag["Sk"] < -0.5]
        lodd = odd.max()
        Z = ZZ((M, M, M), beta, 0)
        zm = 0.5 * (1 - Z[TW] / Z[Z0])
        rM = float(((np.sort(lam)[:-1] / l0) ** M).sum())
        rec("OD (lambda_odd/lambda0)^M <= z(M,M,M)(1+r_M)  [log]", math.log(zm * (1 + rM)) - M * math.log(lodd / l0))
        print(f"beta={beta}: M={M}  -log(lambda_odd/lambda0) = {math.log(l0/lodd):.6f}   z_-(M^3) = {zm:.6e}")
    print(f"beta={beta}: P^ = log lambda0(3x3)/9 = {Phat:.8f}", flush=True)

print()
for k, (n, v, mm) in res.items():
    print(f"{k:<58} casi={n:5d} violazioni={v:3d} margine minimo={mm:.3e}")
print("ESITO:", "nessuna violazione" if all(v[1] == 0 for v in res.values()) else "VIOLAZIONI")

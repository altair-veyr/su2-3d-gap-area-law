#!/usr/bin/env python3
"""bh-foundation/z2_sanity.py -- controllo numerico [N] dei lemmi strutturali della riscrittura (README par. 3)
sul modello di gauge Z2 in 3D (stessa struttura di centro; trasferimento esatto sullo spazio delle orbite).
Riusa in sola lettura review-fluxfree/z2_check.py (Zall, sector_data). Virgola mobile (double): NON e' una prova.

 V1  a_-(n1',n2,n3') <= a_-(n1,n2,n3)^kappa,  kappa = n1'n3'/(n1n3)            (SA Lemma 18.14(a))
 V2a 2 z_-(t,n,N) <= n eps_v(t,N) + r_n(t,N)                                   (SA Lemma 18.14(b), 1)
 V2b n eps_v(t,N) <= r_n(t,N) - log(1 - 2 z_-(t,2n,N))                         (SA Lemma 18.14(b), 2)
 P   F(n')/|n'| <= F(n)/|n| se n' >= n lato per lato; 0 <= Z^- <= Z            (SA Lemma 18.10(f), 18.9)
 TY  forza bruta sul toro 2^3:  0 <= <W_p> <= <p_o p_r>^(1/2),  <p_o p_r> <= 2 (z_+ z_-)^(1/2)
     (analogo Z2 di SA Lemma 18.11(c),(d): per Z2 i fattori 4 e 8 diventano 1 e 2)
Uso: OMP_NUM_THREADS=2 ../.venv/bin/python z2_sanity.py > z2_sanity.out
"""
import sys, math, itertools, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "review-fluxfree"))
import numpy as np
from z2_check import Zall, sector_data

TW = (0, 1, 0)      # twist nel piano (1,3): colonna lungo la direzione 2 (indice 1)
Z0 = (0, 0, 0)
betas = (0.2, 0.35, 0.5, 0.65, 0.8, 1.0)
res = {}
def rec(name, margin):
    r = res.setdefault(name, [0, 0, float("inf")]); r[0] += 1; r[1] += (margin < -1e-10); r[2] = min(r[2], margin)
def slice_links(d):
    i = int(np.argmax(d)); a, b = [d[x] for x in range(3) if x != i]; return 2*a*b
_z = {}
def ZZ(d, beta):
    k = (tuple(d), beta)
    if k not in _z: _z[k] = Zall(tuple(d), beta)
    return _z[k]
def am(d, beta):
    Z = ZZ(d, beta); return 0.5*(Z[Z0] - Z[TW])

bases = [(2, 2, 2), (2, 3, 2), (3, 2, 2), (2, 2, 3), (3, 3, 2), (2, 3, 3), (3, 2, 3), (3, 3, 3), (2, 4, 2), (2, 5, 2)]
for beta in betas:
    for n in bases:
        for n1p in range(n[0], n[0]+4):
            for n3p in range(n[2], n[2]+4):
                npr = (n1p, n[1], n3p)
                if npr == n or slice_links(npr) > 18: continue
                kappa = n1p*n3p/(n[0]*n[2])
                a0, a1 = am(n, beta), am(npr, beta)
                Zn, Zp = ZZ(n, beta), ZZ(npr, beta)
                rec("P  0 <= Z^- <= Z", min(Zp[TW], Zp[Z0]-Zp[TW])/Zp[Z0])
                if a0 > 0 and a1 > 0:
                    rec("V1 a_- potenza (log, relativo)", (kappa*math.log(a0) - math.log(a1))/abs(math.log(a1)))
                vol0, vol1 = n[0]*n[1]*n[2], npr[0]*npr[1]*npr[2]
                rec("P  F/|n| non crescente", math.log(Zn[Z0])/vol0 - math.log(Zp[Z0])/vol1)
    # V2: sezione (t,N), tempo lungo la colonna (direzione 2)
    for (t, N) in ((2, 2), (2, 3), (3, 2), (3, 3)):
        lam0, _ = sector_data(t, N, beta, 0); lam1, _ = sector_data(t, N, beta, 1)
        l0 = lam0.max(); lm = lam1.max(); eps = math.log(l0/lm)
        rec("V2 eps_v >= 0", eps)
        rat = np.clip(np.sort(lam0)[:-1], 0, None)/l0
        for n in range(2, 7):
            rn = float((rat**n).sum())
            Z = ZZ((t, n, N), beta); zm = 0.5*(1 - Z[TW]/Z[Z0])
            rec("V2a 2z_- <= n eps + r_n", n*eps + rn - 2*zm)
            Z2 = Zall((t, 2*n, N), beta, 1); zm2 = 0.5*(1 - Z2[TW]/Z2[Z0])
            rec("V2b n eps <= r_n - log(1-2z_-(2n))", rn - math.log(1 - 2*zm2) - n*eps)

# ---- TY sul toro 2x2x2, forza bruta (24 legami) ----
Nd = (2, 2, 2)
def lid(x, d):
    x = tuple(c % Nd[a] for a, c in enumerate(x)); return ((x[0]*Nd[1]+x[1])*Nd[2]+x[2])*3+d
nl = 24
c = np.arange(1 << nl, dtype=np.int64)
par16 = np.array([bin(i).count("1") & 1 for i in range(1 << 16)], dtype=np.int8)
def sgn(mask):
    v = c & mask; return (1 - 2*(par16[v & 0xFFFF] ^ par16[(v >> 16) & 0xFFFF])).astype(np.int8)
E = np.zeros(1 << nl, dtype=np.int16); Ecol = np.zeros(1 << nl, dtype=np.int16)
for x in itertools.product(range(2), repeat=3):
    for r in range(3):
        p, q = [a for a in range(3) if a != r]
        xp = list(x); xp[p] += 1; xq = list(x); xq[q] += 1
        m = sum(1 << l for l in (lid(x, p), lid(xp, q), lid(xq, p), lid(x, q)))
        s = sgn(m); E += s
        if r == 1 and x[0] == 0 and x[2] == 0: Ecol += s       # colonna del twist (normale 1)
        if r == 1 and x == (0, 0, 0): Wp = s.copy()             # placchetta nel piano (0,2)
def pol(o):  # linea di Polyakov lungo la direzione 2 per il sito o della sezione (x0,x1)
    return sgn(sum(1 << lid((o[0], o[1], k), 2) for k in range(2)))
pp = pol((0, 0)).astype(np.int16)*pol((1, 0))
for beta in betas:
    w = np.exp(beta*E.astype(np.float64)); Z = w.sum()
    Zm = float(np.exp(beta*(E - 2*Ecol).astype(np.float64)).sum())
    W = float((w*Wp).sum()/Z); PP = float((w*pp).sum()/Z)
    zm = 0.5*(1 - Zm/Z); zp = 1 - zm
    Zt = Zall(Nd, beta)
    rec("TY forza bruta = trasferimento (Z^-/Z, relativo)", -abs(Zm/Z - Zt[TW]/Zt[Z0])/(Zm/Z) + 1e-9)
    rec("TY <W_p> >= 0", W); rec("TY <p_o p_r> >= 0", PP)
    rec("TY <W_p> <= <p_o p_r>^(1/2)", math.sqrt(max(PP, 0)) - W)
    rec("TY <p_o p_r> <= 2 (z_+ z_-)^(1/2)", 2*math.sqrt(zp*zm) - PP)
    print(f"beta={beta}: <W_p>={W:.6f}  <p_o p_r>={PP:.6f}  z_-={zm:.6e}  2 sqrt(z+ z-)={2*math.sqrt(zp*zm):.6f}")
print()
for k, (n, bad, mn) in res.items():
    print(f"{k:55s} casi={n:5d} violazioni={bad:3d} margine minimo={mn:.3e}")

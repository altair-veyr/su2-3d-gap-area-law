import os
#!/usr/bin/env python3
"""Controllo numerico (Z2 gauge 3D, tori piccoli) di: positivita' di Zhat[f], Z[z]<=Z,
Lemma R, Q, P1, P2 del README fluxfree. Usa z2_check.py (trasferimento esatto)."""
import sys, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/..")
import numpy as np
from z2_check import Zall, hat

cache = {}
def ZZ(dims, beta):
    key = (tuple(dims), beta)
    if key not in cache: cache[key] = Zall(tuple(dims), beta)
    return cache[key]
def Zh(dims, beta, f): return hat(ZZ(dims, beta), f)
def B(dims, beta): return math.log(Zh(dims, beta, (0, 0, 0)))
def rho(dims, beta, i):
    e = [0, 0, 0]; e[i] = 1
    return Zh(dims, beta, tuple(e))/Zh(dims, beta, (0, 0, 0))
def D(dims, i):
    d = list(dims); d[i] *= 2; return tuple(d)
def dh(dims, beta, i): return 2*B(dims, beta)-B(D(dims, i), beta)
def G(s, r):
    v = max((1+r*r)*math.exp(s)-1, 0.0)
    return math.inf if v >= 1 else -math.log1p(-v*v)

tori = [(2, 2, 2), (3, 2, 2), (2, 3, 2), (2, 2, 3), (4, 2, 2)]
viol = {"pos": 0, "ZleZ": 0, "R": 0, "Q": 0, "P1": 0, "P2": 0, "rho01": 0}
mins = {"R": 9, "Q": 9, "P1": 9, "P2": 9}
n = {k: 0 for k in viol}
for beta in (0.3, 0.5, 0.7, 0.8, 1.0, 1.4):
    for m in tori:
        Z = ZZ(m, beta); Z0 = Z[(0, 0, 0)]
        for z, v in Z.items():
            n["ZleZ"] += 1
            if v > Z0*(1+1e-12): viol["ZleZ"] += 1
        for f in itertools.product((0, 1), repeat=3):
            if f != (1, 1, 1):
                n["pos"] += 1
                if hat(Z, f) < -1e-12*Z0: viol["pos"] += 1
        for i in range(3):
            r = rho(m, beta, i)
            n["rho01"] += 1
            if not (-1e-12 <= r <= 1+1e-12): viol["rho01"] += 1
            d = dh(m, beta, i)
            # R
            n["R"] += 1
            sl = d + math.log1p(r*r)
            mins["R"] = min(mins["R"], sl)
            if sl < -1e-12: viol["R"] += 1
            # Q
            dd = dh(D(m, i), beta, i); g = G(d, r)
            n["Q"] += 1
            if dd > g + 1e-12: viol["Q"] += 1
            mins["Q"] = min(mins["Q"], g-dd)
            # P2
            eta = 1+r*r-math.exp(-d)
            rp = rho(D(m, i), beta, i)
            n["P2"] += 1
            sl2 = (2*r+eta)*math.exp(d)-rp
            mins["P2"] = min(mins["P2"], sl2)
            if sl2 < -1e-12: viol["P2"] += 1
            # P1
            for j in range(3):
                if j == i: continue
                rp = rho(D(m, j), beta, i)
                dj = dh(m, beta, j)
                n["P1"] += 1
                sl1 = 2*r*r*math.exp(dj)-rp
                mins["P1"] = min(mins["P1"], sl1)
                if sl1 < -1e-12: viol["P1"] += 1
print("conteggi", n)
print("violazioni", viol)
print("margine minimo (>=0 se vale)", mins)
# esempio: Zhat[111] puo' essere negativo?
for beta in (0.3, 0.5, 0.8, 1.4):
    Z = ZZ((2, 2, 2), beta)
    print("beta", beta, "Zhat[111]/Zhat[0] =", hat(Z, (1, 1, 1))/hat(Z, (0, 0, 0)),
          " Zhat[110]/Zhat[0] =", hat(Z, (1, 1, 0))/hat(Z, (0, 0, 0)))

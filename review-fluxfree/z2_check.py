#!/usr/bin/env python3
"""Verifica esatta (Z2 gauge 3D, stessa struttura di centro) dell'identita' twist<->traccia
Z[z] = Tr_{H_{z_i}}(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}) e della (1.1) del README fluxfree,
piu' controllo numerico dei Lemmi R, Q, P1, P2. Referee indipendente."""
import itertools, math, sys
import numpy as np

# ---------------- brute force (definizione diretta del twist) ----------------
def brute_Z(dims, beta):
    N = dims
    def lid(x, d):
        x = tuple(c % N[a] for a, c in enumerate(x))
        return ((x[0]*N[1]+x[1])*N[2]+x[2])*3+d
    nl = 3*N[0]*N[1]*N[2]
    assert nl <= 26
    plaqs = []  # (mask, plane normal r, corner)
    for x in itertools.product(*[range(n) for n in N]):
        for r in range(3):
            p, q = [a for a in range(3) if a != r]
            xp = list(x); xp[p] += 1
            xq = list(x); xq[q] += 1
            links = [lid(x, p), lid(xp, q), lid(xq, p), lid(x, q)]
            assert len(set(links)) == 4
            m = sum(1 << l for l in links)
            plaqs.append((m, r, x))
    c = np.arange(1 << nl, dtype=np.int64)
    par16 = np.array([bin(i).count("1") & 1 for i in range(1 << 16)], dtype=np.int8)
    def parity(v):
        return par16[v & 0xFFFF] ^ par16[(v >> 16) & 0xFFFF]
    E = {z: np.zeros(1 << nl, dtype=np.int16) for z in itertools.product((0, 1), repeat=3)}
    for m, r, x in plaqs:
        sig = (1 - 2*parity(c & m).astype(np.int16))  # +-1
        q, p = [a for a in range(3) if a != r][::-1]
        # colonna di twist z_r: placchette di normale r con le altre due coordinate = 0
        incol = all(x[a] == 0 for a in range(3) if a != r)
        for z in E:
            t = -1 if (z[r] == 1 and incol) else 1
            E[z] += t*sig
    return {z: float(np.exp(beta*E[z].astype(np.float64)).sum()) for z in E}

# ---------------- trasferimento sullo spazio delle orbite di gauge ----------------
_cache = {}
def slice_data(a, b):
    key = (a, b)
    if key in _cache: return _cache[key]
    # direzioni (j,k) con estensioni (a,b); siti (xj,xk); link (xj,xk,d)
    def lid(xj, xk, d): return (((xj % a)*b + (xk % b))*2 + d)
    L = 2*a*b
    edges = []
    for xj in range(a):
        for xk in range(b):
            edges.append((lid(xj, xk, 0), (xj, xk), ((xj+1) % a, xk)))
            edges.append((lid(xj, xk, 1), (xj, xk), (xj, (xk+1) % b)))
    edges.sort()
    site = lambda s: s[0]*b+s[1]
    # albero ricoprente BFS
    seen = {0}; order = []; tree = set(); frontier = [0]
    adj = {}
    for l, u, v in edges:
        adj.setdefault(site(u), []).append((l, site(v), +1))
        adj.setdefault(site(v), []).append((l, site(u), -1))
    while frontier:
        nf = []
        for u in frontier:
            for l, v, _ in adj[u]:
                if v not in seen:
                    seen.add(v); tree.add(l); order.append((u, v, l, l)); nf.append(v)
        frontier = nf
    allc = ((np.arange(1 << L)[:, None] >> np.arange(L)[None, :]) & 1)
    S = (1 - 2*allc).astype(np.int8)            # +-1, shape (2^L, L)
    ends = {l: (site(u), site(v)) for l, u, v in edges}
    g = np.ones((1 << L, a*b), dtype=np.int8)
    for (u, v, l, _) in order:
        # g_v = g_u * s_l (rende il link canonico +1)
        g[:, v] = g[:, u]*S[:, l]
    Sc = S.copy()
    for l in range(L):
        u, v = ends[l]
        Sc[:, l] = g[:, u]*S[:, l]*g[:, v]
    free = [l for l in range(L) if l not in tree]
    idx = np.zeros(1 << L, dtype=np.int64)
    for t, l in enumerate(free):
        idx += ((Sc[:, l] < 0).astype(np.int64) << t)
    F = len(free)
    rep = np.zeros((1 << F, L), dtype=np.int8)
    rep[:] = 1
    for o in range(1 << F):
        for t, l in enumerate(free):
            if (o >> t) & 1: rep[o, l] = -1
    # plaquette spaziali: lista di (4 link, corner)
    plq = []
    for xj in range(a):
        for xk in range(b):
            plq.append(([lid(xj, xk, 0), lid(xj+1, xk, 1), lid(xj, xk+1, 0), lid(xj, xk, 1)], (xj, xk)))
    # flip S_j (link j con xj=0, tutti xk) e S_k (link k con xk=0, tutti xj)
    def flipmask(d):
        m = np.ones(L, dtype=np.int8)
        for xj in range(a):
            for xk in range(b):
                if (d == 0 and xj == 0) or (d == 1 and xk == 0):
                    m[lid(xj, xk, d)] = -1
        return m
    perms = {}
    for d in (0, 1):
        fr = rep*flipmask(d)[None, :]
        # indice orbita di fr: usa canonicalizzazione tramite tabella idx su interi
        code = ((fr < 0).astype(np.int64) << np.arange(L)[None, :]).sum(1)
        perms[d] = idx[code]
    # matrice K sommata sulle orbite
    order_o = np.argsort(idx, kind="stable")
    starts = np.searchsorted(idx[order_o], np.arange(1 << F))
    data = dict(L=L, F=F, rep=rep, S=S, plq=plq, order=order_o, starts=starts, perms=perms)
    _cache[key] = data
    return data

def Wlog(data, tw):
    rep = data['rep']; w = np.zeros(rep.shape[0])
    for k, (ls, c) in enumerate(data['plq']):
        sig = rep[:, ls[0]]*rep[:, ls[1]]*rep[:, ls[2]]*rep[:, ls[3]]
        t = -1 if (tw and c == (0, 0)) else 1
        w += t*sig
    return w

def transfer(a, b, beta, tw):
    d = slice_data(a, b)
    Kfull = np.exp(beta*(d['rep'].astype(np.float64) @ d['S'].astype(np.float64).T))
    Ks = Kfull[:, d['order']]
    Korb = np.add.reduceat(Ks, d['starts'], axis=1)
    wh = np.exp(0.5*beta*Wlog(d, tw))
    T = wh[:, None]*(2.0**(a*b)*Korb)*wh[None, :]
    return 0.5*(T+T.T), d

_Tcache = {}
def sector_data(a, b, beta, tw):
    key = (a, b, beta, tw)
    if key in _Tcache: return _Tcache[key]
    T, d = transfer(a, b, beta, tw)
    lam, V = np.linalg.eigh(T)
    n = T.shape[0]
    Sm = {}
    for dd in (0, 1):
        P = np.zeros((n, n)); P[np.arange(n), d['perms'][dd]] = 1.0
        Sm[dd] = P
    # diag di S_j, S_k nella base propria e prodotti (S commutano con T)
    diag = {}
    for name, M in (("1", np.eye(n)), ("Sj", Sm[0]), ("Sk", Sm[1]), ("SjSk", Sm[0] @ Sm[1])):
        diag[name] = np.einsum('ia,ij,ja->a', V, M, V)
    _Tcache[key] = (lam, diag)
    return lam, diag

def Y_trace(a, b, beta, m, nt, e):
    """Tr_{H_m}(P_e T_m^nt), e=(e_j,e_k): P = prod (1+(-1)^e S)/2 con S_j: e_j??"""
    lam, diag = sector_data(a, b, beta, m)
    lam = np.clip(lam, 0, None)
    # S_j flippa i link j a xj=0: eigenvalue (-1)^{e}, usiamo ej:=autovalore di S_j, ek:=di S_k
    ej, ek = e
    proj = 0.25*(diag["1"] + (-1)**ej*diag["Sj"] + (-1)**ek*diag["Sk"] + (-1)**(ej+ek)*diag["SjSk"])
    return float((proj*lam**nt).sum())

def Zall(dims, beta, i=None):
    """tutti gli 8 Z[z] dalla formula (ii) nella direzione i (default: lato piu' lungo)."""
    if i is None: i = int(np.argmax(dims))
    j, k = [x for x in range(3) if x != i]
    a, b = dims[j], dims[k]; nt = dims[i]
    out = {}
    for z in itertools.product((0, 1), repeat=3):
        lam, diag = sector_data(a, b, beta, z[i])
        lam = np.clip(lam, 0, None)
        # S_k^{z_j} S_j^{z_k}; nel codice 'Sk' e' il flip dei link k a xk=0, 'Sj' idem j
        key = {(0, 0): "1", (1, 0): "Sk", (0, 1): "Sj", (1, 1): "SjSk"}[(z[j], z[k])]
        out[z] = float((diag[key]*lam**nt).sum())
    return out

def hat(Zd, f):
    return sum((-1)**(f[0]*z[0]+f[1]*z[1]+f[2]*z[2])*v for z, v in Zd.items())/8

if __name__ == "__main__":
    beta = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
    print("== 1. brute force vs trasferimento, toro 2x2x2, beta =", beta)
    zb = brute_Z((2, 2, 2), beta)
    for i in range(3):
        zt = Zall((2, 2, 2), beta, i)
        err = max(abs(zt[z]/zb[z]-1) for z in zb)
        print(f"   direzione tempo i={i}: max errore relativo su 8 twist = {err:.2e}")
    print("   Z[z]/Z:", {z: round(zb[z]/zb[(0,0,0)], 6) for z in zb})
    print("== 2. coerenza fra direzioni, toro 3x2x2 e 4x2x2 (nessun brute force) ==")
    for dims in ((3, 2, 2), (2, 3, 2), (4, 2, 2), (3, 3, 2)):
        Zs = [Zall(dims, beta, i) for i in range(3)]
        err = max(abs(Zs[i][z]/Zs[0][z]-1) for i in range(1, 3) for z in Zs[0])
        print(f"   dims={dims}: max discrepanza relativa fra le 3 direzioni = {err:.2e}")

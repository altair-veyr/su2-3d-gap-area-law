"""Gauge-orbit transfer adapted from review-fluxfree/z2_check.py."""

import itertools

import numpy as np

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
    # Sum over the same gauge orbits in batches of 32 representatives.
    ordered = d['S'][d['order']].astype(np.float64).T
    reps = d['rep'].astype(np.float64)
    Korb = np.empty((len(reps), len(d['starts'])))
    for start in range(0, len(reps), 32):
        rows = slice(start, start + 32)
        weights = reps[rows] @ ordered
        weights *= beta
        np.exp(weights, out=weights)
        Korb[rows] = np.add.reduceat(weights, d['starts'], axis=1)
    wh = np.exp(0.5*beta*Wlog(d, tw))
    T = wh[:, None]*(2.0**(a*b)*Korb)*wh[None, :]
    return 0.5*(T+T.T), d

_Tcache = {}
def sector_data(a, b, beta, tw):
    key = (a, b, beta, tw)
    if key in _Tcache: return _Tcache[key]
    T, d = transfer(a, b, beta, tw)
    lam, V = np.linalg.eigh(T)
    j, k = d['perms'][0], d['perms'][1]
    diag = {"1": np.sum(V * V, axis=0)}
    for name, permutation in (("Sj", j), ("Sk", k), ("SjSk", k[j])):
        diag[name] = np.sum(V * V[permutation], axis=0)
    _Tcache[key] = (lam, diag)
    return lam, diag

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

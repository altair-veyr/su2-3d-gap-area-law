"""Float (non-certified) transfer-matrix engine for SU(2) Wilson on L1 x L2 x t tori, all 8 twists.

[N] Numerical tool for testing Lemma M and its variants with deterministic precision (no Monte Carlo).
Uses copies (lib/) of the seed-reimpl exact recoupling code (6j/9j exact, here converted to float).

Model: normalized plaquette weight w(U) = exp(beta/2 tr U)/c0(beta) = sum_n (n+1) r_n chi_n(U),
r_n = I_{n+1}/I_1. Transfer matrix on the slice (spin-network basis, electric cutoff E <= EP):
T_m = D^{1/2} W_m D^{1/2}, D_s = prod_l r_{n_l}, W_m = multiplication by prod_p w(+-U_p)
(sign - on face 0 if m = 1, magnetic twist in the time direction).
Twist-trace identity (paper-ff Thm 1): Z[z] = Tr(S_2^{z_1} S_1^{z_2} T_{z_t}^t); with the electric
sectors e = c1 + 2 c2 (parities of the two dual cuts),
   Tr(S_1^a S_2^b T_m^t) = sum_e (-1)^{a c1(e) + b c2(e)} Tr(P_e T_m^t).
We store A[e, m, t] = Tr(P_e T_m^t) (truncated); everything else is derived.
Truncations: characters <= NCH per plaquette (sup error eta), basis E <= EP (Galerkin compression,
eigenvalues from below). Both are reported, not bounded rigorously here.
"""
import sys, os, itertools, time, pickle
import numpy as np
from scipy.special import ive

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
from lattice import Torus
from spinnet import enumerate_states
from amplitudes import product, regions, prefactor
from su2exact import sixj, adm, sd_value


def sdf(sd):
    S, D = sd
    return float(S) * float(D) ** 0.5


_six = {}


def sixj_f(n1, n2, x, K):
    key = (n1, n2, x, K)
    if key not in _six:
        t = np.zeros((K + 1, K + 1, K + 1))
        if adm(n1, n2, x):
            for c in range(K + 1):
                for b in range(K + 1):
                    if not adm(n1, b, c):
                        continue
                    for a in range(K + 1):
                        if adm(a, n2, c) and adm(a, b, x):
                            t[a, b, c] = sdf(sixj(n1, n2, x, a, b, c))
        _six[key] = t
    return _six[key]


def single_struct(T, psi, K):
    """Return (amp, counts, parity): int psi prod_p w_p = sum_i amp_i prod_k f_k^{counts_ik},
    parity_i = k(face 0) mod 2."""
    labels, xs = psi
    reg, sizes = regions(T, labels)
    r = len(sizes)
    grid = np.indices((K + 1,) * r).reshape(r, -1)
    mask = np.ones(grid.shape[1], dtype=bool)
    for l in range(T.E):
        n = labels[l]
        if n:
            p, q = T.link_faces[l]
            a, b = grid[reg[p]], grid[reg[q]]
            mask &= (np.abs(a - b) <= n) & (n <= a + b) & ((a + b + n) % 2 == 0)
    grid = grid[:, mask]
    if grid.shape[1] == 0:
        return None
    amp = np.ones(grid.shape[1])
    for v in range(T.V):
        nE, nN, nW, nS = (labels[l] for l in T.legs[v])
        x = xs[v]
        kNE, kNW, kSW, kSE = (grid[reg[f]] for f in T.corners[v])
        amp = amp * sixj_f(nE, nN, x, K)[kNW, kSE, kNE] * sixj_f(nW, nS, x, K)[kSE, kNW, kSW]
    pre = prefactor(T, psi)
    amp = amp * pre.mid()
    counts = np.zeros((grid.shape[1], K + 1), dtype=np.int16)
    for R in range(r):
        np.add.at(counts, (np.arange(grid.shape[1]), grid[R]), sizes[R])
    par = grid[reg[0]] % 2
    keep = amp != 0
    return amp[keep], counts[keep], par[keep]


class Slice:
    def __init__(self, L1, L2, EP, NCH, verbose=True):
        self.T = Torus(L1, L2)
        self.EP, self.NCH = EP, NCH
        T = self.T
        t0 = time.time()
        self.sectors = {}
        psis = {}
        for e in range(4):
            st = enumerate_states(T, EP, sector=e)
            n = len(st)
            pairs = []   # (i, j, psi_index, kappa)
            for i in range(n):
                for j in range(i, n):
                    for J, xs, kap in product(T, st[i], st[j]):
                        key = (J, xs)
                        if key not in psis:
                            psis[key] = len(psis)
                        pairs.append((i, j, psis[key], sdf(kap)))
            self.sectors[e] = dict(states=st, pairs=np.array(pairs, dtype=float).reshape(-1, 4))
            if verbose:
                print(f'  slice {L1}x{L2} EP={EP}: sector {e}: {n} states, {len(pairs)} product terms, '
                      f'{len(psis)} psi, {time.time() - t0:.0f}s', flush=True)
        self.psis = list(psis.keys())
        self.struct = [single_struct(T, p, NCH) for p in self.psis]
        if verbose:
            print(f'  structures done {time.time() - t0:.0f}s', flush=True)

    def traces(self, betas, tmax=8):
        """A[b, e, m, t] = Tr(P_e T_m^t) for t = 1..tmax, plus top eigenvalues lam[b, e, m, 0..2]."""
        betas = np.asarray(betas, float)
        K = self.NCH
        nmax = max(2 * self.EP + 2, K + 1) + 2
        # r_n(beta) = I_{n+1}/I_1 (exponentially scaled ratios are identical)
        r = np.array([ive(n + 1, betas) / ive(1, betas) for n in range(nmax)])     # [n, b]
        f = np.array([(k + 1) * r[k] for k in range(K + 1)])                      # [k, b]
        logf = np.log(f)
        ev = np.zeros((len(self.psis), len(betas)))
        od = np.zeros_like(ev)
        for q, s in enumerate(self.struct):
            if s is None:
                continue
            amp, cnt, par = s
            val = amp[:, None] * np.exp(cnt.astype(float) @ logf)
            ev[q] = val[par == 0].sum(0)
            od[q] = val[par == 1].sum(0)
        nb = len(betas)
        A = np.zeros((nb, 4, 2, tmax + 1))
        lam = np.zeros((nb, 4, 2, 3))
        for e in range(4):
            S = self.sectors[e]
            st, P = S['states'], S['pairs']
            n = len(st)
            ii, jj, qq, kk = P[:, 0].astype(int), P[:, 1].astype(int), P[:, 2].astype(int), P[:, 3]
            d = np.array([np.prod([r[nl] for nl in s[0]], axis=0) for s in st])   # [n, b]
            for m in (0, 1):
                vals = kk[:, None] * (ev[qq] + (1 - 2 * m) * od[qq])                # [terms, b]
                for b in range(nb):
                    M = np.zeros((n, n))
                    np.add.at(M, (ii, jj), vals[:, b])
                    M = M + M.T - np.diag(np.diag(M))
                    sd = np.sqrt(d[:, b])
                    Tm = sd[:, None] * M * sd[None, :]
                    w = np.linalg.eigvalsh(Tm)[::-1]
                    for t in range(1, tmax + 1):
                        A[b, e, m, t] = np.sum(w ** t)
                    lam[b, e, m, :min(3, n)] = w[:3]
        return A, lam


def Zz(A, t):
    """Z[a, b, m] = Tr(S_1^a S_2^b T_m^t) from the sector traces A[..., e, m, t]."""
    out = np.zeros(A.shape[:-3] + (2, 2, 2))
    for a in (0, 1):
        for b in (0, 1):
            for m in (0, 1):
                s = 0
                for e in range(4):
                    c1, c2 = e % 2, e // 2
                    s = s + (-1) ** (a * c1 + b * c2) * A[..., e, m, t]
                out[..., a, b, m] = s
    return out


if __name__ == '__main__':
    L1, L2, EP, NCH = (int(x) for x in sys.argv[1:5])
    out = sys.argv[5]
    betas = np.round(np.arange(0.05, float(sys.argv[6]) + 1e-9, float(sys.argv[7])), 6)
    tmax = int(sys.argv[8]) if len(sys.argv) > 8 else 8
    sl = Slice(L1, L2, EP, NCH)
    A, lam = sl.traces(betas, tmax)
    with open(out, 'wb') as fh:
        pickle.dump(dict(L=(L1, L2), EP=EP, NCH=NCH, betas=betas, A=A, lam=lam,
                         nstates=[len(sl.sectors[e]['states']) for e in range(4)]), fh)
    print('saved', out)

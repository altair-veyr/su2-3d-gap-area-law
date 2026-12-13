"""Rigorous enclosures of F(beta) = Tr T_0^4 and G(beta) = Tr T_1^4 on the 2x2 slice (all four electric
sectors), i.e. F = Z(2,2,4) and G = Z(2,2,4)[e_long] (twist in the long direction), normalized weights
w = exp(beta/2 tr U)/c0(beta), at rational beta.  Output used by secant.py to certify Lemma M on cells.

Label: [cert] certified with hypotheses (see README):
 (I1) IEEE-754 binary64, round-to-nearest for + - * / and correctly rounded math.fsum (outward widening
      by one ulp after every operation, as in seed-reimpl/ivl.py; no BLAS in rigorous quantities);
 (I2) the 2D insertion formula of seed-reimpl (6j structure, phase sigma), verified there numerically,
      not proved in full;
 (I3) the project's twist-trace identity (paper-ff Thm 1).
Code reused (copied, unmodified) from seed-reimpl: lib/{su2exact,ivl,spinnet,amplitudes,lattice,bessel}.py.

Per sector e (P = spin networks with E <= EP, Q = rest of the sector), T_N = D^{1/2} W_N D^{1/2} with the
character-truncated W_N; blocks B = P T_N P, C = P T_N Q, E = Q T_N Q.  Since T_N^2 =
[[B^2 + CC*, BC + CE], [C*B + EC*, C*C + E^2]] and Tr T_N^4 = ||T_N^2||_F^2:
   ||B^2||_F^2 <= Tr(P_e T_N^4) <= (||B^2||_F + g)^2 + 2 g (||B|| + ||E||)^2 + (g + ||E|| ||E||_F)^2,
with g = Tr CC* <= alpha * sum_{s in P} d_s (<s|W_N^2|s> - sum_{t in P} <s|W_N|t>^2)  (alpha = max d on Q),
||E||_F^2 = Tr E^2 <= ||W_N||^2 Tr(D_Q^2), ||E|| <= min(||E||_F, alpha ||W_N||), ||B|| <= (Tr B^2)^{1/2};
(uses ||C*C + E^2||_F <= Tr C*C + ||E|| ||E||_F and ||BC + CE||_F <= (||B|| + ||E||) ||C||_F); ||B^2||_F^2 =
sum_{ij} d_i d_j (M D M)_{ij}^2 with M_{ij} = <i|W_N|j>.  Finally (1-eta)^F W_N <= W <= (1+eta)^F W_N
(Loewner) gives Tr T^4 in [(1-eta)^{4F} lo, (1+eta)^{4F} hi], F = 4 plaquettes.
"""
import sys, os, json, time, math, pickle
from fractions import Fraction
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
from lattice import Torus
from spinnet import enumerate_states, enumerate_labels, vertex_options
from amplitudes import product, regions, prefactor, sixj_table
from bessel import r_ratio, wilson_tail_sup, wilson_min, c0 as c0_frac
from su2exact import sd_interval, adm
from ivl import I, isum, from_frac_pair, frac_hi, frac_lo, up, dn, vmul, vsum

N = 10           # characters per plaquette in W_N
EP = 8           # explicit block
EL = 24          # enumeration cutoff for Tr(D_Q^2)
T = Torus(2, 2)
FACES = T.F
HERE = os.path.dirname(os.path.abspath(__file__))


def struct(psi, K):
    """beta-independent part of seed-reimpl amplitudes.single (identical operations, F factors omitted)."""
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
    lo = np.ones(grid.shape[1]); hi = np.ones(grid.shape[1])
    for v in range(T.V):
        nE, nN, nW, nS = (labels[l] for l in T.legs[v])
        x = xs[v]
        kNE, kNW, kSW, kSE = (grid[reg[f]] for f in T.corners[v])
        t1lo, t1hi = sixj_table(nE, nN, x, K)
        t2lo, t2hi = sixj_table(nW, nS, x, K)
        lo, hi = vmul(lo, hi, t1lo[kNW, kSE, kNE], t1hi[kNW, kSE, kNE])
        lo, hi = vmul(lo, hi, t2lo[kSE, kNW, kSW], t2hi[kSE, kNW, kSW])
    par = grid[reg[0]] % 2
    return (grid, sizes, lo, hi, par, prefactor(T, psi))


def evaluate(st, Flo, Fhi):
    """(even, odd) intervals, exactly as seed-reimpl amplitudes.single with multiplier F."""
    if st is None:
        return I(0.0), I(0.0)
    grid, sizes, lo, hi, par, pre = st
    for R in range(len(sizes)):
        flo, fhi = Flo[grid[R]], Fhi[grid[R]]
        for _ in range(sizes[R]):
            lo, hi = vmul(lo, hi, flo, fhi)
    ev = vsum(lo[par == 0], hi[par == 0]) * pre
    od = vsum(lo[par == 1], hi[par == 1]) * pre
    return ev, od


def precompute():
    cache = os.path.join(HERE, 'out', f'cert_struct_EP{EP}_N{N}.pkl')
    if os.path.exists(cache):
        with open(cache, 'rb') as fh:
            return pickle.load(fh)
    t0 = time.time()
    data = {}
    psiW, psiW2 = {}, {}
    for e in range(4):
        st = enumerate_states(T, EP, sector=e)
        n = len(st)
        pairs = []
        for i in range(n):
            for j in range(i, n):
                for J, xs, kap in product(T, st[i], st[j]):
                    key = (J, xs)
                    if key not in psiW:
                        psiW[key] = len(psiW)
                    k = I(*sd_interval(kap))
                    pairs.append((i, j, psiW[key], k.lo, k.hi))
        diag = []
        for i in range(n):
            for J, xs, kap in product(T, st[i], st[i]):
                key = (J, xs)
                if key not in psiW2:
                    psiW2[key] = len(psiW2)
                k = I(*sd_interval(kap))
                diag.append((i, psiW2[key], k.lo, k.hi))
        # Q-part label data (beta-independent): labels with EP+2 <= E <= EL in sector e, multiplicities
        qlab = []
        for lab in enumerate_labels(T, EL, Emin=EP + 2):
            if T.sector(lab) != e:
                continue
            mult = 1
            for v_ in range(T.V):
                mult *= len(vertex_options(*(lab[l] for l in T.legs[v_])))
            qlab.append((lab, mult))
        alab = [lab for lab in enumerate_labels(T, EP + 2, Emin=EP + 2) if T.sector(lab) == e]
        data[e] = dict(states=st, pairs=np.array(pairs), diag=np.array(diag), qlab=qlab, alab=alab)
        print(f'sector {e}: {n} states, {len(pairs)} terms, {len(diag)} diag terms, {time.time()-t0:.0f}s', flush=True)
    sW = [struct(p, N) for p in psiW]
    print(f'W structures {len(sW)} {time.time()-t0:.0f}s', flush=True)
    sW2 = [struct(p, 2 * N) for p in psiW2]
    print(f'W2 structures {len(sW2)} {time.time()-t0:.0f}s', flush=True)
    out = dict(data=data, sW=sW, sW2=sW2)
    with open(cache, 'wb') as fh:
        pickle.dump(out, fh)
    return out


def sq(lo, hi):
    """vectorized interval square."""
    a = np.minimum(np.abs(lo), np.abs(hi))
    a = np.where((lo <= 0) & (hi >= 0), 0.0, a)
    b = np.maximum(np.abs(lo), np.abs(hi))
    return np.nextafter(a * a, -np.inf), np.nextafter(b * b, np.inf)


def rowsum(lo, hi, axis):
    """rigorous sums along an axis of a 2D endpoint array -> (lo, hi) 1D arrays."""
    L = np.moveaxis(lo, axis, -1); H = np.moveaxis(hi, axis, -1)
    slo = np.array([dn(math.fsum(r.tolist())) for r in L])
    shi = np.array([up(math.fsum(r.tolist())) for r in H])
    return slo, shi


def certify(beta, S):
    t0 = time.time()
    r = [from_frac_pair(r_ratio(n, beta)) for n in range(0, 2 * N + 30)]
    r1 = r[1]
    # r_n <= r_1^n used for the alpha candidate (as in seed-reimpl): needs beta/6 <= r_1
    assert Fraction(frac_lo(Fraction(r_ratio(1, beta)[0]))) >= beta / 6
    a = [(k + 1) * r[k] for k in range(N + 1)]
    c = [isum([a[k] * a[l] for k in range(N + 1) for l in range(N + 1) if adm(k, l, n)]) for n in range(2 * N + 1)]
    Alo, Ahi = np.array([x.lo for x in a]), np.array([x.hi for x in a])
    Clo, Chi = np.array([x.lo for x in c]), np.array([x.hi for x in c])
    tau = wilson_tail_sup(beta, N)
    wmin = wilson_min(beta)
    eta = tau / (wmin - tau)
    assert 0 < eta < Fraction(1, 1000)
    eta_hi = frac_hi(eta)
    sup_wN = up(math.fsum((k + 1) * a[k].hi for k in range(N + 1)))
    normW2 = (I(sup_wN) ** FACES) ** 2
    EW = [evaluate(s, Alo, Ahi) for s in S['sW']]
    EW2 = [evaluate(s, Clo, Chi) for s in S['sW2']]
    res = {}
    for e in range(4):
        dat = S['data'][e]
        st, P, Dg = dat['states'], dat['pairs'], dat['diag']
        n = len(st)
        d = []
        for s in st:
            v = I(1.0)
            for q in s[0]:
                v = v * r[q]
            d.append(v)
        dlo, dhi = np.array([x.lo for x in d]), np.array([x.hi for x in d])
        # alpha_e = max d over Q (E >= EP+2 dominates, r_n decreasing and r_n <= r_1^n)
        cand = [r1 ** (EP + 4)]
        for lab in dat['alab']:
            v = I(1.0)
            for q in lab:
                v = v * r[q]
            cand.append(v)
        alpha_hi = max(x.hi for x in cand)
        trD2 = []
        for lab, mult in dat['qlab']:
            w = I(float(mult))
            for q in lab:
                w = w * r[q] * r[q]
            trD2.append(w)
        z = 5
        qz = r1 * r1 * z
        assert qz.hi < 1
        Gz = 1 / ((1 - qz) * (1 - qz))
        chern = Gz ** T.E * I(Fraction(1, z ** (EL + 1)))
        trDQ2_hi = (isum(trD2) + I(0.0, chern.hi)).hi
        TrE2_hi = up(normW2.hi * trDQ2_hi)
        normEF_hi = up(math.sqrt(TrE2_hi))                       # ||E||_F
        normE_hi = min(normEF_hi, (I(alpha_hi) * I(sup_wN) ** FACES).hi)   # ||E|| <= alpha ||W_N||
        for m in (0, 1):
            sgn = 1 - 2 * m
            # matrix M (interval), symmetric
            Mlo = np.zeros((n, n)); Mhi = np.zeros((n, n))
            acc = {}
            for (i, j, q, klo, khi) in P:
                i, j, q = int(i), int(j), int(q)
                ev, od = EW[q]
                val = I(klo, khi) * (ev + od if m == 0 else ev - od)
                acc.setdefault((i, j), []).append(val)
            for (i, j), lst in acc.items():
                s_ = isum(lst)
                Mlo[i, j] = Mlo[j, i] = s_.lo
                Mhi[i, j] = Mhi[j, i] = s_.hi
            # diag of W^2
            accd = {}
            for (i, q, klo, khi) in Dg:
                i, q = int(i), int(q)
                ev, od = EW2[q]
                accd.setdefault(i, []).append(I(klo, khi) * (ev + od if m == 0 else ev - od))
            W2d = [isum(accd.get(i, [])) for i in range(n)]
            # Tr B^2 = sum d_i d_j M_ij^2
            Mslo, Mshi = sq(Mlo, Mhi)
            DDlo, DDhi = vmul(dlo[:, None] * np.ones((1, n)), dhi[:, None] * np.ones((1, n)),
                              dlo[None, :] * np.ones((n, 1)), dhi[None, :] * np.ones((n, 1)))
            tlo, thi = vmul(DDlo, DDhi, Mslo, Mshi)
            TrB2 = vsum(tlo.ravel(), thi.ravel())
            normB_hi = up(math.sqrt(TrB2.hi))
            # MDM
            MDlo, MDhi = vmul(Mlo, Mhi, np.ones((n, 1)) * dlo[None, :], np.ones((n, 1)) * dhi[None, :])
            PPlo = np.zeros((n, n)); PPhi = np.zeros((n, n))
            for i in range(n):
                plo, phi = vmul(MDlo[i][:, None] * np.ones((1, n)), MDhi[i][:, None] * np.ones((1, n)), Mlo, Mhi)
                slo, shi = rowsum(plo, phi, 0)
                PPlo[i], PPhi[i] = slo, shi
            Pslo, Pshi = sq(PPlo, PPhi)
            ulo, uhi = vmul(DDlo, DDhi, Pslo, Pshi)
            TrB4 = vsum(ulo.ravel(), uhi.ravel())
            # g = Tr CC* <= alpha sum_s d_s (W2_ss - sum_t M_st^2)^+
            rlo, rhi = rowsum(Mslo, Mshi, 1)
            gterms = []
            for i in range(n):
                diff = W2d[i] - I(rlo[i], rhi[i])
                gterms.append(d[i] * I(0.0, max(0.0, diff.hi)))
            g_hi = up(alpha_hi * isum(gterms).hi)
            B4n = I(TrB4.hi).sqrt().hi
            g = I(g_hi)
            hiN = ((I(B4n) + g) ** 2 + 2 * g * (I(normB_hi) + I(normE_hi)) ** 2
                   + (g + I(normE_hi) * I(normEF_hi)) ** 2).hi
            loN = TrB4.lo
            res[(e, m)] = dict(lo=loN, hi=hiN, TrB4=[TrB4.lo, TrB4.hi], g=g_hi, TrE2=TrE2_hi, normB=normB_hi,
                              normE=normE_hi, alpha=alpha_hi)
    up4 = ((I(1.0) + I(0.0, eta_hi)) ** (4 * FACES)).hi
    lo4 = ((I(1.0) - I(0.0, eta_hi)) ** (4 * FACES)).lo
    out = {'beta': str(beta), 'eta_hi': eta_hi, 'sectors': {}}
    for m in (0, 1):
        lo = isum([I(res[(e, m)]['lo']) for e in range(4)]).lo
        hi = isum([I(res[(e, m)]['hi']) for e in range(4)]).hi
        out['F' if m == 0 else 'G'] = [dn(lo * lo4), up(hi * up4)]
        out['Y4_' + str(m)] = [dn(res[(0, m)]['lo'] * lo4), up(res[(0, m)]['hi'] * up4)]
    for k, v in res.items():
        out['sectors'][f'{k[0]},{k[1]}'] = v
    c0lo, c0hi = c0_frac(beta)
    out['logc0'] = [dn(math.log(frac_lo(c0lo))), up(math.log(frac_hi(c0hi)))]
    out['time_s'] = time.time() - t0
    return out


if __name__ == '__main__':
    S = precompute()
    for arg in sys.argv[1:]:
        beta = Fraction(arg)
        f = os.path.join(HERE, 'out', f'cert2_{arg.replace("/", "_")}.json')
        if os.path.exists(f):
            print('exists', f); continue
        o = certify(beta, S)
        with open(f, 'w') as fh:
            json.dump(o, fh, indent=1)
        print(f"beta={arg}: F in [{o['F'][0]:.10f}, {o['F'][1]:.10f}]  G in [{o['G'][0]:.10f}, {o['G'][1]:.10f}]  "
              f"Y4_0 [{o['Y4_0'][0]:.9f}, {o['Y4_0'][1]:.9f}] Y4_1 [{o['Y4_1'][0]:.9f}, {o['Y4_1'][1]:.9f}]  {o['time_s']:.0f}s", flush=True)

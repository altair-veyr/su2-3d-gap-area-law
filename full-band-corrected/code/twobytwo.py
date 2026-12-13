"""Sector traces on the 2x2 slice at beta = 3/2: rigorous enclosures of
  Y_m(t)   = Tr(P_00 T_m^t), t = 2, 4   (neutral sector, Temple for t = 4),
  A_{m,e}  = Tr(P_e T_m^4) <= Tr(P_e T_m^2)^2  for the charged sectors e != 0,
with T_m = D^{1/2} W_m D^{1/2} (normalized Wilson transfer matrix, magnetic twist m on face 0).

Method (seed-reimpl, independent of certify-ff):
 * W is replaced by W_N (characters <= N per plaquette); pointwise (1-eta) w_N <= w <= (1+eta) w_N
   gives (1-eta)^F T_N <= T <= (1+eta)^F T_N (Loewner order), F = 4 plaquettes.
 * Matrix elements <s|W_N|t> and <s|W_N^2|t> between normalized spin networks with E <= 8 are
   computed as sum_J kappa(s,t;J) E[psi_J] with exact 6j/9j symbols and interval arithmetic.
 * S2 = Tr(P_e T_N^2) = sum_{s,t} d_s d_t <s|W_N|t>^2: exact block + bounds for the complement.
 * Temple: lambda_0 <= (A - nu mu)/(mu - nu), mu Rayleigh quotient of the top vector of the
   compressed matrix, A >= <v,T^2 v>/|v|^2, nu = sqrt(S2 - mu^2) >= lambda_1.
Output: twobytwo.json (endpoints as decimal strings rounded outward) and a log on stdout.
"""
import sys, os, json, time, itertools, math
from fractions import Fraction
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lattice import Torus
from spinnet import enumerate_states, enumerate_labels, vertex_options
from amplitudes import single, Multiplier, product
from bessel import r_ratio, wilson_tail_sup, wilson_min
from su2exact import sd_interval, adm
from ivl import I, isum, from_frac_pair, frac_hi, frac_lo, up, dn

BETA = Fraction(os.environ.get('BETA', '3/2'))
TAG = os.environ.get('TAG', 'b' + str(BETA).replace('/', '_'))
OUT = os.environ.get('OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out'))
EP_ENV = int(os.environ.get('EP', 8))
N = int(os.environ.get('NCUT', 10))
EP = EP_ENV      # energy cutoff of the explicit block (default 8, as in seed-reimpl)
assert EP % 2 == 0 and EP >= 8, 'RSR: EP must be even (E is even on the bipartite 2x2 torus; odd EP skips E = EP+1 and can invalidate alpha)'
EL = 24          # enumeration cutoff for the electric trace Tr(P_e D^2)
T = Torus(2, 2)
F = T.F


def sq(x):
    if x.lo >= 0:
        return x * x
    if x.hi <= 0:
        return (-x) * (-x)
    m = max(-x.lo, x.hi)
    return I(0.0, (I(m) * I(m)).hi)


def log(*a):
    print(*a, flush=True)


def main():
    t0 = time.time()
    r = [from_frac_pair(r_ratio(n, BETA)) for n in range(0, 2 * N + 30)]
    r1 = r[1]
    # --- r_n <= r_1^n for n >= 1: I_{n+2}/I_{n+1} <= (beta/2)/(n+2) <= beta/6 <= r_1
    assert Fraction(frac_lo(Fraction(r_ratio(1, BETA)[0]))) >= BETA / 6
    a = [(k + 1) * r[k] for k in range(N + 1)]
    c = []
    for n in range(2 * N + 1):
        c.append(isum([a[k] * a[l] for k in range(N + 1) for l in range(N + 1) if adm(k, l, n)]))
    W1 = Multiplier(a, 'W_N')
    W2 = Multiplier(c, 'W_N^2')
    tau = wilson_tail_sup(BETA, N)
    wmin = wilson_min(BETA)
    eta = tau / (wmin - tau)
    assert 0 < eta < Fraction(1, 1000)
    eta_hi = frac_hi(eta)
    sup_wN = isum((k + 1) * a[k] for k in range(N + 1)).hi
    normW = I(sup_wN) ** F
    log(f'beta={BETA} N={N} eta<= {eta_hi:.3e}  sup|W_N| <= {normW.hi:.6g}')

    memo1, memo2 = {}, {}

    def E(psi, Fm, memo):
        if psi not in memo:
            memo[psi] = single(T, psi, Fm)
        return memo[psi]

    def entry(s, t, Fm, memo):
        acc0, acc1 = [], []
        for J, xs, kap in product(T, s, t):
            ev, od = E((J, xs), Fm, memo)
            k = I(*sd_interval(kap))
            acc0.append(k * (ev + od))
            acc1.append(k * (ev - od))
        return isum(acc0), isum(acc1)

    def dval(s):
        v = I(1.0)
        for n in s[0]:
            v = v * r[n]
        return v

    out = {'beta': str(BETA), 'N': N, 'eta_hi': eta_hi}
    import pickle
    cache = os.path.join(OUT, 'cache', f'twobytwo_{TAG}_B{str(BETA).replace("/", "_")}_N{N}_EP{EP}.pkl')   # RSR: key identifies beta and EP
    sectors = {}
    if os.path.exists(cache):
        with open(cache, 'rb') as fh:
            sectors = pickle.load(fh)
        log('loaded matrices from cache', cache)
    for e in range(4):
        if e in sectors:
            continue
        st = enumerate_states(T, EP, sector=e)
        n = len(st)
        d = [dval(s) for s in st]
        M = [[[None] * n for _ in range(n)] for _ in range(2)]
        for i in range(n):
            for j in range(i, n):
                m0, m1 = entry(st[i], st[j], W1, memo1)
                M[0][i][j] = M[0][j][i] = m0
                M[1][i][j] = M[1][j][i] = m1
        diag2 = [entry(s, s, W2, memo2) for s in st]
        full2 = None
        if e == 0:
            full2 = [[[None] * n for _ in range(n)] for _ in range(2)]
            for i in range(n):
                for j in range(i, n):
                    m0, m1 = entry(st[i], st[j], W2, memo2)
                    full2[0][i][j] = full2[0][j][i] = m0
                    full2[1][i][j] = full2[1][j][i] = m1
        log(f'sector {e}: {n} states, matrices done, distinct psi {len(memo1)} / {len(memo2)}, '
            f'{time.time() - t0:.0f}s')
        # alpha_e: max electric weight outside the block (E >= EP+2 in sector e)
        cand = [r1 ** (EP + 4)]
        for lab in enumerate_labels(T, EP + 2, Emin=EP + 2):
            if T.sector(lab) == e:
                v = I(1.0)
                for q in lab:
                    v = v * r[q]
                cand.append(v)
        alpha = I(max(x.lo for x in cand), max(x.hi for x in cand))
        # electric trace of D^2 outside the block: enumerate E <= EL, Chernoff tail beyond
        trD2 = []
        for lab in enumerate_labels(T, EL, Emin=EP + 2):
            if T.sector(lab) != e:
                continue
            mult = 1
            for v_ in range(T.V):
                mult *= len(vertex_options(*(lab[l] for l in T.legs[v_])))
            w = I(mult)
            for q in lab:
                w = w * r[q] * r[q]
            trD2.append(w)
        z = 5
        qz = r1 * r1 * z
        assert qz.hi < 1
        Gz = 1 / ((1 - qz) * (1 - qz))
        chern = Gz ** T.E * I(Fraction(1, z ** (EL + 1)))
        trDQ2 = isum(trD2) + I(0.0, chern.hi)
        sectors[e] = dict(states=st, d=d, M=M, diag2=diag2, full2=full2, alpha=alpha, trDQ2=trDQ2)
        log(f'   alpha<= {alpha.hi:.4e}  Tr(D_Q^2)<= {trDQ2.hi:.4e}')
        if os.environ.get('CACHE'):
            os.makedirs(os.path.dirname(cache), exist_ok=True)
            with open(cache, 'wb') as fh:
                pickle.dump(sectors, fh)

    res = {}
    for e in range(4):
        S = sectors[e]
        st, d, alpha = S['states'], S['d'], S['alpha']
        n = len(st)
        for m in (0, 1):
            M = S['M'][m]
            # ---- S2 = Tr(P_e T_N^2) ----
            block = isum(d[i] * d[j] * sq(M[i][j]) for i in range(n) for j in range(n))
            rows = [isum(sq(M[i][j]) for j in range(n)) for i in range(n)]
            mid = isum(d[i] * I(0.0, max(0.0, (S['diag2'][i][m] - rows[i]).hi)) for i in range(n))
            qq = normW * normW * S['trDQ2']
            S2 = I(block.lo, (block + 2 * alpha * mid + I(0.0, qq.hi)).hi)
            rec = {'S2': S2, 'S2_parts': dict(block=block.hi, mid=(2 * alpha * mid).hi, qq=qq.hi)}
            log(f'sector {e} m={m}: S2(T_N) in {S2.fmt(12)}  (block {block.hi:.9f}, '
                f'mid {(2 * alpha * mid).hi:.2e}, QQ {qq.hi:.2e})')
            if e == 0:
                # ---- Rayleigh / Temple ----
                Hm = np.array([[M[i][j].mid() for j in range(n)] for i in range(n)])
                dm = np.array([x.mid() for x in d])
                sqd = np.sqrt(dm)
                H = sqd[:, None] * Hm * sqd[None, :]
                w_, V_ = np.linalg.eigh(H)
                v = V_[:, -1]
                v = v * np.sign(v[0])
                y = [float(v[i] / sqd[i]) for i in range(n)]     # any vector; v = D^{1/2} y
                u = [d[i] * y[i] for i in range(n)]             # u = D y
                Mu = [isum(M[i][j] * u[j] for j in range(n)) for i in range(n)]
                num = isum(u[i] * Mu[i] for i in range(n))      # <v,Tv> = <u, M u>
                nrm = isum(d[i] * sq(I(y[i])) for i in range(n))  # |v|^2
                mu = num / nrm
                inP = isum(d[i] * sq(Mu[i]) for i in range(n))
                M2 = S['full2'][m]
                W2u = isum(u[i] * M2[i][j] * u[j] for i in range(n) for j in range(n))
                outP = isum(sq(Mu[i]) for i in range(n))
                tail = alpha * I(0.0, max(0.0, (W2u - outP).hi))
                A = (inP + tail) / nrm
                nu2 = S2 - mu * mu
                assert nu2.hi > 0
                nu_hi = I(nu2.hi).sqrt().hi
                assert mu.lo > nu_hi
                # Temple with the admissible point value nu = nu_hi (>= lambda_1) and the lower
                # endpoint of mu (the bound is decreasing in mu and increasing in A and nu)
                lam_hi = ((I(A.hi) - I(nu_hi) * I(mu.lo)) / (I(mu.lo) - I(nu_hi))).hi
                lam = I(mu.lo, lam_hi)
                nu = I(0.0, nu_hi)
                fourth = I(0.0, (lam ** 4 + nu2 * nu2).hi)
                rec.update(mu=mu, var_hi=(A - mu * mu).hi, nu_hi=nu.hi, lam_hi=lam.hi,
                           Y4_TN_hi=fourth.hi, Y4_TN_lo=(mu ** 4).lo,
                           temple_tail=(tail / nrm).hi)
                log(f'   mu in {mu.fmt(12)}  Var<= {(A - mu * mu).hi:.3e}  nu<= {nu.hi:.6f}  '
                    f'lambda0(T_N)<= {lam.hi:.12f}  top eig(float) {w_[-1]:.12f}')
                log(f'   Tr(P0 T_N^4) in [{(mu ** 4).lo:.12f}, {fourth.hi:.12f}]')
            res[(e, m)] = rec
    # ---- convert from T_N to T and write ----
    cN = I(1.0) + I(0.0, eta_hi)
    cm = I(1.0) - I(0.0, eta_hi)
    up2, up4 = (cN ** (2 * F)).hi, (cN ** (4 * F)).hi
    lo2, lo4 = (cm ** (2 * F)).lo, (cm ** (4 * F)).lo
    final = {}
    for (e, m), rec in res.items():
        S2 = rec['S2']
        item = {'S2': [dn(S2.lo * lo2), up(S2.hi * up2)]}
        if e == 0:
            item['Y4'] = [dn(rec['Y4_TN_lo'] * lo4), up(rec['Y4_TN_hi'] * up4)]
            item['mu'] = [rec['mu'].lo, rec['mu'].hi]
            item['lam0_TN_hi'] = rec['lam_hi']
            item['var_hi'] = rec['var_hi']
            item['nu_hi'] = rec['nu_hi']
        else:
            item['A4_hi'] = sq(I(item['S2'][1])).hi
        item['S2_parts'] = rec['S2_parts']
        final[f'{e},{m}'] = item
        log(f'FINAL e={e} m={m}:', {k: v for k, v in item.items() if k != 'S2_parts'})
    out['sectors'] = final
    out['time_s'] = time.time() - t0
    with open(os.path.join(OUT, f'twobytwo_{TAG}_N{N}_EP{EP}.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=float)
    log(f'done in {time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()

"""Referee tests for seed-3x3 (run with cwd = review-seed-3x3/seed-3x3, the referee's copy).

T1  sparse kernel.single (3x3) == reference amplitudes.single on EVERY gauge-invariant 3x3 state with E <= 8
    in all four electric sectors, both parities, random interval multiplier with K = 3.
T2  Parseval / completeness, an exact identity independent of 6j bookkeeping:
    sum_{t, E<=12, neutral} <0|W_F|t>^2  vs  <0|W_F^2|0> = sum_m (c_m/(m+1))^9 (2D torus formula),
    untwisted and with all 9 faces twisted; at small beta the truncation deficit must be tiny and >= 0.
T2c Parseval in the charged sector e=1 for the winding loop s: sum_t <s|W|t>^2 (t in basis(R,1))
    vs <s|W^2|s> from the 9j product decomposition with squared coefficients.
T3  orbit matrix + Temple variance of slice3.run(3/2, P=4, R=6, N=8) vs a FULL (non-orbit) basis
    computation with the reference kernels (amplitudes.single/product): top Ritz value of the
    E<=4 neutral block, in-space part and W^2 tail of the variance.
"""
import sys, os, json, time, random
sys.path.insert(0, os.getcwd())
from slice3 import *            # noqa  (kernel: T, basis, single, weight, states; I, isum, ...)
import slice3
import amplitudes as base
from spinnet import enumerate_states
from fourbyfour import sq
import numpy as np


def close(x, y, tol=0.0):
    assert max(x.lo, y.lo) <= min(x.hi, y.hi) + tol, (x, y)


def T1():
    random.seed(1)
    coeff = [I(1.0)] + [I(v, v + 1e-13) for v in (0.37, -0.21, 0.093)]
    F = Multiplier(coeff)
    n = 0
    for e in range(4):
        for s in basis(8, e):
            a = single(T, s, F)
            b = base.single(T, s, F)
            close(a[0], b[0]); close(a[1], b[1])
            n += 1
    print(f'T1 sparse == reference single on all {n} states with E<=8 (4 sectors, even/odd parts): OK', flush=True)


def coeffs(b, K, twist):
    r = [from_frac_pair(r_ratio(i, b)) for i in range(2 * K + 1)]
    a = [(-1) ** (twist * k) * (k + 1) * r[k] for k in range(K + 1)]
    c = [isum(x * y for k, x in enumerate(a) for l, y in enumerate(a) if adm(k, l, j)) for j in range(2 * K + 1)]
    return a, c


def T2(b, K=3, R=12):
    for tw in (0, 1):
        a, c = coeffs(b, K, tw)
        F = Multiplier(a)
        exact = isum((c[m] / (m + 1)) ** 9 for m in range(2 * K + 1))
        vac = ((0,) * T.E, (0,) * T.V)
        tot = []
        byE = {}
        for t in basis(R, 0):
            v = sq(isum(single(T, t, F)))
            tot.append(v)
            E = sum(t[0]); byE[E] = byE.get(E, I(0.)) + v
        S = isum(tot)
        gap = exact - S
        print(f'T2 beta={b} K={K} twist={tw}: sum_(E<={R}) = {S.fmt(15)}, torus formula = {exact.fmt(15)}, '
              f'deficit in {gap.fmt(15)}; shells ' + ' '.join(f'{E}:{byE[E].mid():.3e}' for E in sorted(byE)), flush=True)
        assert gap.hi >= 0
        yield gap


def T2c(b, K=3, R=11):
    s = next(st for st in basis(3, 1) if sum(st[0]) == 3)
    for tw in (0, 1):
        a, c = coeffs(b, K, tw)
        F, F2 = Multiplier(a), Multiplier(c)
        cache = {}

        def amp(J, x, G):
            key = (J, x, G.K)
            if key not in cache:
                cache[key] = isum(single(T, (J, x), G))
            return cache[key]

        def entry(u, v, G):
            return isum(I(*sd_interval(k)) * amp(J, x, G) for J, x, k in product(T, u, v))
        W2 = entry(s, s, F2)
        S = isum(sq(entry(s, t, F)) for t in basis(R, 1))
        gap = W2 - S
        print(f'T2c beta={b} twist={tw}: winding loop {s[0]}: sum_t <s|W|t>^2 (E<={R}) = {S.fmt(15)}, '
              f'<s|W^2|s> (9j) = {W2.fmt(15)}, deficit {gap.fmt(15)}', flush=True)
        assert gap.hi >= 0


def T3(b=Q(3, 2), P=4, R=6, N=8):
    out = slice3.run(b, P, R, N=N)
    r = [from_frac_pair(r_ratio(i, b)) for i in range(2 * N + 1)]
    alpha = (r[1] ** (R + 2)).hi
    for m in (0, 1):
        a = [(-1) ** (m * k) * (k + 1) * r[k] for k in range(N + 1)]
        c = [isum(x * y for k, x in enumerate(a) for l, y in enumerate(a) if adm(k, l, j)) for j in range(2 * N + 1)]
        F, F2 = Multiplier(a), Multiplier(c)
        # full basis with the reference enumerator and reference kernels, all-faces twist via F
        small = enumerate_states(T, P, sector=0)
        big = enumerate_states(T, R, sector=0)
        d = np.array([weight(s[0], r).mid() for s in big])
        cache = {}

        def amp(J, x, G):
            key = (J, x, G.K)
            if key not in cache:
                cache[key] = isum(base.single(T, (J, x), G)).mid()
            return cache[key]

        def W(u, v, G):
            return sum(I(*sd_interval(k)).mid() * amp(J, x, G) for J, x, k in base.product(T, u, v))
        n = len(small)
        idx = {s: i for i, s in enumerate(big)}
        Wb = np.array([[W(u, v, F) for v in small] for u in big])        # rows: E<=R, cols: E<=P
        Wp = Wb[[idx[s] for s in small]]
        dp = d[[idx[s] for s in small]]
        Tp = np.sqrt(dp)[:, None] * Wp * np.sqrt(dp)[None, :]
        lam, vec = np.linalg.eigh(Tp)
        v = vec[:, -1] * np.sign(vec[0, -1])
        mu_me = lam[-1]
        y = v / np.sqrt(dp)
        u = dp * y
        dn_ = float(y @ u)
        h = Wb @ u
        W2 = np.array([[W(s, t, F2) for t in small] for s in small])
        full = float(u @ W2 @ u)
        inP = float(np.sum(d * h * h)) / dn_
        tail = alpha * (full - float(h @ h)) / dn_
        var_me = inP + tail - mu_me ** 2
        mu_a = I(*map(Q, out[str(m)]['mu'][1:-1].split(',')))
        print(f'T3 twist={m}: full-basis top Ritz value {mu_me:.14f} vs slice3 mu {out[str(m)]["mu"]}; '
              f'variance (full basis) {var_me:.12e} vs slice3 var_hi {out[str(m)]["var_hi"]:.12e}; '
              f'tail {tail:.12e} vs {out[str(m)]["tail_hi"]:.12e}', flush=True)
        assert abs(mu_me - mu_a.mid()) < 1e-11
        assert var_me <= out[str(m)]['var_hi'] + 1e-12 and out[str(m)]['var_hi'] - var_me < 1e-9


def T2eps(eps=Q(1, 100), R=12):
    """F = 1 + eps chi_1 on every face (exact rationals). Face sets |S|<=3 only reach E<=12, so
    the deficit sum_(E>=14) <0|W|t>^2 is O(eps^8) (about 126 eps^8 = 1.3e-14 here) and must be >= 0."""
    for tw in (0, 1):
        a = [I(1), I((-1) ** tw * eps)]
        c = [I(1 + eps ** 2), I(2 * (-1) ** tw * eps), I(eps ** 2)]
        F = Multiplier(a)
        exact = isum((c[m] / (m + 1)) ** 9 for m in range(3))
        S = isum(sq(isum(single(T, t, F))) for t in basis(R, 0))
        print(f'T2eps eps={eps} twist={tw}: sum_(E<={R}) = {S.fmt(17)}, exact = {exact.fmt(17)}, '
              f'deficit {(exact - S).fmt(17)} (expected O(126 eps^8) = {126 * float(eps) ** 8:.1e})', flush=True)
        assert (exact - S).hi >= 0 and (exact - S).lo <= 1e-12


def T4(b=Q(181, 100), N=11, E=5):
    """refine.charged (orbit sums) vs a full-basis sum with the reference kernels: C = Tr (P5 T_N P5)^2 in e=1."""
    s = json.load(open('plus181.json'))
    r = [from_frac_pair(r_ratio(i, b)) for i in range(N + 1)]
    st = list(enumerate_states(T, E, sector=1))
    for m in (0, 1):
        F = Multiplier([(-1) ** (m * k) * (k + 1) * v for k, v in enumerate(r)])
        cache = {}

        def amp(J, x):
            if (J, x) not in cache:
                cache[J, x] = isum(base.single(T, (J, x), F))
            return cache[J, x]
        C = isum(weight(u[0], r) * weight(v[0], r) * sq(isum(I(*sd_interval(k)) * amp(J, x) for J, x, k in base.product(T, u, v)))
                 for u in st for v in st)
        print(f'T4 twist={m}: full-basis C = {C.fmt(15)} ({len(st)} states) vs chargedN_lo {s[str(m)]["chargedN_lo"]!r}', flush=True)
        assert C.lo - 1e-14 <= s[str(m)]['chargedN_lo'] <= C.hi


def T5(b=Q(181, 100), degree=3, L=6):
    """ray.py: (a) numerator restricted to <=degree faces via D4xtranslation orbits vs a brute-force
    enumeration of all face multisets (no symmetry) with the reference amplitudes.single;
    (b) denominator int prod g^2/w on the 6x6 torus re-derived in exact rationals (own Bessel series)."""
    import itertools as itt
    import fourbyfour as fb
    import ray as rayy
    sys.path.insert(0, '..')
    from indep_chain import bessel
    rec = json.load(open('ray181.json'))
    gam = [Q(g) for g in rec['gamma']]
    t = Torus(L, L)
    F = Multiplier([I(x) for x in gam])
    r = [from_frac_pair(r_ratio(i, b)) for i in range(2 * degree + 1)]
    fast = []
    for key, size in rayy.labels(t, degree):
        lab = [0] * t.E
        for i, j in key: lab[i] = j
        lab = tuple(lab)
        fast.extend(size * weight(lab, r) * sq(isum(single(t, s, F))) for s in states(t, lab))
    seen = set(); slow = []
    for k in range(degree + 1):
        for faces in itt.combinations_with_replacement(range(t.F), k):
            h = [faces.count(i) for i in range(t.F)]
            for lab in itt.product(*[range(abs(h[i] - h[j]), h[i] + h[j] + 1, 2) for i, j in t.link_faces]):
                if lab in seen: continue
                seen.add(lab)
                slow.extend(weight(lab, r) * sq(isum(base.single(t, s, F))) for s in states(t, lab))
    A, B = isum(fast), isum(slow)
    print(f'T5a 6x6 numerator, faces<={degree}: orbit sum {A.fmt(14)} vs brute force {B.fmt(14)} ({len(seen)} label patterns)', flush=True)
    close(A, B)
    # (b) denominator
    K = len(gam) - 1
    G = [sum((gam[k] * gam[l] for k in range(K + 1) for l in range(K + 1) if adm(k, l, j)), Q(0)) for j in range(2 * K + 1)]
    I1 = bessel(1, b)
    c0lo, c0hi = 2 * I1[0] / b, 2 * I1[1] / b
    def rr(n):
        a = bessel(n + 1, b); return a[0] / I1[1], a[1] / I1[0]
    Mx = 40
    bl = [rr(n) for n in range(Mx + 2 * K + 1)]
    lo = hi = Q(0)
    for m in range(Mx + 1):
        hl = hh = Q(0)
        for j in range(2 * K + 1):
            for n in range(abs(m - j), m + j + 1):
                if adm(j, n, m):
                    sgn = (-1) ** n * G[j] * (n + 1)
                    x1, x2 = sorted((sgn * c0lo ** 2 * bl[n][0], sgn * c0hi ** 2 * bl[n][1]))
                    if sgn > 0: x1, x2 = sgn * c0lo ** 2 * bl[n][0], sgn * c0hi ** 2 * bl[n][1]
                    else: x1, x2 = sgn * c0hi ** 2 * bl[n][1], sgn * c0lo ** 2 * bl[n][0]
                    hl += x1; hh += x2
        a1, a2 = hl / (m + 1), hh / (m + 1)
        c1, c2 = (a1 ** 36, a2 ** 36) if a1 >= 0 else ((0 if a2 >= 0 else a2 ** 36), max(a1 ** 36, a2 ** 36))
        lo += min(c1, c2); hi += max(c1, c2)
    print(f'T5b 6x6 denominator (m<={Mx}, own rationals, tail m>{Mx} not added): [{float(lo):.15f}, {float(hi):.15f}] '
          f'vs ray.py {rec["den"]}', flush=True)
    d0, d1 = map(Q, rec['den'][1:-1].split(','))
    assert d0 <= hi and lo <= d1


if __name__ == '__main__':
    which = sys.argv[1:] or ['T1', 'T2', 'T2c', 'T3']
    t0 = time.time()
    if 'T1' in which:
        T1()
    if 'T2' in which:
        for b in (Q(1, 20), Q(1, 2)):
            list(T2(b))
    if 'T2eps' in which:
        T2eps()
    if 'T4' in which:
        T4()
    if 'T5' in which:
        T5()
    if 'T2c' in which:
        for b in (Q(1, 20), Q(1, 2)):
            T2c(b)
    if 'T3' in which:
        T3()
    if 'T3big' in which:
        T3(Q(181, 100), 6, 8, 11)
    print(f'done {time.time() - t0:.0f}s')

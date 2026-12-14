"""Referee: independent exact-rational recomputation of the seed-3x3 chain (bridge -> 3x3 Temple ->
H -> e(3) -> e(5)), written from the README/tail-t25 formulas, not from finish.py/audit.py/transfer.py.

Only the JSON *data* of the author's (or the referee's rerun) files are read; every inequality step
is redone in Fractions with a different method:
  * Bessel I_nu by my own series with a geometric tail; eta, alpha=r1^12, rho, r1>=beta/6 recomputed;
  * sqrt and p/q powers by integer bisection with an exact check of the bracketing inequality;
  * log upper bounds by inverting a *lower* Taylor polynomial of exp (log y <= L if
    sum_{k<=K} L^k/k! >= y), instead of the atanh series used by the author.
Usage: python indep_chain.py DIR   (DIR = folder with the JSON files)
"""
import json, sys
from fractions import Fraction as Q
from math import isqrt, factorial

SC = 10 ** 40


def bessel(nu, x, K=80):
    """(lo, hi) of I_nu(x), x rational > 0: partial sum + tail <= next/(1-q)."""
    h = Q(x) / 2
    term = h ** nu / factorial(nu)
    s = Q(0)
    for k in range(K):
        s += term
        term = term * h * h / ((k + 1) * (k + 1 + nu))
    q = h * h / ((K + 1) * (K + 1 + nu))
    assert q < Q(1, 2)
    return s, s + term / (1 - q)


def r(n, b):
    a, A = bessel(n + 1, b)
    c, C = bessel(1, b)
    return a / C, A / c


def exp_hi(x, K=80):
    s, t = Q(0), Q(1)
    for k in range(K):
        s += t
        t = t * x / (k + 1)
    assert x / (K + 1) < Q(1, 2)
    return s + 2 * t


def sqrt_lo(x):
    x = Q(x)
    return Q(isqrt(x.numerator * SC * SC // x.denominator), SC)


def sqrt_hi(x):
    y = sqrt_lo(x) + Q(1, SC)
    assert y * y >= x
    return y


def root3_hi(x):
    """smallest k/SC with (k/SC)^3 >= x (exact check)."""
    x = Q(x)
    lo, hi = 0, SC
    while Q(hi, SC) ** 3 < x:
        hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if Q(m, SC) ** 3 >= x:
            hi = m
        else:
            lo = m
    y = Q(hi, SC)
    assert y ** 3 >= x
    return y


def log_hi(y, digits=14):
    """L with exp(L) >= y certified through a lower Taylor polynomial (L >= 0)."""
    y = Q(y)
    assert y >= 1

    def low(L):
        return sum(L ** k / factorial(k) for k in range(40))
    lo_n, hi_n = 0, 10 ** digits * 5
    assert low(Q(hi_n, 10 ** digits)) >= y
    while hi_n - lo_n > 1:
        m = (lo_n + hi_n) // 2
        if low(Q(m, 10 ** digits)) >= y:
            hi_n = m
        else:
            lo_n = m
    return Q(hi_n, 10 ** digits)


def ival(s):
    a, b = s.strip('[]').split(',')
    return Q(a), Q(b)


def caps(Z, eta):
    """S_c = sum_a p_ca^{3/2}, p_ca = sum c^i a^j z_ij / 4 (upper endpoints), then / (1-eta)^18."""
    z = [[Q(v) for v in Z[m][j]] for m in '01' for j in range(2)]   # z00 z01 z10 z11 as (lo,hi)
    out = {}
    for c in (1, -1):
        S = Q(0)
        for a in (1, -1):
            v = Q(0)
            for sgn, (lo, hi) in zip((1, a, c, a * c), z):
                v += hi if sgn > 0 else -lo
            v /= 4
            assert v > 0
            S += v * sqrt_hi(v)
        out[c] = S / (1 - eta) ** 18
    return out


def rfun_hi(A):
    assert 1 <= A < 2
    return 2 / (1 + sqrt_lo(2 / A - 1)) - 1


def e5_from(A0):
    A = A0
    for _ in range(2):
        A = root3_hi((1 + rfun_hi(A)) ** 10)      # (1+r)^{2q}, q = 5/3
    t = root3_hi(rfun_hi(A) ** 5)                 # r^q
    return 2 * log_hi(1 + t), A


def main(d):
    J = lambda f: json.load(open(f'{d}/{f}'))
    rows = [('15', '3/2', 'ref15.json', 'r15.json', None),
            ('18', '9/5', 'ref18.json', 'ray18.json', None),
            ('18x', '9/5', 'plus18.json', 'ray18.json', None),
            ('181', '181/100', 'ref181.json', 'ray181.json', None),
            ('181x', '181/100', 'plus181.json', 'ray181.json', ('top181.json', 'mass181.json')),
            ('2', '2', 'ref2.json', 'ray6.json', None)]
    for tag, bs, sf, rf, extra in rows:
        b = Q(bs)
        s, ray = J(sf), J(rf)
        assert Q(s['beta']) == b and Q(ray['beta']) == b and ray['L'] == 6
        N = s['N']
        r1lo, r1hi = r(1, b)
        assert r1lo >= b / 6                                     # r_n <= r_1^n
        # eta, my own: tau = sum_{n>N} (n+1)^2 r_n, w_min = e^{-b}/c0
        tau = sum((n + 1) ** 2 * r(n, b)[1] for n in range(N + 1, N + 61))
        n0 = N + 61
        tau += 2 * (n0 + 1) ** 2 * r(n0, b)[1]                  # term ratio <= 1/2 for n >= 12, b <= 2
        assert all(((n + 2) / Q(n + 1)) ** 2 * (b / 2) / (n + 2) <= Q(1, 2) for n in range(n0, n0 + 1))
        c0hi = 2 * bessel(1, b)[1] / b
        wmin = 1 / exp_hi(b) / c0hi
        eta = tau / (wmin - tau)
        assert eta <= Q(s['eta_hi']), (tag, float(eta), s['eta_hi'])
        etaU = Q(s['eta_hi'])                                    # author's (larger) value used below
        # bridge caps
        br = J('bridge_' + bs.replace('/', '_') + '.json')
        cp = caps(br['Z'], etaU)
        assert cp[1] <= Q(s['evenN_hi']) and cp[-1] <= Q(s['oddN_hi']), tag
        even, odd = Q(s['evenN_hi']), Q(s['oddN_hi'])
        H = Q(0)
        Us = []
        for m in '01':
            x = s[m]
            mlo, mhi = ival(x['mu'])
            V = Q(x['var_hi'])
            if extra:                                            # recompute the collect merge
                top, mass = J(extra[0]), J(extra[1])
                assert top[m]['mu'] == mass[m]['mu'] == x['mu']
                rho = Q(mass['rho_hi'])
                rho_true = max(r(2, b)[1] / r1lo ** 2, r1hi ** 2)
                assert rho >= rho_true and rho < 1, (rho, rho_true)
                alpha = r1hi ** 12
                t_old, v_old = Q(top[m]['tail_hi']), Q(top[m]['var_hi'])
                t_new = rho * t_old + (1 - rho) * alpha * Q(mass[m]['mass_hi'])
                V_me = v_old - t_old + t_new
                assert V_me <= V * (1 + Q(1, 10 ** 12)), (V_me, V)
                V = max(V, V_me)
            X = even - mlo ** 2 - Q(x['chargedN_lo'])
            nu = sqrt_hi(X)
            assert mlo > nu
            L = mhi + V / (mlo - nu)
            U = (L ** 6 + X ** 3 + 2 * odd ** 3) * (1 + etaU) ** 54
            assert U <= Q(x['Z_hi']) * (1 + Q(1, 10 ** 13)), (tag, m, float(U), x['Z_hi'])
            Us.append(U)
            H += U * U / 2
        M = Q(ray['mu_lo'])
        e3 = 2 * log_hi(H / M ** 3)
        line = f'{tag:5s} beta={bs:8s} eta<={float(eta):.3e} H<={float(H):.12f} M={float(M):.12f} e3<={float(e3):.12f}'
        if H * H / M ** 6 < 2 and e3 <= Q(67, 1000):
            e5, A2 = e5_from(H * H / M ** 6)
            line += f' e5<={float(e5):.12f} (A2={float(A2):.6f})'
        else:
            line += ' e5: not applicable (e3 > 0.067 or A >= 2)'
        print(line, flush=True)


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '../seed-3x3')

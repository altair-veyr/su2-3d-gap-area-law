"""Rigorous lower bounds for the top eigenvalues lambda_0(T_m), m = 0, 1, of the normalized
Wilson transfer matrix on the 4x4 slice at beta = 3/2, from product (Jastrow) trial states.

T_m and Tt_m = W_m^{1/2} D W_m^{1/2} have the same nonzero spectrum.  For v = W_m^{-1/2} g,
    <v, Tt_m v> = <g, D g> = sum_s d_s <phi_s, g>^2  >=  sum_{s in S} d_s E_g[phi_s]^2,
    <v, v>      = <g, W_m^{-1} g> = int prod_p g_p(U_p)^2 / w_p(U_p) dU   (2D torus formula),
with g = prod_p g_p(U_p), g_p = sum_{k<=K} gamma_k chi_k (and g_p(-U) on the twisted face when
m = 1).  The numerator is a sum of non-negative terms, truncated to the neutral spin networks
with E <= Ec (a lower bound); the denominator is evaluated exactly up to a rigorous tail.
Hence lambda_0(T_m) >= mu_m := num/den.  No magnetic truncation enters (g is finite).
Used for: Z444 >= mu_0^4, P444 >= (mu_0^4 + mu_1^4)/2, P442 >= (mu_0^2 + mu_1^2)/2.
"""
import sys, os, json, time, math
from fractions import Fraction
import numpy as np
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lattice import Torus
from spinnet import enumerate_states, canonical
from amplitudes import single, Multiplier
from bessel import r_ratio, c0
from su2exact import adm
from ivl import I, isum, from_frac_pair, frac_hi

BETA = Fraction(os.environ.get('BETA', '3/2'))
TAG = os.environ.get('TAG', 'b' + str(BETA).replace('/', '_'))
OUT = os.environ.get('OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out'))
T = Torus(4, 4)


def sq(x):
    if x.lo >= 0:
        return x * x
    if x.hi <= 0:
        return (-x) * (-x)
    m = max(-x.lo, x.hi)
    return I(0.0, (I(m) * I(m)).hi)


def orbits(Ec):
    st = enumerate_states(T, Ec, sector=0)
    cnt = Counter(canonical(T, s) for s in st)
    return sorted(cnt.items()), len(st)


def denominator(gamma, twisted, Mextra=14):
    """Upper/lower bound of int prod_p g_p^2/w_p on the 4x4 torus (interval)."""
    K = len(gamma) - 1
    G = [sum((gamma[k] * gamma[l] for k in range(K + 1) for l in range(K + 1) if adm(k, l, j)),
             Fraction(0)) for j in range(2 * K + 1)]
    c0i = from_frac_pair(c0(BETA))
    Mmax = 2 * K + Mextra
    r = [from_frac_pair(r_ratio(n, BETA)) for n in range(Mmax + 2 * K + 2)]
    b = [c0i * c0i * ((-1) ** n * (n + 1)) * r[n] for n in range(Mmax + 2 * K + 2)]
    terms = []
    for m in range(Mmax + 1):
        hm = isum(I(G[j]) * b[n] for j in range(2 * K + 1) for n in range(len(b))
                  if adm(j, n, m))
        x = hm / (m + 1)
        t = x ** T.F
        if twisted and m % 2:
            t = -t
        terms.append(t)
    # tail m > Mmax: |h(m)| <= sum_j |G_j| sum_{n=m-j}^{m+j} |b_n|, |b_n| <= c0^2 (n+1) r_1^n
    sG = sum(abs(g) for g in G)
    assert r_ratio(1, BETA)[0] >= BETA / 6
    r1 = Fraction(r[1].hi)
    c02 = c0(BETA)[1] ** 2
    m = Mmax + 1
    bound = sG * (2 * K + 1) * c02 * (m + 2 * K + 1) * r1 ** (m - 2 * K) / (m + 1)
    assert 0 < r1 < 1 and r1 ** T.F <= Fraction(1, 2)
    tail = frac_hi(2 * bound ** T.F)
    return isum(terms) + I(-tail, tail)


def numerator(gamma, orb, twisted):
    F = Multiplier([I(Fraction(g)) for g in gamma])
    rr = {}
    acc = []
    for (labels, xs), size in orb:
        ev, od = single(T, (labels, xs), F)
        e = ev - od if twisted else ev + od
        d = I(1.0)
        for n in labels:
            if n not in rr:
                rr[n] = from_frac_pair(r_ratio(n, BETA))
            d = d * rr[n]
        acc.append(I(size) * d * sq(e))
    return isum(acc)


def quotient(gamma, orb, twisted):
    num = numerator(gamma, orb, twisted)
    den = denominator(gamma, twisted)
    return num / den, num, den


def optimize(orb, twisted, K, start):
    from scipy.optimize import minimize

    def f(p):
        gam = [Fraction(1)] + [Fraction(float(x)).limit_denominator(10 ** 9) for x in p]
        q, _, _ = quotient(gam, orb, twisted)
        return -q.mid()
    res = minimize(f, start, method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-13, maxiter=1500))
    return res.x, -res.fun


def main():
    Kg = int(os.environ.get('KG', 3))
    Eopt = int(os.environ.get('EOPT', 8))
    Ec = int(os.environ.get('EC', 12))
    t0 = time.time()
    orb_small, ns = orbits(Eopt)
    print(f'optimization set: E<={Eopt}, {ns} states, {len(orb_small)} orbits', flush=True)
    out = {'beta': str(BETA), 'K': Kg, 'Eopt': Eopt, 'Ec': Ec}
    best = {}
    for m in (0, 1):
        # start from the character coefficients of w itself, (k+1) r_k
        start = [float((k + 1) * r_ratio(k, BETA)[0]) for k in range(1, Kg + 1)]
        p, val = optimize(orb_small, m == 1, Kg, start)
        p, val = optimize(orb_small, m == 1, Kg, list(p))   # restart
        gam = [Fraction(1)] + [Fraction(float(x)).limit_denominator(10 ** 6) for x in p]
        best[m] = gam
        print(f'm={m} optimized gamma {[float(g) for g in gam]} quotient(E<={Eopt}) {val:.10f}', flush=True)
    orb, ns = orbits(Ec)
    print(f'final set: E<={Ec}, {ns} states, {len(orb)} orbits ({time.time() - t0:.0f}s)', flush=True)
    for m in (0, 1):
        q, num, den = quotient(best[m], orb, m == 1)
        out[f'm{m}'] = dict(gamma=[str(g) for g in best[m]], mu=[q.lo, q.hi], num=[num.lo, num.hi],
                            den=[den.lo, den.hi])
        print(f'm={m}: lambda0(T_{m}) >= mu = {q.lo:.12f}  (num {num.fmt(12)}, den {den.fmt(12)})',
              flush=True)
    mu0, mu1 = out['m0']['mu'][0], out['m1']['mu'][0]
    lz = 4 * math.log(mu0)
    print(f'log Z444 >= 4 log mu0 ~ {lz:.6f} (float log; rigorous rounding in chain.py)')
    out['time_s'] = time.time() - t0
    with open(os.path.join(OUT, f'fourbyfour_{TAG}_K{Kg}_E{Ec}.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()

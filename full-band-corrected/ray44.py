#!/usr/bin/env python3
"""Rayleigh lower bounds for lambda_0(T_m) on the 4x4 slice, valid on a whole interval of beta.

For a FIXED product trial state g = prod_p g_p(U_p), g_p = sum_k gamma_k chi_k (gamma from out/fourbyfour_*.json,
optimized at an anchor beta_0), and for EVERY beta > 0 (see code/fourbyfour.py for the pointwise statement):
    lambda_0(T_m; beta) >= num(beta)/den(beta),
    num(beta) = sum_{s, E<=Ec} d_s(beta) E_g[phi_s]^2,   d_s(beta) = prod_l r_{n_l}(beta),   E_g[phi_s] independent of beta,
    den(beta) = int prod_p g_p^2 / w_{beta,p} dU = c0(beta)^16 int G exp(-beta S_m) dHaar.
Facts used on a piece [s, s'] (README section 3):
  * num is non-decreasing in beta, because r_n(beta) = I_{n+1}(beta)/I_1(beta) is non-decreasing (RFB correction: R_nu = I_{nu+1}/I_nu satisfies R_nu' >= 0 by the Riccati equation with Amos' LOWER bound
    (nu+3/2 under the root) and UPPER bound (nu+1/2 under the root, i.e. the positive root of 1-(2nu+1)R/beta-R^2); the direction in the original comment was reversed);
    the denominator tail of fourbyfour.denominator is rounded upward in rationals (RSR/RFB);
  * den is log-convex in beta (product of two log-convex functions), hence den <= max(den(s), den(s')) on [s, s'].
So  lambda_0(T_m; beta) >= num(s)^- / max(den(s)^+, den(s')^+)   for every beta in [s, s'].
Step 1 (this file run as a script):  python ray44.py prep TAG     -> out/ray44_TAG.json  (beta-independent squares)
                                     python ray44.py interp BETA  -> out/ray44_iBETA.json (interpolated trial state)
Step 2 (imported by cells_ff.py):    mu_piece(data, m, s, s2)
"""
import sys, os, json
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'code'))
import fourbyfour as fb
from amplitudes import single, Multiplier
from bessel import r_ratio
from ivl import I, isum, from_frac_pair

OUT = os.path.join(HERE, 'out')
import functools
fb.r_ratio = functools.lru_cache(maxsize=None)(r_ratio)     # same function, cached (speed only)


def prep_gamma(name, beta, gammas, Ec=12):
    """Beta-independent squares E_g[phi_s]^2 for the trial states gammas[m], m = 0, 1; written to out/ray44_NAME.json."""
    orb, ns = fb.orbits(Ec)
    res = {'anchor_beta': str(beta), 'Ec': Ec, 'states': ns}
    for m in (0, 1):
        gamma = [Fraction(g) for g in gammas[m]]
        F = Multiplier([I(g) for g in gamma])
        rows = []
        for (labels, xs), size in orb:
            ev, od = single(fb.T, (labels, xs), F)
            e = ev - od if m == 1 else ev + od
            rows.append([list(labels), size, fb.sq(e).lo])     # lower endpoint of E_g[phi_s]^2 (>= 0)
        res[f'm{m}'] = {'gamma': [str(g) for g in gamma], 'rows': rows}
    with open(os.path.join(OUT, f'ray44_{name}.json'), 'w') as fh:
        json.dump(res, fh)
    return res


def prep(tag, Ec=12, Kg=6):
    """Trial states optimized by code/fourbyfour.py at the anchor beta (out/fourbyfour_TAG_*.json)."""
    src = json.load(open(os.path.join(OUT, f'fourbyfour_{tag}_K{Kg}_E{Ec}.json')))
    res = prep_gamma(tag, src['beta'], [src['m0']['gamma'], src['m1']['gamma']], Ec)
    # self-check: reproduce the pointwise quotient of fourbyfour.py at the anchor beta
    for m in (0, 1):
        b = Fraction(src['beta'])
        q = mu_piece(res, m, b, b)
        print(f'{tag} m={m}: mu(anchor) >= {q:.12f}   fourbyfour.py: {src[f"m{m}"]["mu"][0]:.12f}', flush=True)


def interp(beta, Ec=12, Kg=6):
    """Trial state at beta by LINEAR INTERPOLATION of the optimized gammas of the two neighbouring anchors.
    Any gamma gives a valid lower bound; interpolation only keeps it close to optimal."""
    import glob
    beta = Fraction(beta)
    anch = {}
    for f in glob.glob(os.path.join(OUT, f'fourbyfour_b*_K{Kg}_E{Ec}.json')):
        d = json.load(open(f))
        anch[Fraction(d['beta'])] = d
    lo = max(b for b in anch if b <= beta)
    hi = min(b for b in anch if b >= beta)
    assert lo < beta < hi
    t = (beta - lo) / (hi - lo)
    gammas = []
    for m in (0, 1):
        ga = [Fraction(g) for g in anch[lo][f'm{m}']['gamma']]
        gb = [Fraction(g) for g in anch[hi][f'm{m}']['gamma']]
        gammas.append([(x + t * (y - x)).limit_denominator(10 ** 6) for x, y in zip(ga, gb)])
    name = 'i%.4f' % float(beta)
    res = prep_gamma(name, beta, gammas, Ec)
    print(f'{name}: mu_0({float(beta)}) >= {mu_piece(res, 0, beta, beta):.12f}  mu_1 >= {mu_piece(res, 1, beta, beta):.12f}', flush=True)


_rr, _den = {}, {}


def rr(n, beta):
    if (n, beta) not in _rr:
        _rr[(n, beta)] = from_frac_pair(r_ratio(n, beta))
    return _rr[(n, beta)]


def num_lo(data, m, beta):
    acc = []
    for labels, size, e2 in data[f'm{m}']['rows']:
        d = I(1.0)
        for n in labels:
            if n:
                d = d * rr(n, beta)
        acc.append(I(float(size)) * d * I(e2))
    return isum(acc).lo


def den_hi(data, m, beta):
    key = (data['anchor_beta'], m, beta)
    if key not in _den:
        fb.BETA = Fraction(beta)                       # fourbyfour.denominator reads the module-level BETA
        gamma = [Fraction(g) for g in data[f'm{m}']['gamma']]
        d = fb.denominator(gamma, m == 1)
        assert d.lo > 0
        _den[key] = d.hi
    return _den[key]


def mu_piece(data, m, s, s2):
    """Lower bound of lambda_0(T_m; beta), valid for every beta in [s, s2]."""
    n = num_lo(data, m, s)
    d = max(den_hi(data, m, s), den_hi(data, m, s2))
    return (I(n) / I(d)).lo


if __name__ == '__main__':
    if sys.argv[1] == 'prep':
        for tag in sys.argv[2:]:
            prep(tag)
    elif sys.argv[1] == 'interp':
        for b in sys.argv[2:]:
            interp(b)

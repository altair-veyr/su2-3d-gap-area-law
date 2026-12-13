"""Validate the two-insertion matrix elements <s|F|t> = sum kappa E_F[psi_J] (amplitudes.product
+ amplitudes.single) against finite-group Haar integration."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from ref import binary_icosahedral, binary_tetrahedral, char
from refnet import psi_eval, plaq_hol, haar_points
from lattice import Torus
from spinnet import enumerate_states
from amplitudes import single, Multiplier, product
from su2exact import sd_interval
from ivl import I, isum

def pair(T, s, t, F, memo):
    tot0, tot1 = [], []
    for J, xs, kap in product(T, s, t):
        key = (J, xs)
        if key not in memo:
            memo[key] = single(T, key, F)
        ev, od = memo[key]
        k = I(*sd_interval(kap))
        tot0.append(k * (ev + od)); tot1.append(k * (ev - od))
    return isum(tot0), isum(tot1)

def run(T, G, K, deg, Emax, rng):
    f = np.abs(rng.normal(size=K + 1))
    F = Multiplier([I(float(c)) for c in f])
    U, tot = next(haar_points(T, G, chunk=10**8))
    Fp = [sum(f[k] * char(k, plaq_hol(T, U, p)) for k in range(K + 1)) for p in range(T.F)]
    Ftw = [sum(f[k] * (-1) ** k * char(k, plaq_hol(T, U, p)) for k in range(K + 1)) for p in range(T.F)]
    W0 = np.prod(Fp, axis=0)
    W1 = Ftw[0] * np.prod(Fp[1:], axis=0) if T.F > 1 else Ftw[0]
    st = [s for s in enumerate_states(T, Emax)]
    vals = {s: psi_eval(T, s[0], s[1], U) for s in st}
    memo = {}
    n, worst = 0, 0
    for s, t in itertools.combinations_with_replacement(st, 2):
        if any(s[0][l] + t[0][l] + 2 * K > deg for l in range(T.E)):
            continue
        r0 = (vals[s] * vals[t] * W0).mean().real
        r1 = (vals[s] * vals[t] * W1).mean().real
        e0, e1 = pair(T, s, t, F, memo)
        for r, e in ((r0, e0), (r1, e1)):
            worst = max(worst, abs(r - e.mid()))
            assert e.lo - 1e-9 <= r <= e.hi + 1e-9, (s, t, r, e)
        n += 1
    return n, worst

if __name__ == '__main__':
    rng = np.random.default_rng(12)
    print('1x1 (2I):', run(Torus(1, 1), binary_icosahedral(), 2, 11, 6, rng))
    print('2x1 (2T):', run(Torus(2, 1), binary_tetrahedral(), 1, 5, 4, rng))

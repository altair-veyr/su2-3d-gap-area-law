"""Validate amplitudes.single (exact 6j formula + interval arithmetic) against Haar integration
through finite subgroups (2I on the 1x1 torus, 2T on 2x1) in floating point."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from ref import binary_icosahedral, binary_tetrahedral, char
from refnet import psi_eval, plaq_hol, haar_points
from lattice import Torus
from spinnet import enumerate_states
from amplitudes import single, Multiplier
from ivl import I

def run(T, G, K, deg, Emax, rng):
    f = rng.normal(size=K + 1)
    F = Multiplier([I(float(c)) for c in f])
    U, tot = next(haar_points(T, G, chunk=10**8))
    Fp = [sum(f[k] * char(k, plaq_hol(T, U, p)) for k in range(K + 1)) for p in range(T.F)]
    Ftw = [sum(f[k] * (-1) ** k * char(k, plaq_hol(T, U, p)) for k in range(K + 1)) for p in range(T.F)]
    W0 = np.prod(Fp, axis=0)
    W1 = Ftw[0] * np.prod(Fp[1:], axis=0) if T.F > 1 else Ftw[0]
    worst, n = 0.0, 0
    for psi in enumerate_states(T, Emax):
        lab = psi[0]
        if any(lab[l] + 2 * K > deg for l in range(T.E)):
            continue
        P = psi_eval(T, psi[0], psi[1], U)
        r0 = (P * W0).mean().real
        r1 = (P * W1).mean().real
        ev, od = single(T, psi, F)
        e0, e1 = ev + od, ev - od
        for r, e in ((r0, e0), (r1, e1)):
            worst = max(worst, abs(r - e.mid()))
            assert e.lo - 1e-9 <= r <= e.hi + 1e-9, (psi, r, e)
        n += 1
    return n, worst

if __name__ == '__main__':
    rng = np.random.default_rng(11)
    print('1x1 (2I):', run(Torus(1, 1), binary_icosahedral(), 3, 11, 10, rng))
    print('2x1 (2T):', run(Torus(2, 1), binary_tetrahedral(), 2, 5, 8, rng))
    print('2x1 (2T) K=1:', run(Torus(2, 1), binary_tetrahedral(), 1, 5, 8, rng))

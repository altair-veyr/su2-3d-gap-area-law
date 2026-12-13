"""Exact check of amplitudes.single on the 2x2 torus (all four corner faces distinct) using
the quaternion group Q8, which integrates exactly every D^n with n <= 3 (doubled):
states with link labels <= 1 and plaquette labels k <= 1 (per-link degree <= 3), both twists."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from ref import quaternion_q8, char, rep
from refnet import psi_eval, plaq_hol, haar_points
from lattice import Torus
from spinnet import enumerate_states
from amplitudes import single, Multiplier
from ivl import I

T = Torus(2, 2)
G = quaternion_q8()
for n in (1, 2, 3):
    assert np.abs(rep(n, G).mean(axis=0)).max() < 1e-12
U, tot = next(haar_points(T, G, chunk=10**8))
rng = np.random.default_rng(7)
n_ok, worst = 0, 0.0
chi1 = [char(1, plaq_hol(T, U, p)) for p in range(T.F)]
trials = []
for trial in range(3):
    f = rng.normal(size=2)
    F = Multiplier([I(float(c)) for c in f])
    Fp = [f[0] + f[1] * chi1[p] for p in range(T.F)]
    Ft0 = f[0] - f[1] * chi1[0]
    trials.append((F, np.prod(Fp, axis=0), Ft0 * np.prod(Fp[1:], axis=0)))
for psi in enumerate_states(T, 8):
    if max(psi[0]) > 1:
        continue
    P = psi_eval(T, psi[0], psi[1], U)
    for F, W0, W1 in trials:
        ev, od = single(T, psi, F)
        for r, e in (((P * W0).mean().real, ev + od), ((P * W1).mean().real, ev - od)):
            worst = max(worst, abs(r - e.mid()))
            assert e.lo - 1e-10 <= r <= e.hi + 1e-10, (psi, r, e)
            n_ok += 1
    print(psi, 'ok', flush=True)
print('2x2 (Q8): checks', n_ok, 'max abs deviation', worst)

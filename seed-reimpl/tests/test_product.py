"""Pointwise check of the product decomposition psi_s psi_t = sum kappa psi_{J,x} (9j formula)
at random SU(2) link variables on 1x1, 2x1 and 2x2 tori."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from ref import random_su2
from refnet import psi_eval
from lattice import Torus
from spinnet import enumerate_states
from amplitudes import product
from su2exact import sd_value

rng = np.random.default_rng(5)
total = 0
for (L1, L2, Emax) in [(1, 1, 6), (2, 1, 6), (2, 2, 4)]:
    T = Torus(L1, L2)
    st = enumerate_states(T, Emax)
    U = random_su2(rng, 5 * T.E).reshape(5, T.E, 2, 2)
    vals = {s: psi_eval(T, s[0], s[1], U) for s in st}
    n = 0
    for s, t in itertools.combinations_with_replacement(st, 2):
        if sum(s[0]) + sum(t[0]) > 8:
            continue
        rhs = sum(sd_value(k) * psi_eval(T, J, xs, U) for J, xs, k in product(T, s, t))
        assert np.allclose(vals[s] * vals[t], rhs, atol=1e-9), (s, t)
        n += 1
    print(f'{L1}x{L2}: {n} pairs ok')
    total += n
print('total', total)

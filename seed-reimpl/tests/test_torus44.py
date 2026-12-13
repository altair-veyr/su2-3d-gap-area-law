"""Check amplitudes.single on the 4x4 torus against the closed 2D gluing formula
int prod_p h_p(U_p) = sum_m prod_p hhat_p(m)/(m+1) for states that are products of plaquette
characters on link-disjoint plaquettes (vacuum, one plaquette, two distant plaquettes)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fractions import Fraction as Q
from lattice import Torus
from amplitudes import single, Multiplier
from su2exact import adm
from ivl import I

T = Torus(4, 4)
gam = [Q(1), Q(7, 10), Q(1, 4), Q(1, 16), Q(1, 90)]
K = len(gam) - 1
F = Multiplier([I(g) for g in gam])

def times_chi(coeffs, n):
    out = {}
    for k, c in enumerate(coeffs):
        for m in range(abs(k - n), k + n + 1, 2):
            out[m] = out.get(m, 0) + c
    return out

def glue(special, twisted=False):
    """special: dict face -> coefficient dict; other faces gamma."""
    tot = Q(0)
    for m in range(0, K + 6):
        prod = Q(1)
        for f in range(T.F):
            c = special[f].get(m, 0) if f in special else (gam[m] if m <= K else 0)
            if twisted and f == 0:
                # the twist acts on the weight g only: g(-U) chi_1(U) -> (-1)^(m+1) on special faces
                c = c * (-1) ** (m + (1 if f in special else 0))
            prod *= Q(c) / (m + 1)
        tot += prod
    return tot

def plaq_state(faces, n=1):
    lab = [0] * T.E
    for f in faces:
        for l, s in T.boundary[f]:
            lab[l] = n
    xs = []
    for v in range(T.V):
        E, N, W, S = (lab[l] for l in T.legs[v])
        # corner of a single plaquette loop: legs (E,N) at SW corner etc. -> x = n if E,N both n or W,S...
        xs.append(None)
    return lab

from spinnet import vertex_options
import itertools
ok = 0
for faces in ([], [5], [0, 10]):
    lab = plaq_state(faces)
    # the product of plaquette characters is one specific intertwiner combination; sum over all
    # intertwiner choices weighted by the overlap is hard, so instead compare E over the unique
    # admissible choice when it is unique
    opts = [vertex_options(*(lab[l] for l in T.legs[v])) for v in range(T.V)]
    assert all(len(o) == 1 for o in opts), opts
    xs = tuple(o[0] for o in opts)
    ev, od = single(T, (tuple(lab), xs), F)
    special = {f: times_chi(gam, 1) for f in faces}
    sign = None
    for tw in (False, True):
        exact = glue(special, tw)
        e = ev - od if tw else ev + od
        if sign is None:
            sign = 1 if e.mid() * float(exact) > 0 else -1   # basis-vector sign convention
        e = e * sign
        assert e.lo - 1e-14 <= float(exact) <= e.hi + 1e-14, (faces, tw, e, float(exact))
        print(faces, tw, float(exact), e)
        ok += 1
print('ok', ok)

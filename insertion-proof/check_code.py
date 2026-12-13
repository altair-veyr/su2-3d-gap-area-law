"""End-to-end check of seed-reimpl/amplitudes.single against an independent evaluation of the
PROVED formula (README Theorem A, sign sigma' = prod_v (-1)^{(nW+nS+x)/2}) for large labels.

The reference value is a plain sum over all face labelings k_p <= K (depth-first, no "region"
shortcut, no numpy tables), evaluated with 60-digit decimal arithmetic from exact (S, D) pairs;
it must lie inside the float interval returned by amplitudes.single, for both twists.
States: spin networks (J, x) produced by amplitudes.product from pairs of E = 8 states on the
2x2 torus (labels J up to 16), with K = 20 or 24 (the range of W_N^2, N = 10, 12);
plus 1x1 and 2x1 tori with K = 20 and a few 4x4 states with K = 6.
Label: [N] high precision (60 digits) for the reference sum; the 6j values are exact.
Usage: ../.venv/bin/python check_code.py [NSTATES] [SEED]
"""
import sys, os, random, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'seed-reimpl'))
from decimal import Decimal, getcontext
from fractions import Fraction
from lattice import Torus
from spinnet import enumerate_states
from amplitudes import single, product, Multiplier
from su2exact import sixj, adm
from ivl import I

getcontext().prec = 60
NST = int(sys.argv[1]) if len(sys.argv) > 1 else 12
rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
_c6 = {}


def dec6(*lab):
    if lab not in _c6:
        S, D = sixj(*lab)
        _c6[lab] = (Decimal(S.numerator) / Decimal(S.denominator)) * (
            Decimal(D.numerator) / Decimal(D.denominator)).sqrt()
    return _c6[lab]


def reference(T, psi, f, twist_face=0):
    """(untwisted, twisted) values of int psi prod_p F_p(U_p) by the proved formula."""
    labels, xs = psi
    K = len(f) - 1
    fd = [Decimal(x) for x in f]
    pre = Decimal(1)
    sign = 1
    sign_code = 1                      # sigma of amplitudes.prefactor
    for n in labels:
        pre *= n + 1
    for v in range(T.V):
        nE, nN, nW, nS = (labels[l] for l in T.legs[v])
        pre *= xs[v] + 1
        if ((nW + nS + xs[v]) // 2) % 2:
            sign = -sign
        if ((nE + nN - xs[v]) // 2) % 2:
            sign_code = -sign_code
    pre = pre.sqrt() * sign
    # links checkable once face f is assigned
    chk = [[] for _ in range(T.F)]
    for l in range(T.E):
        p, q = T.link_faces[l]
        chk[max(p, q)].append((l, p, q))
    k = [0] * T.F
    tot = [Decimal(0), Decimal(0)]

    def rec(fc):
        if fc == T.F:
            val = Decimal(1)
            for v in range(T.V):
                nE, nN, nW, nS = (labels[l] for l in T.legs[v])
                kNE, kNW, kSW, kSE = (k[p] for p in T.corners[v])
                val *= dec6(nE, nN, xs[v], kNW, kSE, kNE) * dec6(nW, nS, xs[v], kSE, kNW, kSW)
                if not val:
                    return
            for p in range(T.F):
                val *= fd[k[p]]
            tot[0] += val
            tot[1] += -val if k[twist_face] % 2 else val
            return
        for kk in range(K + 1):
            k[fc] = kk
            if all(adm(labels[l], k[p], k[q]) for l, p, q in chk[fc]):
                rec(fc + 1)

    rec(0)
    # Proposition 3.6: sigma = sigma' (-1)^E, and the integral vanishes when E is odd
    assert sign_code == sign * (-1) ** (sum(labels) % 2)
    assert sign_code == sign or (tot[0] == 0 and tot[1] == 0)
    return pre * tot[0], pre * tot[1]


def compare(T, psi, f):
    F = Multiplier([I(x) for x in f])
    ev, od = single(T, psi, F)
    r0, r1 = reference(T, psi, f)
    out = 0.0
    for r, e in ((r0, ev + od), (r1, ev - od)):
        lo, hi = Decimal(e.lo), Decimal(e.hi)
        assert lo - Decimal('1e-45') <= r <= hi + Decimal('1e-45'), (psi, r, e.lo, e.hi)
        out = max(out, float(hi - lo))
    return out, float(r0), float(r1)


def dyadic(K):
    return [1.0] + [rnd.randint(-1024, 1024) / 1024.0 / (1 + k) for k in range(1, K + 1)]


if __name__ == '__main__':
    t0 = time.time()
    # --- 2x2, large J from products of E = 8 states
    T = Torus(2, 2)
    st8 = [s for s in enumerate_states(T, 8, sector=0, Emin=8)]     # neutral sector, E = 8
    cands = []
    for n in (4, 8, 12, 16):                # one-plaquette loops with large link label n
        lab = [0] * T.E
        for l, sg in T.boundary[3]:
            lab[l] = n
        for xs in ((n, n, n, n), (0, n, n, 0)):
            if all(xs[v] in __import__('spinnet').vertex_options(*(lab[l] for l in T.legs[v]))
                   for v in range(T.V)):
                cands.append((tuple(lab), xs))
    for n in (2, 6):                        # all eight links equal: every x_v in {0,2,..,2n}
        cands.append(((n,) * 8, (2 * n, 0, n if n % 2 == 0 else n + 1, 2)))
    while len(cands) < NST:
        s, t = rnd.choice(st8), rnd.choice(st8)
        outs = [(J, xs) for J, xs, kap in product(T, s, t) if kap[0] != 0]
        if not outs:
            continue
        outs.sort(key=lambda o: -sum(o[0]))
        cands.append(outs[0])               # the top-energy component (E = 16)
        cands.append(rnd.choice(outs))
    wmax, nz, n = 0.0, 0, 0
    for i, psi in enumerate(cands[:NST]):
        K = 24 if i % 4 == 3 else 20
        wd, r0, r1 = compare(T, psi, dyadic(K))
        wmax = max(wmax, wd)
        nz += (r0 != 0.0)
        n += 1
        print('  2x2 K=%d E=%d maxJ=%d %s  value %.6e / %.6e  width %.1e' % (
            K, sum(psi[0]), max(psi[0]), psi, r0, r1, wd), flush=True)
    print('2x2: %d states (K = 20/24), %d with nonzero value, max interval width %.2e  [%.0f s]'
          % (n, nz, wmax, time.time() - t0), flush=True)
    # --- degenerate tori 1x1 and 2x1 (same face on both sides of a link), K = 20
    for (L1, L2, Emax) in ((1, 1, 24), (2, 1, 10)):
        T = Torus(L1, L2)
        st = enumerate_states(T, Emax)
        rnd.shuffle(st)
        st = st[:3 * NST]
        nz = 0
        wmax = 0.0
        for psi in st:
            wd, r0, r1 = compare(T, psi, dyadic(20))
            wmax = max(wmax, wd)
            nz += (r0 != 0.0)
        print('%dx%d: %d states E <= %d (K = 20), %d nonzero, max width %.2e'
              % (L1, L2, len(st), Emax, nz, wmax), flush=True)
    # --- odd total energy: both the code and the proved formula must vanish (sigma vs sigma')
    T = Torus(1, 1)
    odd = [s for s in enumerate_states(T, 9) if sum(s[0]) % 2]
    for psi in odd:
        wd, r0, r1 = compare(T, psi, dyadic(8))
        assert r0 == 0.0 and r1 == 0.0 and wd < 1e-300
    print('1x1: %d states with odd E: code and proved formula both give exactly 0' % len(odd))
    # --- 4x4, K = 6 (the range of the product trial state), plaquette-type states only
    T = Torus(4, 4)
    def plaq(faces, n):
        lab = [0] * T.E
        for fc in faces:
            for l, s in T.boundary[fc]:
                lab[l] = n
        xs = []
        for v in range(T.V):
            nE, nN, nW, nS = (lab[l] for l in T.legs[v])
            xs.append(max(abs(nE - nN), abs(nW - nS)))
        return tuple(lab), tuple(xs)
    for faces, nn in (((), 0), ((5,), 1), ((5,), 3), ((0, 10), 2)):
        psi = plaq(faces, nn)
        wd, r0, r1 = compare(T, psi, dyadic(6))
        print('4x4: plaquette state faces=%s n=%d  value %.6e / %.6e  width %.1e'
              % (faces, nn, r0, r1, wd), flush=True)
    print('ALL CODE CHECKS PASSED  [%.0f s]' % (time.time() - t0))

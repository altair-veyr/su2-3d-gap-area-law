"""Exact-arithmetic checks (Fractions only; label: exact computer verification on the listed
samples) that the objects used by seed-reimpl coincide with the ones of the proof in README.md.

 (1) 6j: tetrahedral contraction of four 3j symbols (definition (2.7) of the README) equals
     su2exact.sixj (Racah's formula used by the code): all labels <= B6 and a random sample
     with labels up to KBIG.
 (2) Vertex lemma for large labels: the contraction A_v of the six 3j symbols produced by the
     Haar integration (README (3.4)) equals (-1)^{(nW+nS+x)/2} sqrt(x+1) 6j 6j with the code's
     (S, D) pairs: all small cases and a random sample with n <= NBIG, k <= KBIG.
 (3) 9j: contraction of six 3j symbols (definition (2.9)) equals su2exact.ninej, random sample
     with the label ranges of the product formula; {y y 0; z z 0; x x 0} = 1/sqrt((x+1)(y+1)(z+1)).
Every 3j is Delta * sqrt(prod (j+m)!(j-m)!) * R with R rational (exact3j.py); in a closed
contraction the factorial square roots pair up, so the comparison is between rationals.
Usage: ../.venv/bin/python check_exact.py [NSAMPLE] [SEED]
"""
import sys, os, itertools, random, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'seed-reimpl'))
from fractions import Fraction
import su2exact
from exact3j import threej_R, tri2, w, adm

NS = int(sys.argv[1]) if len(sys.argv) > 1 else 60
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 2026
NBIG, KBIG = 16, 24
rnd = random.Random(SEED)


def ms(n):
    return range(-n, n + 1, 2)


# ---------------------------------------------------------------- (1) 6j
def tet(j1, j2, j3, l1, l2, l3):
    """Rational T with  sum_{all m} (-1)^{sum_i (l_i+mu_i)} (j1 j2 j3; m1 m2 m3)
       (j1 l2 l3; m1 mu2 -mu3)(l1 j2 l3; -mu1 m2 mu3)(l1 l2 j3; mu1 -mu2 m3)
       = Delta(j1j2j3) Delta(j1l2l3) Delta(l1j2l3) Delta(l1l2j3) * T."""
    tot = Fraction(0)
    for m1 in ms(j1):
        for m2 in ms(j2):
            m3 = -m1 - m2
            if abs(m3) > j3:
                continue
            r0 = threej_R(j1, j2, j3, m1, m2, m3)
            if r0 == 0:
                continue
            w0 = w(j1, m1) * w(j2, m2) * w(j3, m3)
            for mu1 in ms(l1):
                mu3 = mu1 - m2            # second symbol: -mu1 + m2 + mu3 = 0
                mu2 = mu1 + m3            # third symbol:   mu1 - mu2 + m3 = 0
                if abs(mu3) > l3 or abs(mu2) > l2:
                    continue
                r = (threej_R(j1, l2, l3, m1, mu2, -mu3) * threej_R(l1, j2, l3, -mu1, m2, mu3)
                     * threej_R(l1, l2, j3, mu1, -mu2, m3))
                if r == 0:
                    continue
                sign = (-1) ** ((l1 + l2 + l3 + mu1 + mu2 + mu3) // 2)
                tot += sign * r0 * r * w0 * w(l1, mu1) * w(l2, mu2) * w(l3, mu3)
    return tot


def check_6j(B6=5):
    n = 0
    def one(j1, j2, j3, l1, l2, l3):
        S, D = su2exact.sixj(j1, j2, j3, l1, l2, l3)
        assert D == tri2(j1, j2, j3) * tri2(j1, l2, l3) * tri2(l1, j2, l3) * tri2(l1, l2, j3)
        assert tet(j1, j2, j3, l1, l2, l3) == S, (j1, j2, j3, l1, l2, l3)
    for lab in itertools.product(range(B6 + 1), repeat=6):
        j1, j2, j3, l1, l2, l3 = lab
        if adm(j1, j2, j3) and adm(j1, l2, l3) and adm(l1, j2, l3) and adm(l1, l2, j3):
            one(*lab)
            n += 1
    big = 0
    mx = 0
    while big < NS:
        j1, j2, l1 = (rnd.randint(0, KBIG) for _ in range(3))
        c3 = [c for c in range(abs(j1 - j2), min(j1 + j2, KBIG) + 1, 2)]
        if not c3:
            continue
        j3 = rnd.choice(c3)
        cl2 = [c for c in range(abs(l1 - j3), min(l1 + j3, KBIG) + 1, 2)]
        cl3 = [c for c in range(abs(l1 - j2), min(l1 + j2, KBIG) + 1, 2)]
        pairs = [(a, b) for a in cl2 for b in cl3 if adm(j1, a, b)]
        if not pairs:
            continue
        l2, l3 = rnd.choice(pairs)
        if max(j1, j2, j3, l1, l2, l3) < 14:
            continue
        one(j1, j2, j3, l1, l2, l3)
        mx = max(mx, j1, j2, j3, l1, l2, l3)
        big += 1
    print('(1) 6j = tetrahedral 3j contraction: %d exhaustive (labels <= %d) + %d random '
          '(max label %d): exact equality' % (n, B6, big, mx), flush=True)


# ---------------------------------------------------------------- (2) vertex
def vertex_rational(nE, nN, nW, nS, x, kNE, kNW, kSW, kSE):
    """Rational S_v with  A_v = sqrt(x+1) * prod of the six Delta's * S_v  (README (3.4)):
       triads (E N x)(W S x)(E kNE kSE)(N kNW kNE)(W kNW kSW)(S kSW kSE)."""
    tot = Fraction(0)
    base = nE + nN + x + nE - nN + nW - nS + kSE + kNE + kSW + kSE   # doubled exponent, j-part
    for i in ms(nE):
        for j in ms(nN):
            mu = -i - j
            if abs(mu) > x:
                continue
            t1 = threej_R(nE, nN, x, -i, -j, -mu)
            if t1 == 0:
                continue
            w1 = w(nE, i) * w(nN, j) * w(x, mu)
            for al in ms(kNE):
                de = i + al
                be = al - j
                if abs(de) > kSE or abs(be) > kNW:
                    continue
                t34 = threej_R(nE, kNE, kSE, i, al, -de) * threej_R(nN, kNW, kNE, j, be, -al)
                if t34 == 0:
                    continue
                w2 = w1 * w(kNE, al) * w(kSE, de) * w(kNW, be)
                for c in ms(nW):
                    ga = c + be
                    d = de - ga
                    if abs(ga) > kSW or abs(d) > nS:
                        continue
                    t = (threej_R(nW, nS, x, c, d, mu) * threej_R(nW, kNW, kSW, c, be, -ga)
                         * threej_R(nS, kSW, kSE, d, ga, -de))
                    if t == 0:
                        continue
                    # (-1)^{jE-i + jN-j + jx-mu + (jE-jN+mu) + (jW-jS-mu) + kSE-de + kNE-al + kSW-ga + kSE-de}
                    e2 = base - i - j - mu + mu - mu - de - al - ga - de
                    assert e2 % 2 == 0
                    tot += (-1 if (e2 // 2) % 2 else 1) * t1 * t34 * t * w2 * w(nW, c) * w(nS, d) * w(kSW, ga)
    return tot


def vertex_ok(nE, nN, nW, nS, x, kNE, kNW, kSW, kSE):
    S1, D1 = su2exact.sixj(nE, nN, x, kNW, kSE, kNE)       # as looked up by amplitudes.single
    S2, D2 = su2exact.sixj(nW, nS, x, kSE, kNW, kSW)
    Sv = vertex_rational(nE, nN, nW, nS, x, kNE, kNW, kSW, kSE)
    six = (tri2(nE, nN, x) * tri2(nW, nS, x) * tri2(nE, kNE, kSE) * tri2(nN, kNW, kNE)
           * tri2(nW, kNW, kSW) * tri2(nS, kSW, kSE))
    if not adm(x, kNW, kSE):
        assert Sv == 0 and S1 == 0 and S2 == 0
        return
    t = tri2(kNW, kSE, x)
    assert D1 * D2 == six * t * t
    sign = (-1) ** ((nW + nS + x) // 2)
    assert Sv == sign * S1 * S2 * t, (nE, nN, nW, nS, x, kNE, kNW, kSW, kSE)


def random_vertex():
    while True:
        nE, nN, nW, nS = (rnd.randint(0, NBIG) for _ in range(4))
        xs = [x for x in range(max(abs(nE - nN), abs(nW - nS)), min(nE + nN, nW + nS) + 1)
              if adm(nE, nN, x) and adm(nW, nS, x)]
        if not xs:
            continue
        x = rnd.choice(xs)
        kNW = rnd.randint(0, KBIG)
        a = [k for k in range(abs(kNW - nN), min(kNW + nN, KBIG) + 1, 2)]
        b = [k for k in range(abs(kNW - nW), min(kNW + nW, KBIG) + 1, 2)]
        if not a or not b:
            continue
        kNE, kSW = rnd.choice(a), rnd.choice(b)
        c = [k for k in range(0, KBIG + 1) if adm(nE, kNE, k) and adm(nS, kSW, k)]
        if not c:
            continue
        kSE = rnd.choice(c)
        if max(kNE, kNW, kSW, kSE) < 16 or not adm(x, kNW, kSE):
            continue
        return nE, nN, nW, nS, x, kNE, kNW, kSW, kSE


def check_vertex(nsmall=2, ksmall=3):
    n = 0
    for nE, nN, nW, nS in itertools.product(range(nsmall + 1), repeat=4):
        for x in range(2 * nsmall + 1):
            if not (adm(nE, nN, x) and adm(nW, nS, x)):
                continue
            for kNE, kNW, kSW, kSE in itertools.product(range(ksmall + 1), repeat=4):
                if (adm(nE, kNE, kSE) and adm(nN, kNW, kNE) and adm(nW, kNW, kSW)
                        and adm(nS, kSW, kSE)):
                    vertex_ok(nE, nN, nW, nS, x, kNE, kNW, kSW, kSE)
                    n += 1
    print('(2a) vertex lemma, exhaustive n <= %d, k <= %d: %d cases, exact equality'
          % (nsmall, ksmall, n), flush=True)
    # (2c) the per-vertex factor of the code, (-1)^{(nE+nN-x)/2} sqrt(x+1) 6j 6j, is NOT A_v:
    #      it differs by (-1)^{(nE+nN+nW+nS)/2}; only the product over the vertices agrees.
    same = opp = 0
    for nE, nN, nW, nS in itertools.product(range(nsmall + 1), repeat=4):
        for x in range(2 * nsmall + 1):
            if not (adm(nE, nN, x) and adm(nW, nS, x)):
                continue
            for kNE, kNW, kSW, kSE in itertools.product(range(ksmall + 1), repeat=4):
                if not (adm(nE, kNE, kSE) and adm(nN, kNW, kNE) and adm(nW, kNW, kSW)
                        and adm(nS, kSW, kSE) and adm(x, kNW, kSE)):
                    continue
                S1 = su2exact.sixj(nE, nN, x, kNW, kSE, kNE)[0]
                S2 = su2exact.sixj(nW, nS, x, kSE, kNW, kSW)[0]
                if S1 * S2 == 0:
                    continue
                Sv = vertex_rational(nE, nN, nW, nS, x, kNE, kNW, kSW, kSE)
                ratio = Sv / ((-1) ** ((nE + nN - x) // 2) * S1 * S2 * tri2(kNW, kSE, x))
                assert ratio == (-1) ** ((nE + nN + nW + nS) // 2)
                same += ratio == 1
                opp += ratio == -1
    print('(2c) A_v / (code per-vertex factor) = (-1)^{(nE+nN+nW+nS)/2}: +1 in %d cases, '
          '-1 in %d cases (exact)' % (same, opp), flush=True)
    t0 = time.time()
    mxn = mxk = 0
    for s in range(NS):
        case = random_vertex()
        vertex_ok(*case)
        mxn = max(mxn, *case[:5])
        mxk = max(mxk, *case[5:])
        if s < 5:
            print('     sample', case, 'ok', flush=True)
    print('(2b) vertex lemma, %d random cases with max k >= 16 (max n/x seen %d, max k seen %d): '
          'exact equality  [%.0f s]' % (NS, mxn, mxk, time.time() - t0), flush=True)


# ---------------------------------------------------------------- (3) 9j
def nine_rational(a, b, c, d, e, f, g, h, i):
    """sum_m (a b c)(d e f)(g h i)(a d g)(b e h)(c f i) = prod of six Delta's * rational."""
    tot = Fraction(0)
    for ma in ms(a):
        for mb in ms(b):
            mc = -ma - mb
            if abs(mc) > c:
                continue
            r1 = threej_R(a, b, c, ma, mb, mc)
            if r1 == 0:
                continue
            w1 = w(a, ma) * w(b, mb) * w(c, mc)
            for md in ms(d):
                mg = -ma - md
                if abs(mg) > g:
                    continue
                r2 = threej_R(a, d, g, ma, md, mg)
                if r2 == 0:
                    continue
                w2 = w1 * w(d, md) * w(g, mg)
                for me in ms(e):
                    mf = -md - me
                    mh = -mb - me
                    mi = -mg - mh
                    if abs(mf) > f or abs(mh) > h or abs(mi) > i:
                        continue
                    r = (threej_R(d, e, f, md, me, mf) * threej_R(g, h, i, mg, mh, mi)
                         * threej_R(b, e, h, mb, me, mh) * threej_R(c, f, i, mc, mf, mi))
                    if r:
                        tot += r1 * r2 * r * w2 * w(e, me) * w(f, mf) * w(h, mh) * w(i, mi)
    return tot


def check_9j(amax=8):
    t0 = time.time()
    n = 0
    mx = 0
    while n < NS:
        a, b, d, e = (rnd.randint(0, amax) for _ in range(4))
        cs = range(abs(a - b), a + b + 1, 2)
        fs = range(abs(d - e), d + e + 1, 2)
        gs = range(abs(a - d), a + d + 1, 2)
        hs = range(abs(b - e), b + e + 1, 2)
        c, f, g, h = rnd.choice(cs), rnd.choice(fs), rnd.choice(gs), rnd.choice(hs)
        is_ = [i for i in range(0, 2 * amax + 1) if adm(c, f, i) and adm(g, h, i)]
        if not is_ or max(c, f, g, h) < 8:
            continue
        i = rnd.choice(is_)
        S, D = su2exact.ninej(a, b, c, d, e, f, g, h, i)
        assert D == (tri2(a, b, c) * tri2(d, e, f) * tri2(g, h, i) * tri2(a, d, g)
                     * tri2(b, e, h) * tri2(c, f, i))
        assert nine_rational(a, b, c, d, e, f, g, h, i) == S, (a, b, c, d, e, f, g, h, i)
        mx = max(mx, c, f, g, h, i)
        n += 1
    print('(3a) 9j = six-3j contraction: %d random cases (a,b,d,e <= %d, max coupled label %d): '
          'exact equality  [%.0f s]' % (n, amax, mx, time.time() - t0), flush=True)
    m = 0
    for y in range(0, 17):
        for z in range(0, 17):
            for x in range(abs(y - z), y + z + 1, 2):
                S, D = su2exact.ninej(y, y, 0, z, z, 0, x, x, 0)
                assert S > 0 and S * S * D == Fraction(1, (x + 1) * (y + 1) * (z + 1))
                m += 1
    print('(3b) {y y 0; z z 0; x x 0} = 1/sqrt((x+1)(y+1)(z+1)): %d cases (y,z <= 16), exact' % m,
          flush=True)


    for k in range(0, 41):
        S, D = su2exact.sixj(0, 0, 0, k, k, k)
        assert S * S * D == Fraction(1, k + 1)
        for k2 in range(0, 41):
            if k2 != k:
                assert su2exact.sixj(0, 0, 0, k, k2, k)[0] == 0
    print('(3c) {0 0 0; k k k}^2 = 1/(k+1), k <= 40 (2D gluing formula as a corollary), exact',
          flush=True)


if __name__ == '__main__':
    check_6j()
    check_vertex()
    check_9j()
    print('ALL EXACT CHECKS PASSED')

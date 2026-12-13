"""Independent exact-rational check of the ordinary doubling lemma constants.

Written from scratch for review-opus (not derived from lemma-u1/verify_certificate.py).
Majorants used here differ from the project's: e^u by Taylor to degree 24 with the
remainder u^25/25! * e (valid for 0 <= u <= 1), and -log(1-v) by its series to degree
30 with geometric tail.  Every quantity is an exact Fraction rounded UP to a 1e-30 grid.

Checks:
  (1) constants of the symmetric row: 7*delta_s <= 3/40, C*delta_s < 1/2,
      F(u) <= 3u^2/5 on [0,3/40], e^{7 eps}-1 <= 8 eps;
  (2) vertex orbits of the map a=F(4x+2y+z), b=F(4y+2z+a), c=F(4z+2a+b)
      for delta = 0.031 (J=1) and 0.050 (J=2), domain and 4x+2y+z<=delta before
      each step, all components <= 1/100 after J steps, and comparison with the
      ceilings printed in paper-ff Appendix A;
  (3) the tighter map actually implied by the proof (a=F(z), b=F(2z+a),
      c=F(4z+2a+b)) for information;
  (4) floating sanity checks: purity inequality on random spectra and
      convexity (Phi^J(p) <= convex combination of vertex orbits).
"""
from fractions import Fraction as Q
from math import factorial
import random

GRID = 10**30


def up(x):
    return Q(-((-x.numerator * GRID) // x.denominator), GRID)


def exp_upper(u):
    assert 0 <= u <= 1
    s = sum(u**k / factorial(k) for k in range(25))
    return up(s + u**25 / factorial(25) * 3)


def exp_lower(u):
    assert 0 <= u
    return sum(u**k / factorial(k) for k in range(25))


def mlog1m_upper(v):
    """upper bound of -log(1-v), 0 <= v < 1/2."""
    assert 0 <= v < Q(1, 2)
    s = sum(v**k / k for k in range(1, 31))
    return up(s + v**31 / 31 / (1 - v))


def F_upper(u):
    v = (exp_upper(u) - 1)**2 / 2
    assert v < Q(1, 2), "outside the domain used here"
    return mlog1m_upper(up(v))


def log_lower(x):
    """lower bound of log x for 1 <= x < 2 via atanh series (positive terms)."""
    z = (x - 1) / (x + 1)
    return 2 * sum(z**(2 * k + 1) / (2 * k + 1) for k in range(20))


def step_paper(v):
    x, y, z = v
    a = F_upper(4 * x + 2 * y + z)
    b = F_upper(4 * y + 2 * z + a)
    c = F_upper(4 * z + 2 * a + b)
    return a, b, c


def step_tight(v):
    x, y, z = v
    a = F_upper(z)
    b = F_upper(2 * z + a)
    c = F_upper(4 * z + 2 * a + b)
    return a, b, c


def orbits(delta, J, step):
    out = []
    for i, w in enumerate((4, 2, 1)):
        v = [Q(0)] * 3
        v[i] = delta / w
        for _ in range(J):
            assert 4 * v[0] + 2 * v[1] + v[2] <= delta
            v = list(step(v))
        out.append(v)
    return out


def main():
    ds_hi = Q(1, 97)                       # log(98/97) <= 1/97
    ds_lo = log_lower(Q(98, 97))
    C = Q(147, 5)
    print("delta_s in [%.12f, %.12f]" % (ds_lo, ds_hi))
    assert 7 * ds_hi <= Q(3, 40)
    assert C * ds_hi < Q(1, 2)
    # F(u) <= u^2/(2(1-u)^2-u^2) and this ratio is increasing; value at 3/40:
    s = Q(3, 40)
    ratio = 1 / (2 * (1 - s)**2 - s**2)
    print("sup F(u)/u^2 on [0,3/40] <=", ratio, "=", float(ratio), "<= 3/5:", ratio <= Q(3, 5))
    assert ratio <= Q(3, 5)
    # e^{7 eps}-1 <= 8 eps for eps <= delta_s: (e^u-1)/u increasing, check at 7/97
    u = 7 * ds_hi
    assert (exp_upper(u) - 1) / u * 7 <= 8
    print("(e^{7eps}-1)/eps <= %.6f < 8 < C" % float((exp_upper(u) - 1) / u * 7))
    # gap constants
    assert exp_upper(Q(1, 20)) - 1 < Q(1, 19)
    assert exp_upper(Q(31, 1000)) - 1 < Q(1, 19)
    print("e^0.05-1 = %.9f < 1/19 = %.9f" % (float(exp_upper(Q(1, 20)) - 1), 1 / 19))

    paper = {Q(31, 1000): (1, (Q('0.000496'), Q('0.002084'), Q('0.009266'))),
             Q(50, 1000): (2, (Q('0.001026'), Q('0.003394'), Q('0.007583')))}
    for delta, (J, ceil) in paper.items():
        orb = orbits(delta, J, step_paper)
        mx = [max(o[k] for o in orb) for k in range(3)]
        print(f"delta={float(delta)} J={J} paper map: max components",
              ["%.9f" % float(m) for m in mx])
        assert all(m < Q(1, 100) for m in mx)
        assert all(m <= c for m, c in zip(mx, ceil)), "paper ceilings not reproduced"
        if J == 2:
            orb1 = orbits(delta, 1, step_paper)
            d1 = max(4 * o[0] + 2 * o[1] + o[2] for o in orb1)
            print("   Delta(2 n0) at vertices <= %.9f (<= 0.050 needed)" % float(d1))
            assert d1 <= delta
        orb_t = orbits(delta, J, step_tight)
        mt = [max(o[k] for o in orb_t) for k in range(3)]
        print(f"   tighter map implied by the proof: max components",
              ["%.9f" % float(m) for m in mt])
        # largest delta for which J=1 already reaches 1/100 with the paper map
    for delta in (Q(31, 1000), Q(50, 1000)):
        for J in (1, 2, 3):
            try:
                orb = orbits(delta, J, step_paper)
                mx = max(max(o) for o in orb)
                print(f"   delta={float(delta)} J={J}: max component {float(mx):.6f}")
            except AssertionError as e:
                print(f"   delta={float(delta)} J={J}: fails ({e})")

    # (4) floating sanity checks
    rng = random.Random(1)
    worst = 0.0
    for _ in range(20000):
        k = rng.randint(2, 12)
        w = [rng.random()**rng.choice((1, 3, 8)) for _ in range(k)]
        sw = sum(w)
        p = [x / sw for x in w]
        P = sum(x * x for x in p)
        Pp = sum(x**4 for x in p) / P**2
        lhs, rhs = 1 - Pp, (1 - P)**2 / (2 * P * P)
        worst = max(worst, lhs - rhs)
    print("purity inequality 1-P' <= (1-P)^2/(2P^2): max violation", worst)
    assert worst <= 1e-12

    import math

    def F(u):
        return -math.log(1 - (math.expm1(u))**2 / 2)

    def phi(v):
        x, y, z = v
        a = F(4 * x + 2 * y + z); b = F(4 * y + 2 * z + a); c = F(4 * z + 2 * a + b)
        return (a, b, c)

    for delta, J in ((0.031, 1), (0.050, 2)):
        verts = [(delta / 4, 0, 0), (0, delta / 2, 0), (0, 0, delta)]
        vo = []
        for v in verts:
            for _ in range(J):
                v = phi(v)
            vo.append(v)
        bad = 0
        for _ in range(20000):
            lam = [rng.random() for _ in range(4)]
            s = sum(lam)
            lam = [l / s for l in lam]
            p = tuple(sum(lam[i] * verts[i][k] for i in range(3)) for k in range(3))
            q = p
            for _ in range(J):
                q = phi(q)
            bound = [sum(lam[i] * vo[i][k] for i in range(3)) for k in range(3)]
            bad += any(q[k] > bound[k] * (1 + 1e-12) + 1e-300 for k in range(3))
        print(f"convexity sanity delta={delta}: {bad} violations in 20000 random points")
        assert bad == 0
    print("ALL LEMMA CHECKS PASSED")


if __name__ == "__main__":
    main()

"""Exact SU(2) recoupling coefficients in doubled labels (n = 2j).

Every 6j and 9j symbol is returned as a pair (S, D) of Fractions with
value = S * sqrt(D), D >= 0.  This is exact: the 6j symbol is a product of four
triangle coefficients (square roots of rationals) times a rational Racah sum, and
in the 9j sum over the intermediate label the label-dependent triangle factors
appear squared.  Written for seed-reimpl (independent of the project engines).

Conventions: Wigner 6j / 9j symbols in the Condon-Shortley phase convention,
Racah's single-sum formula for 6j, the standard 6j-sum for 9j.
"""
from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt
import math


def adm(a, b, c):
    """Triangle condition in doubled labels (with parity)."""
    return (a + b + c) % 2 == 0 and abs(a - b) <= c <= a + b


@lru_cache(maxsize=None)
def tri2(a, b, c):
    """Delta(a,b,c)^2 (doubled labels), exact Fraction."""
    s = (a + b + c) // 2
    return Fraction(factorial(s - c) * factorial(s - b) * factorial(s - a),
                    factorial(s + 1))


@lru_cache(maxsize=None)
def racah_sum(j1, j2, j3, j4, j5, j6):
    a1 = (j1 + j2 + j3) // 2
    a2 = (j1 + j5 + j6) // 2
    a3 = (j4 + j2 + j6) // 2
    a4 = (j4 + j5 + j3) // 2
    b1 = (j1 + j2 + j4 + j5) // 2
    b2 = (j2 + j3 + j5 + j6) // 2
    b3 = (j3 + j1 + j6 + j4) // 2
    lo = max(a1, a2, a3, a4)
    hi = min(b1, b2, b3)
    tot = 0
    for t in range(lo, hi + 1):
        num = factorial(t + 1)
        den = (factorial(t - a1) * factorial(t - a2) * factorial(t - a3) * factorial(t - a4)
               * factorial(b1 - t) * factorial(b2 - t) * factorial(b3 - t))
        tot += (-1) ** t * Fraction(num, den)
    return Fraction(tot)


@lru_cache(maxsize=None)
def sixj(j1, j2, j3, j4, j5, j6):
    """{j1 j2 j3; j4 j5 j6} (doubled labels) as (S, D): value = S*sqrt(D)."""
    if not (adm(j1, j2, j3) and adm(j1, j5, j6) and adm(j4, j2, j6) and adm(j4, j5, j3)):
        return (Fraction(0), Fraction(0))
    D = tri2(j1, j2, j3) * tri2(j1, j5, j6) * tri2(j4, j2, j6) * tri2(j4, j5, j3)
    return (racah_sum(j1, j2, j3, j4, j5, j6), D)


@lru_cache(maxsize=None)
def ninej(a, b, c, d, e, f, g, h, i):
    """{a b c; d e f; g h i} (doubled labels) as (S, D)."""
    for t in ((a, b, c), (d, e, f), (g, h, i), (a, d, g), (b, e, h), (c, f, i)):
        if not adm(*t):
            return (Fraction(0), Fraction(0))
    # sum_x (-1)^{2x} (2x+1) {a b c; f i x}{d e f; b x h}{g h i; x a d}
    common = (tri2(a, b, c) * tri2(f, i, c) * tri2(d, e, f) * tri2(b, e, h)
              * tri2(g, h, i) * tri2(g, a, d))
    tot = Fraction(0)
    xlo = max(abs(a - i), abs(d - h), abs(b - f))
    xhi = min(a + i, d + h, b + f)
    for x in range(xlo, xhi + 1):
        if (x + a + i) % 2 or (x + d + h) % 2 or (x + b + f) % 2:
            continue
        s1 = racah_sum(a, b, c, f, i, x)
        s2 = racah_sum(d, e, f, b, x, h)
        s3 = racah_sum(g, h, i, x, a, d)
        # label-dependent triangle factors appear squared
        sq = tri2(a, i, x) * tri2(f, b, x) * tri2(d, x, h)
        tot += (-1) ** x * (x + 1) * s1 * s2 * s3 * sq
    return (tot, common)


def sqrt_interval(q):
    """Rigorous float enclosure [lo, hi] of sqrt(q) for a Fraction q >= 0."""
    if q == 0:
        return (0.0, 0.0)
    x = math.sqrt(float(q))
    lo = x
    while Fraction(lo) ** 2 > q:
        lo = math.nextafter(lo, 0.0)
    hi = x
    while Fraction(hi) ** 2 < q:
        hi = math.nextafter(hi, math.inf)
    return (lo, hi)


def frac_interval(q):
    """Rigorous float enclosure of a Fraction."""
    x = float(q)
    lo = x if Fraction(x) <= q else math.nextafter(x, -math.inf)
    hi = x if Fraction(x) >= q else math.nextafter(x, math.inf)
    return (lo, hi)


def sd_value(sd):
    """Float value (non-rigorous) of S*sqrt(D)."""
    S, D = sd
    return float(S) * math.sqrt(float(D))


def sd_mul(*xs):
    S, D = Fraction(1), Fraction(1)
    for s, d in xs:
        S *= s
        D *= d
    return (S, D)


def sd_interval(sd):
    """Rigorous enclosure of S*sqrt(D): (lo, hi) floats."""
    S, D = sd
    if S == 0 or D == 0:
        return (0.0, 0.0)
    # S*sqrt(D) = sign * sqrt(S^2 D)
    lo, hi = sqrt_interval(S * S * D)
    return (lo, hi) if S > 0 else (-hi, -lo)

"""Exact Wigner 3j symbols in doubled labels (insertion-proof; independent of seed-reimpl).

threej_R(a,b,c, ma,mb,mc) returns the rational R (Fraction) such that

    (ja jb jc; ma mb mc) = Delta(a,b,c) * sqrt( prod_i (j_i+m_i)! (j_i-m_i)! ) * R ,

with a = 2 ja etc. and doubled magnetic numbers (Racah's formula for the 3j symbol,
Condon-Shortley phases).  Delta(a,b,c)^2 = tri2(a,b,c).
In a closed contraction every (j, m) occurs in exactly two 3j symbols with m or -m, so the
square roots of the factorials pair up to the rational weight w(j,m) = (j+m)!(j-m)!.
"""
from fractions import Fraction
from functools import lru_cache
from math import factorial, sqrt


def adm(a, b, c):
    return (a + b + c) % 2 == 0 and abs(a - b) <= c <= a + b


@lru_cache(maxsize=None)
def tri2(a, b, c):
    s = (a + b + c) // 2
    return Fraction(factorial(s - a) * factorial(s - b) * factorial(s - c), factorial(s + 1))


@lru_cache(maxsize=None)
def w(n, m):
    """(j+m)!(j-m)!  for doubled n, m."""
    return factorial((n + m) // 2) * factorial((n - m) // 2)


@lru_cache(maxsize=None)
def threej_R(a, b, c, ma, mb, mc):
    if ma + mb + mc != 0 or not adm(a, b, c):
        return Fraction(0)
    for n, m in ((a, ma), (b, mb), (c, mc)):
        if abs(m) > n or (n - m) % 2:
            return Fraction(0)
    # all half-differences below are integers
    t_lo = max(0, (b - c - ma) // 2, (a - c + mb) // 2)
    t_hi = min((a + b - c) // 2, (a - ma) // 2, (b + mb) // 2)
    tot = Fraction(0)
    for t in range(t_lo, t_hi + 1):
        den = (factorial(t) * factorial((c - b + ma) // 2 + t) * factorial((c - a - mb) // 2 + t)
               * factorial((a + b - c) // 2 - t) * factorial((a - ma) // 2 - t)
               * factorial((b + mb) // 2 - t))
        tot += Fraction((-1) ** t, den)
    sign = -1 if ((a - b - mc) // 2) % 2 else 1      # (-1)^{ja-jb-mc}; exponent may be negative
    return sign * tot


def threej_float(a, b, c, ma, mb, mc):
    R = threej_R(a, b, c, ma, mb, mc)
    if R == 0:
        return 0.0
    return float(R) * sqrt(float(tri2(a, b, c) * w(a, ma) * w(b, mb) * w(c, mc)))

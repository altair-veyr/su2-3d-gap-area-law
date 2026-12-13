"""Outward-rounded float interval arithmetic (scalar and numpy-vectorized).

Hypothesis (declared): IEEE-754 binary64 with round-to-nearest for the elementary
operations + - * / of Python floats and numpy float64 arrays (correctly rounded results),
math.sqrt correctly rounded, gradual underflow, and math.fsum correctly rounded.  Every result is widened by one
ulp in each direction (math.nextafter / numpy.nextafter), which contains the exact result.
No BLAS, no reductions with unspecified order are used for rigorous quantities.
"""
import math
import numpy as np
from fractions import Fraction

INF = math.inf


def dn(x):
    return math.nextafter(x, -INF)


def up(x):
    return math.nextafter(x, INF)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        if isinstance(lo, Fraction) or isinstance(hi, (Fraction, int)) or isinstance(lo, int):
            lo, hi = frac_lo(Fraction(lo)), frac_hi(Fraction(hi))
        assert lo <= hi, (lo, hi)
        self.lo, self.hi = float(lo), float(hi)

    def __add__(self, o):
        o = _c(o)
        return I(dn(self.lo + o.lo), up(self.hi + o.hi))
    __radd__ = __add__

    def __sub__(self, o):
        o = _c(o)
        return I(dn(self.lo - o.hi), up(self.hi - o.lo))

    def __rsub__(self, o):
        return _c(o) - self

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __mul__(self, o):
        o = _c(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(dn(min(p)), up(max(p)))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = _c(o)
        assert o.lo > 0 or o.hi < 0, 'division by interval containing 0'
        p = (self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi)
        return I(dn(min(p)), up(max(p)))

    def __rtruediv__(self, o):
        return _c(o) / self

    def __pow__(self, k):
        assert isinstance(k, int) and k >= 0
        r = I(1.0)
        base = self
        for _ in range(k):
            r = r * base
        return r

    def sqrt(self):
        assert self.lo >= 0
        lo = dn(math.sqrt(self.lo))
        hi = up(math.sqrt(self.hi))
        return I(max(lo, 0.0), hi)

    def mid(self):
        return 0.5 * (self.lo + self.hi)

    def width(self):
        return self.hi - self.lo

    def __repr__(self):
        return f'[{self.lo!r}, {self.hi!r}]'

    def fmt(self, d=12):
        return f'[{_fdn(self.lo, d)}, {_fup(self.hi, d)}]'


def _fdn(x, d):
    q = Fraction(x)
    s = 10 ** d
    n = (q * s).numerator // (q * s).denominator
    return _str(Fraction(n, s), d)


def _fup(x, d):
    q = Fraction(x)
    s = 10 ** d
    n = -((-(q * s).numerator) // (q * s).denominator)
    return _str(Fraction(n, s), d)


def _str(q, d):
    sign = '-' if q < 0 else ''
    q = abs(q)
    ip = q.numerator // q.denominator
    fp = q - ip
    return f'{sign}{ip}.{int(fp * 10 ** d):0{d}d}'


def _c(o):
    return o if isinstance(o, I) else I(o)


def frac_lo(q):
    x = float(q)
    return x if Fraction(x) <= q else dn(x)


def frac_hi(q):
    x = float(q)
    return x if Fraction(x) >= q else up(x)


def from_frac_pair(pair):
    lo, hi = pair
    return I(frac_lo(Fraction(lo)), frac_hi(Fraction(hi)))


def isum(items):
    """Rigorous sum of a list of intervals (fsum of endpoints, widened)."""
    items = list(items)
    if not items:
        return I(0.0)
    lo = math.fsum(x.lo for x in items)
    hi = math.fsum(x.hi for x in items)
    return I(dn(lo), up(hi))


# ---------- vectorized ----------
def vmul(alo, ahi, blo, bhi):
    p1, p2, p3, p4 = alo * blo, alo * bhi, ahi * blo, ahi * bhi
    lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
    hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    return np.nextafter(lo, -np.inf), np.nextafter(hi, np.inf)


def vsum(lo, hi):
    """Rigorous sum of arrays of endpoints -> I."""
    if len(lo) == 0:
        return I(0.0)
    return I(dn(math.fsum(lo.tolist())), up(math.fsum(hi.tolist())))


def vsum_abs(lo, hi):
    return up(math.fsum(np.maximum(np.abs(lo), np.abs(hi)).tolist()))

"""Limiti razionali rigorosi per exp e log, scritti da zero per questo referee (nessun import dal progetto).

Tutte le funzioni lavorano su Fraction e restituiscono maggioranti (_up) o minoranti (_lo) dimostrati:
 - exp(x), 0 <= x <= 1/2: somma di Taylor fino a N (minorante) + resto <= 2 x^(N+1)/(N+1)! (maggiorante);
   per x > 1/2 si usa exp(x) = exp(x/2^j)^(2^j) (monotonia della potenza su positivi).
 - log(y), y > 1: y = 2^k y', 1 < y' <= 2, log y = k log 2 + 2 atanh(w'), w' = (y'-1)/(y'+1) <= 1/3;
   70 termini con arrotondamento termine per termine nel verso giusto, resto <= 2 w^(2N+3)/((2N+3)(1-w^2));
   per y < 1 log y = -log(1/y).
Dopo ogni operazione i razionali vengono arrotondati verso l'esterno a denominatore 10^DIG.
"""
from fractions import Fraction as Q
from math import factorial, floor, ceil

DIG = 60
_S = 10 ** DIG


def rup(x):
    return Q(-((-x.numerator * _S) // x.denominator), _S)


def rdn(x):
    return Q((x.numerator * _S) // x.denominator, _S)


def _exp_small(x, upper, N=40):
    assert 0 <= x <= Q(1, 2)
    s = Q(0)
    term = Q(1)
    for k in range(N + 1):
        s += term
        term = term * x / (k + 1)
    if upper:
        s += 2 * term  # term = x^(N+1)/(N+1)!; resto <= x^(N+1)/(N+1)! * 1/(1-x/(N+2)) <= 2 term
        return rup(s)
    return rdn(s)


def exp_up(x):
    x = Q(x)
    if x < 0:
        return rup(1 / exp_lo(-x))
    j = 0
    while x / 2 ** j > Q(1, 2):
        j += 1
    v = _exp_small(x / 2 ** j, True)
    for _ in range(j):
        v = rup(v * v)
    return v


def exp_lo(x):
    x = Q(x)
    if x < 0:
        return rdn(1 / exp_up(-x))
    j = 0
    while x / 2 ** j > Q(1, 2):
        j += 1
    v = _exp_small(x / 2 ** j, False)
    for _ in range(j):
        v = rdn(v * v)
    return v


def _atanh_series(y, upper):
    """2 atanh(w), w=(y-1)/(y+1), per 1 < y <= 2 (w <= 1/3): 70 termini, resto <= 2 w^(2N+3)/((2N+3)(1-w^2))."""
    assert 1 < y <= 2
    w = (y - 1) / (y + 1)
    w2 = w * w
    N = 70
    r = rup if upper else rdn
    s = Q(0)
    p = r(w)
    for k in range(N + 1):
        s = r(s + r(p / (2 * k + 1)))
        p = r(p * w2)
    if upper:
        s = rup(s + rup(p / ((2 * N + 3) * (1 - w2))))  # p >= w^(2N+3) qui
    return r(2 * s)


def _log_gt1(y, upper):
    """log y per y > 1 con riduzione y = 2^k y', 1 < y' <= 2 (se y' = 1 si usa solo k log 2)."""
    assert y > 1
    k = 0
    while y / 2 ** k > 2:
        k += 1
    yp = y / 2 ** k
    l2 = _atanh_series(Q(2), upper)
    rest = _atanh_series(yp, upper) if yp > 1 else Q(0)
    return (rup if upper else rdn)(k * l2 + rest)


def log_up(y):
    y = Q(y)
    assert y > 0
    if y == 1:
        return Q(0)
    if y > 1:
        return _log_gt1(y, True)
    return rup(-_log_gt1(1 / y, False))


def log_lo(y):
    y = Q(y)
    assert y > 0
    if y == 1:
        return Q(0)
    if y > 1:
        return _log_gt1(y, False)
    return rdn(-_log_gt1(1 / y, True))


def show_up(x, d=9):
    x = Q(x)
    return _fmt(Q(-((-x.numerator * 10 ** d) // x.denominator), 10 ** d), d)


def show_dn(x, d=9):
    x = Q(x)
    return _fmt(Q((x.numerator * 10 ** d) // x.denominator, 10 ** d), d)


def _fmt(x, d):
    sgn = '-' if x < 0 else ''
    x = abs(x)
    n = x.numerator * 10 ** d // x.denominator
    return f"{sgn}{n // 10 ** d}.{n % 10 ** d:0{d}d}"


if __name__ == "__main__":
    # autocontrollo: e, log 2, log 10 (valori noti troncati a 39 cifre: intervallo [v, v+1e-38])
    eps = Q(1, 10 ** 38)
    def inside(lo, hi, v):
        return lo <= v + eps and v <= hi and hi - lo < Q(1, 10 ** 35)
    E = Q("2.718281828459045235360287471352662497757")
    L2 = Q("0.693147180559945309417232121458176568075")
    L10 = Q("2.302585092994045684017991454684364207601")
    assert inside(exp_lo(1), exp_up(1), E)
    assert inside(log_lo(2), log_up(2), L2)
    assert inside(log_lo(10), log_up(10), L10)
    assert inside(-log_up(Q(1, 10)), -log_lo(Q(1, 10)), L10)
    assert exp_lo(-1) <= 1 / E <= exp_up(-1) + eps
    assert inside(exp_lo(L2), exp_up(L2), Q(2)) or abs(exp_up(L2) - 2) < Q(1, 10 ** 35)
    print("ratbounds self-test OK")

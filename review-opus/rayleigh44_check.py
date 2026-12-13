"""Independent, rigorous but crude lower bound for Z(4,4,4) at beta = 3/2 (c0-normalized),
from a two-parameter trial vector (vacuum + uniform sum of the 16 fundamental plaquettes)
on the 4x4 slice, using only the 2D Yang-Mills gluing formula (every face independent):

  int prod_f ( sum_m a^f_m chi_m(U_f) ) dU = sum_m prod_f a^f_m * (m+1)^(-A)   (torus, chi=0)

Written from scratch (no project code).  Purpose: an order-of-magnitude independent check of
the binding Rayleigh lower bound  log Z444 >= 0.43793052773975  (rayleigh4.log / 2),
which uses a much larger trial space (double8.py).  All terms are positive, so lower
bounds of the Bessel ratios and truncation of the m-sums give a rigorous lower bound.
"""
from fractions import Fraction as Q
from math import factorial

BETA = Q(3, 2)
A = 16
MMAX = 30


def bessel_bounds(n, beta, K=40):
    x = beta / 2
    term = x**n / factorial(n)
    tot = term
    for k in range(1, K + 1):
        term = term * x * x / (k * (k + n))
        tot += term
    ratio = x * x / ((K + 1) * (K + 1 + n))
    return tot, tot + term * ratio / (1 - ratio)


I1lo, I1hi = bessel_bounds(1, BETA)
r_lo = [bessel_bounds(m + 1, BETA)[0] / I1hi for m in range(MMAX + 3)]
r_hi = [bessel_bounds(m + 1, BETA)[1] / I1lo for m in range(MMAX + 3)]


def entries(r):
    rr = lambda m: r[m] if 0 <= m < len(r) else Q(0)
    b = [m * rr(m - 1) + (m + 2) * rr(m + 1) for m in range(MMAX + 1)]          # chi_1 * f
    a = [(m - 1) * rr(m - 2) * (m >= 2) + (m + 1) * rr(m) * (m >= 1) + (m + 3) * rr(m + 2)
         + (m + 1) * rr(m) for m in range(MMAX + 1)]                              # chi_1^2 * f
    W00 = sum(rr(m)**A for m in range(MMAX + 1))
    W0p = sum(b[m] * rr(m)**(A - 1) / (m + 1) for m in range(MMAX + 1))
    Wpp = sum(a[m] * rr(m)**(A - 1) / (m + 1) for m in range(MMAX + 1))
    Wpq = sum(b[m]**2 * rr(m)**(A - 2) / (m + 1)**2 for m in range(MMAX + 1))
    d = rr(1)**4                         # electric weight of a fundamental plaquette
    return W00, d**Q(1, 2) if False else None, W0p, Wpp, Wpq, d


def quotient(c, r):
    W00, _, W0p, Wpp, Wpq, d = entries(r)
    # H = D^{1/2} W D^{1/2}; D^{1/2} on |p> is r_1^2 (exact square root)
    s = r[1]**2
    num = W00 + 2 * A * c * s * W0p + A * c * c * d * Wpp + A * (A - 1) * c * c * d * Wpq
    return num / (1 + A * c * c)


def main():
    import math
    best = max((quotient(Q(k, 10000), r_lo), Q(k, 10000)) for k in range(0, 3000, 25))
    q, c = best
    # refine
    lo = max(Q(0), c - Q(25, 10000))
    best = max((quotient(lo + Q(k, 100000), r_lo), lo + Q(k, 100000)) for k in range(0, 500))
    q, c = best
    print("beta = 3/2: r_1 in [%.15f, %.15f]" % (r_lo[1], r_hi[1]))
    print("trial coefficient c = %s ; Rayleigh quotient lower bound q = %.12f" % (c, float(q)))
    print("=> log Z444 >= 4 log q = %.9f (float log of a rigorous rational)" % (4 * math.log(float(q))))
    print("   project binding value (rayleigh4.log/2): 0.437930527740; MC (review-cff2): log(1.5511(33)) = %.4f"
          % math.log(1.5511))
    print("   vacuum alone: 4 log W00 = %.3e" % (4 * math.log(float(entries(r_lo)[0]))))


if __name__ == "__main__":
    main()

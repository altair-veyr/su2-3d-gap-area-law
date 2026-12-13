"""Rigorous rational enclosures of modified Bessel functions I_nu(beta), beta rational.

I_nu(b) = sum_k (b/2)^{2k+nu} / (k! (k+nu)!), all terms positive. After K terms the tail is
bounded by the next term times 1/(1-rho), rho = (b/2)^2/((K+1)(K+1+nu)) (ratio of successive
terms decreases).  Returns (lo, hi) Fractions.
"""
from fractions import Fraction
from functools import lru_cache


@lru_cache(maxsize=None)
def bessel_I(nu, beta, K=60):
    beta = Fraction(beta)
    x = beta / 2
    term = x ** nu
    for j in range(1, nu + 1):
        term /= j
    tot = Fraction(0)
    for k in range(K + 1):
        tot += term
        term = term * x * x / ((k + 1) * (k + 1 + nu))
    # term is now the (K+1)-th term
    rho = x * x / ((K + 2) * (K + 2 + nu))
    assert rho < 1
    return tot, tot + term / (1 - rho)


@lru_cache(maxsize=None)
def r_ratio(n, beta):
    """r_n = I_{n+1}(beta)/I_1(beta) as (lo, hi)."""
    a_lo, a_hi = bessel_I(n + 1, beta)
    b_lo, b_hi = bessel_I(1, beta)
    return a_lo / b_hi, a_hi / b_lo


@lru_cache(maxsize=None)
def c0(beta):
    lo, hi = bessel_I(1, beta)
    beta = Fraction(beta)
    return 2 * lo / beta, 2 * hi / beta


def wilson_coeffs(beta, N):
    """Character coefficients of w(U) = exp(beta/2 tr U)/c0: a_n = (n+1) r_n, n <= N."""
    return [((n + 1) * r_ratio(n, beta)[0], (n + 1) * r_ratio(n, beta)[1]) for n in range(N + 1)]


def wilson_tail_sup(beta, N, M=80):
    """Upper bound of sup_U |w(U) - w_N(U)| <= sum_{n>N} (n+1) a_n (|chi_n| <= n+1).
    Terms n in (N, M] summed exactly (upper endpoints), beyond M bounded geometrically
    using r_{n+1}/r_n <= (beta/2)/(n+2) (term ratio of the Bessel series) for n >= M."""
    beta = Fraction(beta)
    tot = sum((n + 1) ** 2 * r_ratio(n, beta)[1] for n in range(N + 1, M + 1))
    # for n > M: r_n <= r_M * prod_{j=M}^{n-1} (beta/2)/(j+2)  (I_{j+2}/I_{j+1} <= (b/2)/(j+2)... use crude
    # bound I_{nu+1}(b) <= (b/2)/(nu+1) * I_nu(b)), and (n+1)^2 grows slower than the factorial.
    q = (beta / 2) / (M + 2) * Fraction((M + 3) ** 2, (M + 2) ** 2)
    assert q < Fraction(1, 2)
    tail = (M + 2) ** 2 * r_ratio(M + 1, beta)[1] / (1 - q)
    return tot + tail


def wilson_min(beta):
    """Lower bound of min_U w(U) = exp(-beta)/c0(beta)."""
    beta = Fraction(beta)
    assert 0 < beta <= Fraction(61, 2)
    # exp(-beta) >= 1/exp(beta); exp(beta) <= partial sum + tail
    x = beta
    term, tot = Fraction(1), Fraction(0)
    for k in range(60):
        tot += term
        term = term * x / (k + 1)
    exp_hi = tot + term * 2  # remaining terms ratio <= x/61 < 1/2
    return 1 / exp_hi / c0(beta)[1]


def wilson_max(beta):
    """Upper bound of max_U w(U) = exp(beta)/c0(beta)."""
    beta = Fraction(beta)
    assert 0 < beta <= Fraction(61, 2)
    x = beta
    term, tot = Fraction(1), Fraction(0)
    for k in range(60):
        tot += term
        term = term * x / (k + 1)
    exp_hi = tot + term * 2
    return exp_hi / c0(beta)[0]

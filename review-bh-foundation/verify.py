#!/usr/bin/env python3
"""Independent rational bounds for the tight RAL constants and band table."""

from fractions import Fraction as Q
from math import isqrt


def exp_upper(x):
    """Terms through degree 24, then a geometric upper bound on the tail."""
    assert 0 <= x <= 1
    term = total = Q(1)
    for k in range(1, 25):
        term *= x / k
        total += term
    next_term = term * x / 25
    return total + next_term / (1 - x / 26)


def varpi_upper(x):
    """Use a downward square-root enclosure in the denominator."""
    assert 0 <= x < 1
    square = 1 - x * x
    scale = 10**24
    root_lower = Q(isqrt(int(square * scale**2)), scale)
    return x / (1 + root_lower)


def log_reciprocal_lower(theta):
    """Positive partial sum of the atanh series for -log(theta)."""
    assert 0 < theta < 1
    u = (1 - theta) / (1 + theta)
    return 2 * sum(u**k / k for k in range(1, 256, 2))


def show(x, digits, upward=False):
    a = x * 10**digits
    n = -((-a.numerator) // a.denominator) if upward else a.numerator // a.denominator
    return f"{n // 10**digits}.{n % 10**digits:0{digits}d}"


def omega_upper(x):
    return 2 * varpi_upper(exp_upper(x) - 1)**2


x = Q("0.069")
w0 = omega_upper(x)
y1 = 2*x + w0
w1 = omega_upper(y1)
y2 = 2*y1 + w1
w2 = omega_upper(y2)
for label, value, limit in [
    ("Y2", y2, "0.69"),
    ("Psi/x^2", w2/x**2, "12.893529"),
    ("Phi/x^2", (4*w0 + 2*w1 + w2)/x**2, "19.881793"),
    ("V3", Q("0.001615") + 2*Q("0.00732")/(1-Q("0.00732")), "0.01643"),
]:
    assert value < Q(limit)
    print(f"{label} <= {show(value, 12, upward=True)} < {limit}")

z1 = Q("0.06601")
z2 = z1**4 * exp_upper(Q("0.835"))
bracket = Q("0.001615")**2 + 2*z2/(1 - 2*z2)
assert z2 < Q("0.0000438") and bracket < Q("0.0000903")
print(f"V5 bracket <= {show(bracket, 12, upward=True)} < 0.0000903")

rows = [
    ("(0; 0.50]", "0.005695761148", "0.0815"),
    ("[0.50; 1.50]", "0.016781039253", "0.0478"),
    ("[1.50; 1.63]", "0.010128943967", "0.0635"),
    ("(1.63; 1.76]", "0.030952011481", "0.0286"),
    ("(1.76; 1.80]", "0.044888407760", "0.0170"),
]
for band, x0, reported in rows:
    theta = Q("12.9") * Q(x0)
    tension = log_reciprocal_lower(theta) / 32
    assert tension > Q(reported)
    print(f"{band:15s} theta = {show(theta, 13)}   Lambda/32 >= {show(tension, 8)}")

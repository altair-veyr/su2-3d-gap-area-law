"""Exact rational checks for the Wilson U(1) seed at beta=1/2."""
from fractions import Fraction as Q
from math import factorial
import sys


def bessel_bounds(n):
    term = Q(1, 4**n * factorial(n))
    total = term
    for k in range(1, 9):
        term /= 16 * k * (k + n)
        total += term
    next_ratio = Q(1, 16 * 9 * (9 + n))
    return total, total + term * next_ratio / (1 - next_ratio)


def round_up(value, scale):
    return Q(-((-value.numerator * scale) // value.denominator), scale)


def expm1_upper(x):
    # Sum through degree 12, then bound the positive geometric tail.
    assert 0 <= x <= 1
    tail_ratio = x / 13
    return sum(x**k / factorial(k) for k in range(1, 13)) + (
        x**12 / factorial(12) * tail_ratio / (1 - tail_ratio)
    )


def quadrature_upper(x):
    remainder = expm1_upper(x)**2 / 2
    assert remainder < 1
    return round_up(remainder / (1 - remainder), 10**9)


def step(values):
    x, y, z = values
    a = quadrature_upper(4*x + 2*y + z)
    b = quadrature_upper(4*y + 2*z + a)
    return a, b, quadrature_upper(4*z + 2*a + b)


def log1p_partial(x, terms):
    assert 0 <= x < 1
    return sum((-1)**(k + 1) * x**k / k for k in range(1, terms + 1))


def verify_threshold(threshold, iterations, component_bounds):
    weights = (4, 2, 1)
    for i, weight in enumerate(weights):
        vertex = [Q(0)] * 3
        vertex[i] = threshold / weight
        after = vertex
        for _ in range(iterations):
            assert sum(w * v for w, v in zip(weights, after)) <= threshold
            after = step(after)
        print(f"threshold {threshold}, vertex {i+1}, steps {iterations}:",
              " ".join(f"{float(v):.9f}" for v in after))
        assert all(value <= Q(bound, 10**6) < Q(1, 100)
                   for value, bound in zip(after, component_bounds))


def main():
    counts = dict(tuple(map(int, line.split())) for line in sys.stdin)
    assert sum(counts.values()) == 2**26 - 1
    assert counts[6] == 27
    assert sum(k * count for k, count in counts.items()) == 81 * 2**25

    r = Q(243, 1000)
    t = Q(242, 1000)
    i0_low, i0_high = bessel_bounds(0)
    i1_low, i1_high = bessel_bounds(1)
    assert t < i1_low / i0_high <= i1_high / i0_low < r
    assert Q(1, 32) < r**2 and Q(1, 8) < r
    zero_twist = 2 * sum(count * r**k / (1 - r**k)
                         for k, count in counts.items())

    u = Q(42, 1000)
    assert r**9 < u**4
    x = r*r
    row_constant = (1 + 4*x + x*x) / (1 - x)**5
    transverse = ((1 + u) / (1 - u))**24
    twisted = 26 * 3 * r**9 * row_constant * transverse / (1 - 8*r**9)

    cube = 432 * t**6
    lower_log6 = cube - cube**2 / 2
    upper_log3 = zero_twist + twisted
    upper_defect = 8*upper_log3 - lower_log6

    for label, value in [
        ("upper log reduced Z3, zero twist", zero_twist),
        ("upper total twisted weight Z3", twisted),
        ("upper log reduced Z3", upper_log3),
        ("lower log reduced Z6", lower_log6),
        ("upper cubic defect", upper_defect),
    ]:
        print(f"{label}: {float(value):.12f}")
    assert upper_log3 < Q(1418, 100000)
    assert lower_log6 > Q(83006, 1000000)
    assert upper_defect < Q(304, 10000)

    small_cube = 54 * t**6
    lower_log3 = small_cube - small_cube**2 / 2
    # The moment inequality gives log reduced Z6 <= 8 log reduced Z3.
    log_i0_low = log1p_partial(i0_low - 1, 10)
    log_i0_high = log1p_partial(i0_high - 1, 9)
    assert 81*log_i0_low + lower_log3 > Q(499631, 100000)
    assert 81*log_i0_high + upper_log3 < Q(499971, 100000)
    assert 648*log_i0_low + lower_log6 > Q(3996722, 100000)
    assert 648*log_i0_high + 8*upper_log3 < Q(3999763, 100000)

    verify_threshold(Q(1, 20), 2, (1026, 3394, 7583))
    verify_threshold(Q(31, 1000), 1, (496, 2084, 9266))


if __name__ == "__main__":
    main()

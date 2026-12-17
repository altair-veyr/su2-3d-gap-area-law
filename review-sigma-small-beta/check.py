"""Independent rational audit of the OSA13/14 propagation and tube constants."""
from fractions import Fraction as Q
import re
from pathlib import Path

GRID = 10**105


def ceil_grid(x):
    return Q(-((-x * GRID) // 1), GRID)


def exp_bounds(x):
    assert 0 <= x < 128
    # Reduce to [0,1/2], then use a geometric bound on the positive tail.
    scale = 256
    y = x / scale
    term = total = Q(1)
    for k in range(1, 41):
        term *= y / k
        total += term
    tail = term * y / 41 / (1 - y / 42)
    return total**scale, (total + tail)**scale


def log_between_one_and_two(x):
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    # Enclose the argument first to keep fraction denominators bounded.
    lo, hi = Q(t * GRID // 1, GRID), ceil_grid(t)
    def partial(v):
        return 2 * sum(v**k / k for k in range(1, 102, 2))
    return partial(lo), partial(hi) + 2 * hi**103 / (103 * (1 - hi**2))


LOG2 = log_between_one_and_two(Q(2))


def negative_log_bounds(x):
    assert 0 < x <= 1
    k = 0
    while x < 1:
        x *= 2
        k += 1
    lo, hi = log_between_one_and_two(x)
    return k * LOG2[0] - hi, k * LOG2[1] - lo


def ratio(r):
    return (1 + r)**2 / (1 + r*r)


def radius(target):
    # Find the smallest grid point whose exact purity ratio covers target.
    assert 1 < target <= ratio(Q(1, 4))
    lo, hi = 0, GRID // 4
    a, b = target.numerator, target.denominator
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if b * (GRID + mid)**2 >= a * (GRID**2 + mid**2):
            hi = mid
        else:
            lo = mid
    return Q(hi, GRID)


def power_bounds(x, n):
    # Find adjacent grid points bracketing x^((n+1)/n).
    a = x.numerator**(n+1) * GRID**n
    b = x.denominator**(n+1)
    lo, hi = 0, 3 * GRID
    assert a <= b * hi**n
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if b * mid**n >= a:
            hi = mid
        else:
            lo = mid
    return Q(lo, GRID), Q(hi, GRID)


def slope_upper(r):
    assert 0 < r <= Q(1, 4)
    # -log(1/(1+r)) = log(1+r).
    log1pr = log_between_one_and_two(1 + r)[1]
    return ceil_grid((1 + r) / (1 - r) *
                     ((1 + r*r) * log1pr / r + r * negative_log_bounds(r)[1]))


def decimal(x, digits, upper):
    places = 10**digits
    ticks = -((-x * places) // 1) if upper else x * places // 1
    whole, part = divmod(ticks, places)
    return f"{whole}.{part:0{digits}d}"


def propagation(seed, requested, end=50):
    r = radius(ceil_grid(exp_bounds(seed)[1]))
    saved = {2: r}
    early = negative_log_bounds(r)[0] / 2
    for n in range(2, end):
        for _ in range(2):
            numerator = power_bounds((1 + r)**2, n)[1]
            denominator = 1 + power_bounds(r*r, n)[0]
            r = radius(numerator / denominator)
        r = power_bounds(r, n)[1]
        early = min(early, negative_log_bounds(r)[0] / (n + 1))
        if n + 1 in (4, 8):
            saved[n + 1] = r
    b = slope_upper(r)
    u = ceil_grid(r * exp_bounds(b / end)[1])
    c = b + slope_upper(u)
    assert r * exp_bounds(c / end)[1] <= Q(1, 4)
    tail = negative_log_bounds(r)[0] / end - c / (end - 1)
    m = min(early, tail)
    assert m > requested and 4*m > Q('2.562')
    for n, cap in ((2, '.0284'), (4, '.01'), (8, '.005')):
        assert saved[n] < Q(cap)
    print(f'{seed}  ' + '  '.join(decimal(saved[n], 12, True) for n in (2, 4, 8))
          + f'  {decimal(m, 9, False)}  {decimal(4*m, 9, False)}')


def cell_audit():
    logs = ('review-sigma-small-beta/cells_n2.txt', 'full-band-corrected/out/cells_n2.log')
    root = Path(__file__).resolve().parent.parent
    pattern = r'^CELL ([(\[])([\d.]+), ([\d.]+)\] ([\d.]+) < '
    cells = [re.findall(pattern, (root / path).read_text(), re.M) for path in logs]
    assert cells[0] == cells[1] and len(cells[0]) == 18
    end, ceiling = Q(0), Q(0)
    for i, (bracket, a, b, bound) in enumerate(cells[0]):
        assert Q(a) == end and Q(b) > end
        assert bracket == ('(' if i == 0 else '[')
        end, ceiling = Q(b), max(ceiling, Q(bound))
        expected = {Q('.50'): '.024798784190', Q('.60'): '.027604196120',
                    Q('.70'): '.049685635107'}
        if end in expected:
            assert ceiling == Q(expected[end])
            print(f'Archived closed-right coverage through {b}: {decimal(ceiling, 12, True)}')
    assert end == Q('.70')


def tube_audit():
    p, amplitude, ml = Q('.026'), Q('.18'), Q('2.562')
    def decays_below(x, cap):
        assert exp_bounds(x)[0] * cap > 1
    # Supremum handling at j=0,1 and after j=2. The dyadic ratio is < 1.
    decays_below(4*ml, Q('.0025'))
    decays_below(4*ml, Q(1, 2))
    assert 48 * Q('.01') == 96 * Q('.005') == Q('.48')
    decays_below(6*ml, Q('.002') * p)
    decays_below(3*ml/2, Q('.83') * p)
    assert Q('.83')**16 < Q('.052')
    assert Q('.01')**6 < Q('.052') * p**4
    assert exp_bounds(Q('.48'))[1] < Q('1.62')
    assert 2*amplitude + Q('.001') < Q('2.01')*amplitude
    assert Q('1.62')*(Q('2.01')*amplitude)**4 < Q('.028')
    assert Q('.052')*p**4 < Q('.001')**2 and Q('.028')*p**4 < Q('.001')
    for r, z, ucap, denominator in (
        (Q('.0284'), Q('.0284')**2, Q('.06'), Q('.883')),
        (Q('.001'), Q('.001'), Q('.01'), Q('.9')),
    ):
        assert 1 - ((1 - 2*z)/(1 + r))**2 < ucap
        assert 1 - 2*r - ucap > denominator
    base = 3*Q('.0284')**2/Q('.883')
    assert base < Q('.003') and 3*base/2 < amplitude*p
    assert (2*Q('.028') + Q('.052'))/Q('.9') < amplitude
    lo, hi = negative_log_bounds(p)
    assert lo/16 > Q('.228103')
    print('Tube inequalities: PASS')
    print('sigma lower-bound exponent in [' + decimal(lo/16, 12, False)
          + ', ' + decimal(hi/16, 12, True) + ']')


if __name__ == '__main__':
    cell_audit()
    print('seed  r2 upper  r4 upper  r8 upper  m lower  4m lower')
    for seed, requested in (('.024798784190', '1.038326'), ('.031', '.918745'),
                            ('.050', '.651140')):
        propagation(Q(seed), Q(requested))
    tube_audit()

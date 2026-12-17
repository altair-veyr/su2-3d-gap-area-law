"""Directed scalar checks for D=3 (standard library only)."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import factorial

GRID = 10**120


def down(x):
    return F(x * GRID // 1, GRID)


def exp_minus_lower(x):
    assert 0 <= x < 1
    # Alternating Taylor series, last term negative.
    return down(sum((-x)**k / factorial(k) for k in range(32)))


def log_lower(x):
    assert x > 0
    # Divide down, take a correctly rounded Decimal log, then step down.
    with localcontext() as ctx:
        ctx.prec = 100
        x_lower = Decimal(down(x).numerator) / Decimal(down(x).denominator)
        return F(x_lower.next_minus().ln().next_minus())


def display(x, upper=False):
    scale = 10**12
    value = -((-x * scale) // 1) if upper else x * scale // 1
    return f"{value // scale}.{value % scale:012d}" if value >= 0 else str(value)


def g_exact(p):
    assert 0 < p <= 1
    return 1 - (1-p)**2 / (2*p**2)


def g(p):
    return down(g_exact(p))


def directional_update(q):
    b1 = g(q)
    b2 = g(q**2 * b1)
    b3 = g(q**4 * b1**2 * b2)
    assert min(b1, b2, b3) > 0
    return b1, b2, b3


def psi(q):
    a, b, c = directional_update(q)
    return down(a**4 * b**2 * c)


def e_envelope(delta):
    a1 = delta
    b1 = a1**2 / (2*(1-a1)**2)
    a2 = 2*delta + b1
    b2 = a2**2 / (2*(1-a2)**2)
    a3 = 4*delta + 2*b1 + b2
    b3 = a3**2 / (2*(1-a3)**2)
    return 4*b1 + 2*b2 + b3


def rstation(q, s):
    earlier = []
    certified = []
    for j in range(8):
        if q <= F(1, 2):
            break
        t = s * 2**j
        delta = 1-q
        if 0 < delta <= F(1, 128):
            # Also use the monotone E(delta)/delta**2 from Lemma 4.4.
            c = e_envelope(delta) / delta**2
            assert c*q >= 1 and c*delta < 1
            published_tail = log_lower(1/(28*delta)) / t
            tighter_tail = log_lower(1/(c*delta)) / t
            certified.append((min(earlier + [published_tail]),
                              min(earlier + [tighter_tail])))
        earlier.append(log_lower(q / (1-q)) / t)
        if delta < F(1, 10**55):
            break
        q = psi(q)
    assert certified
    return certified[0][0], max(tight for _, tight in certified)


def grover_restart(q, s, directional=None):
    # A.2, before replacing the products by 1-7u.
    a, b, c = directional if directional is not None else (q, q, q)
    earlier = []
    for j in range(8):
        t = s * 2**j
        total = q if j == 0 else a**4*b**2*c
        if total <= F(1, 2) or min(a, b, c) <= 0:
            return None, None
        u = 1-min(a, b, c)
        if u <= F(1, 98):
            tail = log_lower(1/(49*u))/t
            return min(earlier + [tail]), j
        earlier.append(log_lower(total/(1-total))/t)
        a = g(total)
        b = g(b**4*c**2*a)
        if b <= 0:
            return None, None
        c = g(c**4*a**2*b)
    return None, None


def failure_octave(q):
    """Prop. 4.7(3): propagate an upper bound until failure is forced."""
    for octave in range(12):
        if q <= F(1, 2):
            return octave
        b1 = -down(-g_exact(q))
        b2 = -down(-g_exact(q**2 * b1))
        if b2 <= 0:
            return octave
        b3 = -down(-g_exact(q**4 * b1**2 * b2))
        if b3 <= 0:
            return octave
        q = -down(-(b1**4 * b2**2 * b3))
    raise AssertionError('No failure certified within the iteration budget')


def main():
    rows = [
        ('whole band', '0.0449'),
        ('(0,0.50]', '0.009579844755'),
        ('[0.50,1.425]', '0.009670890603'),
        ('(1.425,1.50)', '0.016781039253'),
        ('I1', '0.010128943967'),
        ('I2', '0.030952011481'),
        ('I3', '0.044888407760'),
    ]
    print('range | Delta upper | 1-Q upper | Grover Eq.14 | Grover A.2 restart (octave) | rStation A first tail | rStation A tighter tail')
    for name, seed in rows:
        q = exp_minus_lower(F(seed))
        delta = 1-q
        assert delta <= F(1, 19)
        direct = display(log_lower(F(2))/4) if delta <= F(1, 98) else '-'
        restart, octave = grover_restart(q, 4)
        lower, tight = rstation(q, 4)
        print(f'{name} | {seed} | {display(delta, upper=True)} | {direct} | '
              f'{display(restart) if restart is not None else "-"} (j={octave}) | '
              f'{display(lower)} | {display(tight)}')
    band_q = exp_minus_lower(F('0.0449'))
    hybrid, hybrid_octave = grover_restart(psi(band_q), 8, directional_update(band_q))
    assert hybrid is not None
    print(f'whole band: isotropic map then Grover A.2, squares >= 8: {display(hybrid)} (j={hybrid_octave} from side 8)')
    e_node = F('0.055111183994')
    p = exp_minus_lower(e_node)
    print(f'beta_W=2: 1-P_time(3;6,6) upper {display(1-p, upper=True)}')
    q6 = psi(p)
    assert q6 < 1 and q6 > F(1, 2)
    print(f'beta_W=2: 1-Q(6) upper {display(1-q6, upper=True)}')
    node_lower, node_tight = rstation(q6, 6)
    print(f'beta_W=2: rStation restart, sides >= 6: {display(node_lower)} / {display(node_tight)}')
    node_grover, octave = grover_restart(q6, 6, directional_update(p))
    print(f'beta_W=2: Grover restart, squares >= 6: {display(node_grover)} (j={octave})')
    print(f'beta_W=2: fixed 6x6 spectrum only, m >= {display(log_lower(p/(1-p))/3)}')
    print(f'beta_W=2: SA BH(f) uniform term (conditional) >= {display(log_lower(1/(F("12.9")*e_node))/3)}')
    print(f'D=3: delta thresholds Eq.14 <= 1/98, Cor. A <= 1/128, Prop. 4.7 <= 1/19.')
    for threshold, reported in [(F(1, 19), F('0.0415')), (F(1, 98), F('1.573'))]:
        first_tail, tighter_tail = rstation(1-threshold, 1)
        assert tighter_tail >= reported
        print(f'Prop. 4.7 replay at {threshold}: {display(first_tail)} / {display(tighter_tail)} (t_0=1)')
    print(f'Prop. 4.7 failure at 1/18: octave {failure_octave(F(17, 18))}')
    print('On the same band SA BH(f) uniform term from Delta <= 0.0449:',
          display(log_lower(1/(F('12.9')*F('0.0449')))/4))


if __name__ == '__main__':
    main()

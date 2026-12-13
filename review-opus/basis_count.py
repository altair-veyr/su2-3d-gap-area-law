"""Independent count of gauge-invariant spin networks on the periodic 2x2 slice, by electric
energy E = sum of doubled spins and by centre charge (the four electric sectors), and the
refined electric tail alpha of CFF4 at beta = 3/2.  Written from scratch.

Links: h(x,y): (x,y)->(x+1,y), v(x,y): (x,y)->(x,y+1), indices mod 2 (8 distinct links).
Singlet multiplicity at a 4-valent vertex with doubled spins a,b,c,d:
  #{J : J in a(x)b and J in c(x)d}  (Clebsch-Gordan series, doubled labels).
Charges: parity of the doubled spins on the links crossing the two dual cuts.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial

H = {(x, y): i for i, (x, y) in enumerate(product((0, 1), repeat=2))}
V = {(x, y): 4 + i for i, (x, y) in enumerate(product((0, 1), repeat=2))}


def incident(x, y):
    return (H[x, y], H[(x - 1) % 2, y], V[x, y], V[x, (y - 1) % 2])


def series(a, b):
    return set(range(abs(a - b), a + b + 1, 2))


def mult(a, b, c, d):
    return len(series(a, b) & series(c, d))


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for k in range(total + 1):
        for rest in compositions(total - k, parts - 1):
            yield (k,) + rest


def main(Emax=10, beta=Q(3, 2)):
    table = {}
    configs = {}
    for E in range(Emax + 1):
        for n in compositions(E, 8):
            m = 1
            for v in product((0, 1), repeat=2):
                m *= mult(*(n[e] for e in incident(*v)))
                if not m:
                    break
            if not m:
                continue
            assert E % 2 == 0
            cx = (n[H[1, 0]] + n[H[1, 1]]) % 2
            cy = (n[V[0, 1]] + n[V[1, 1]]) % 2
            sec = cx + 2 * cy
            table.setdefault(E, [0, 0, 0, 0])[sec] += m
            configs.setdefault(E, [0, 0, 0, 0])[sec] += 1
            if sec == 0:
                configs.setdefault(("neutral", E), []).append(n)
    cum = [0, 0, 0, 0]
    print("E : states per sector (neutral, cx, cy, both) | configurations")
    for E in sorted(k for k in table if isinstance(k, int)):
        cum = [a + b for a, b in zip(cum, table[E])]
        print(E, table[E], sum(table[E]), "| configs", configs[E], "| cumulative", cum, sum(cum))
    # Bessel ratios r_n = I_{n+1}/I_1 at beta (upper bounds, rational)
    def bessel(n, K=40):
        x = beta / 2
        term = x**n / factorial(n); tot = term
        for k in range(1, K + 1):
            term = term * x * x / (k * (k + n)); tot += term
        ratio = x * x / ((K + 1) * (K + 1 + n))
        return tot, tot + term * ratio / (1 - ratio)
    I1lo, _ = bessel(1)
    r_up = [bessel(n + 1)[1] / I1lo for n in range(Emax + 2)]
    neutral10 = configs[("neutral", 10)]
    best = max(neutral10, key=lambda n: _prod(r_up[k] for k in n if k))
    d10 = _prod(r_up[k] for k in best if k)
    print("neutral E=10 configurations:", len(neutral10))
    print("beta=3/2: r1^10 <= %.12e, r1^12 <= %.12e, max_{E=10, neutral} d_s <= %.12e at %s"
          % (r_up[1]**10, r_up[1]**12, d10, best))
    print("alpha = max(r1^12, max d_s) <= %.12e" % max(r_up[1]**12, d10))
    # r_n <= r_1^n check used for the tail D <= r_1^E
    print("r_n <= r_1^n (rigorous, 2<=n<=%d): %s" % (Emax, all(r_up[n] <= (bessel(2)[0] / bessel(1)[1])**n
                                                     for n in range(2, Emax + 1))))


def _prod(it):
    p = Q(1)
    for x in it:
        p *= x
    return p


if __name__ == "__main__":
    main()

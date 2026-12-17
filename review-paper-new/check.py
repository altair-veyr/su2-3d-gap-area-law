"""Independent scalar audit using outward Decimal intervals at 52 digits.

Basic operations use IEEE decimal directed rounding. Decimal exp, ln and
sqrt are correctly rounded to nearest; a neighbour on either side encloses
the exact value. The proof uses monotonicity of the propagation maps.
"""
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR

down = Context(prec=52, rounding=ROUND_FLOOR)
up = Context(prec=52, rounding=ROUND_CEILING)
near = Context(prec=52)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Decimal(lo)
        self.hi = self.lo if hi is None else Decimal(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        return Interval(down.add(self.lo, other.lo), up.add(self.hi, other.hi))

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        pairs = [(a, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(down.multiply(*p) for p in pairs),
                        max(up.multiply(*p) for p in pairs))

    def __truediv__(self, other):
        assert other.lo * other.hi > 0
        return self * Interval(down.divide(Decimal(1), other.hi),
                               up.divide(Decimal(1), other.lo))

    def transcendental(self, name):
        f = getattr(near, name)
        return Interval(near.next_minus(f(self.lo)), near.next_plus(f(self.hi)))

    def __pow__(self, exponent):
        return (exponent * self.transcendental("ln")).transcendental("exp")


I = Interval
one, two = I(1), I(2)


def log(x):
    return x.transcendental("ln")


def exp(x):
    return x.transcendental("exp")


def square(x):
    return x * x


def invert(x):
    w = exp(x) - one
    return w / (one + (one - square(w)).transcendental("sqrt"))


def transverse(r, q):
    v = invert(two * q * log(one + r) - log(one + r ** (two * q)))
    assert v.hi <= Decimal(".25")
    return I(v.hi)


def b(r):
    return (one + r) / (one - r) * ((one + square(r)) * log(one + r) / r - r * log(r))


def gap(seed, s, end, target, scaled=False):
    r = I(invert(I(seed)).hi)
    assert r.hi <= Decimal(".25")
    radii, finite = {}, []
    for n in range(s, end + 1):
        radii[n] = r.hi
        finite.append((-log(r) / I(n)).lo)
        if n < end:
            q = I(n + 1) / I(n)
            r = I((transverse(transverse(r, q), q) ** q).hi)
    U = I((r * exp(b(r) / I(end))).hi)
    assert U.hi <= Decimal(".25")
    c = I((b(r) + b(U)).hi)
    assert (r * exp(c / I(end))).hi <= Decimal(".25")
    tail = -log(r) / I(end) - c / I(end - 1)
    lower = I(min(*finite, tail.lo))
    if scaled:
        lower = lower * I(s)
    assert lower.lo > Decimal(target)
    print(f"s={s:5d} x={seed:>14s} N={end:5d} "
          f"{'s*m' if scaled else 'm'} > {down.quantize(lower.lo, Decimal('1e-12'))}")
    return radii


def upper(name, value, limit):
    assert value.hi < Decimal(limit), (name, value.hi, limit)
    print(f"{name}: upper {up.quantize(value.hi, Decimal('1e-18'))} < {limit}")


def lower(name, value, limit):
    assert value.lo > Decimal(limit)
    print(f"{name}: lower {down.quantize(value.lo, Decimal('1e-18'))} > {limit}")


def main():
    rows = [
        (".044889", 4, ".391332", 8),
        (".024798784190", 2, "1.038376", 4),
        (".031", 2, ".918745", 4),
        (".050", 2, ".651140", 4),
        (".055112", 3, ".427936", 6),
        (".044888407760", 4, ".391336", 8),
        (".005695761148", 4, ".930339", 8),
        (".009670890603", 4, ".796136", 8),
        (".016781039253", 4, ".654766", 8),
        (".010128943967", 4, ".784346", 8),
        (".030952011481", 4, ".493599", 8),
    ]
    for seed, s, target, L in rows:
        rr = gap(seed, s, 50, target)
        assert (I(L) * I(target)).lo >= Decimal("2.562")
        for n, cap in [(L//2, ".0284"), (L, ".01"), (2*L, ".005")]:
            assert rr[n] < Decimal(cap)
    # Here N=s. As s increases U, c and s/(s-1) decrease, so the
    # domain tests and the s-scaled tail lower bound extend uniformly.
    gap(".1301", 20000, 20000, ".000084", scaled=True)
    # v2 Lemma 3.2 and Lemma 5.2, using the exact tight map.
    def doubling_phi(x):
        return -log(one - square(exp(x) - one) / two)

    z = I(".024798784190")
    A = doubling_phi(z)
    B = doubling_phi(two*z + A)
    C = doubling_phi(I(4)*z + two*A + B)
    upper("v2 low-beta e(4)", C, ".005695761148")
    upper("v2 low-beta Delta(4)", I(4)*A + two*B + C, ".009561648992709")

    # Independent size changes: the older max-only map and the paper's
    # sharper two transverse steps followed by the time step.
    q = I(5)/I(3)
    r = I(invert(I(".055111183994")).hi)
    v = transverse(transverse(r, q), q)**q
    upper("e(5) via manuscript", two*log(one+v)-log(one+square(v)), ".033876918202")
    for _ in range(2):
        r = I(invert(two*q*log(one+r)).hi)
    upper("e(5) via max-only steps and printed seed", two*log(one+r**q), ".033876918202")
    p = I(".026")
    for L, target in [(4, ".228103"), (6, ".1013"), (8, ".0570")]:
        lower(f"tension L={L}", -log(p)/I(L*L), target)
    lower("flux exponent", -log(I(".00028"))/I(64), ".127823")
    D = (I(".0449") + I(".01655") * square(I(".58"))) / I(8)
    print(f"flux D: {D.lo} .. {D.hi}")
    upper("flux w", square(square(exp(I(5)*D)-one)), ".0000010545")
    r = I(".0284")
    upper("base C", one-square((one-two*square(r))/(one+r)), ".06")
    upper("base D", I(3)*square(r)/I(".883"), ".003")
    upper("step thermal ratio", exp(I("-15.372"))/p, ".002")
    upper("step excess j=2", I(192)*exp(I("-10.248")), ".48")
    upper("step exp", exp(I(".48")), "1.62")
    upper("step widened flux", I("1.62")*square(square(I("2.01")*I(".18"))), ".028")
    upper("step half-time ratio", exp(I("-3.843"))/p, ".83")
    upper("step half-time power", I(".83")**I(16), ".052")
    upper("step base half-time power", I("1e-12")/square(square(p)), ".052")
    upper("step C", one-square((one-two*I(".001"))/(one+I(".001"))), ".01")
    upper("step D", (I(".056")+I(".052"))/I(".9"), ".18")
    assert Decimal(".0449")-Decimal(".044888407760") == Decimal(".000011592240")
    assert Decimal(".031")-Decimal(".027604196120") == Decimal(".003395803880")
    assert Decimal(".050")-Decimal(".049685635107") == Decimal(".000314364893")
    assert Decimal(".34765625") == Decimal(89)/Decimal(256)
    print("Three seed margins and N(1/4)=89/256 verified exactly.")


if __name__ == "__main__":
    main()

"""Directed interval checks for the fixed-lattice BH application."""
from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from pathlib import Path
import re

DOWN = Context(prec=60, rounding=ROUND_FLOOR)
UP = Context(prec=60, rounding=ROUND_CEILING)
NEAR = Context(prec=60, rounding=ROUND_HALF_EVEN)


@dataclass(frozen=True)
class Interval:
    lo: Decimal
    hi: Decimal

    def __add__(self, value):
        other = point(value)
        return Interval(DOWN.add(self.lo, other.lo), UP.add(self.hi, other.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, value):
        return self + (-point(value))

    def __rsub__(self, value):
        return point(value) + (-self)

    def __mul__(self, value):
        other = point(value)
        endpoints = [(a, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(
            min(DOWN.multiply(a, b) for a, b in endpoints),
            max(UP.multiply(a, b) for a, b in endpoints),
        )

    __rmul__ = __mul__

    def __truediv__(self, value):
        other = point(value)
        assert not other.lo <= 0 <= other.hi
        return self * Interval(DOWN.divide(1, other.hi), UP.divide(1, other.lo))

    def __rtruediv__(self, value):
        return point(value) / self

    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        result, factor = point(1), self
        while exponent:
            if exponent % 2:
                result *= factor
            exponent //= 2
            if exponent:
                factor *= factor
        return result

    def monotone(self, operation):
        # Decimal exp, ln and sqrt are correctly rounded to nearest.
        # Enclose each rounded result with its two adjacent decimals.
        f = getattr(NEAR, operation)
        return Interval(NEAR.next_minus(f(self.lo)), NEAR.next_plus(f(self.hi)))

    def exp(self):
        return self.monotone("exp")

    def log(self):
        assert self.lo > 0
        return self.monotone("ln")

    def sqrt(self):
        assert self.lo > 0
        return self.monotone("sqrt")


def point(value):
    if isinstance(value, Interval):
        return value
    assert isinstance(value, (str, int, Decimal))
    exact = Decimal(value)
    return Interval(exact, exact)


def outward(value, places):
    quantum = Decimal(f"1e-{places}")
    return (
        DOWN.quantize(value.lo, quantum),
        UP.quantize(value.hi, quantum),
    )


def show(label, value, places=14):
    lo, hi = outward(value, places)
    print(f"{label} in [{lo}, {hi}]")


def above(value, bound):
    assert value.lo > Decimal(bound), (value, bound)


def below(value, bound):
    assert value.hi < Decimal(bound), (value, bound)


def eta(defect):
    excess = defect.exp() - 1
    return excess / (1 + (1 - excess**2).sqrt())


def omega(defect):
    return 2 * eta(defect)**2


def defect_step(value, sharp=False):
    def doubling(defect):
        return 2 * (1 + eta(defect)**2).log() if sharp else omega(defect)

    first = doubling(value)
    y1 = 2 * value + first
    second = doubling(y1)
    y2 = 2 * y1 + second
    third = doubling(y2)
    return y1, y2, third, 4 * first + 2 * second + third


C = point("0.001615")
D = point("0.01655")
P0 = point("0.23284")
THETA_MAX = point("0.8901")
GROWTH = point("12.9")
LOG2 = point(2).log()


def check_band():
    print("Bande / bands")
    paper = Path(__file__).resolve().parents[1] / "paper-2026" / "paper.tex"
    cell_table = paper.read_text().split(r"\label{tab:cells}", 1)[1]
    rows = re.findall(r"^\$\[(1\.\d+),(1\.\d+)\]\$ & (0\.\d+) &", cell_table, re.M)
    cells = [tuple(map(Decimal, row)) for row in rows]
    assert len(cells) == 33
    print("  33 celle del paper / 33 cells from the paper")
    for band, left, right, expected, gap, flat, strong in (
        (1, "1.50", "1.63", "0.010128943967", "0.5087", "0.0635", "0.0896"),
        (2, "1.63", "1.76", "0.030952011481", "0.2295", "0.0286", "0.0547"),
        (3, "1.76", "1.80", "0.044888407760", "0.1365", "0.0170", "0.0431"),
    ):
        start, stop = Decimal(left), Decimal(right)
        band_cells = [(a, b, x) for a, b, x in cells if start <= a < b <= stop]
        assert band_cells[0][0] == start and band_cells[-1][1] == stop
        assert all(cell[1] == following[0] for cell, following in zip(band_cells, band_cells[1:]))
        a, b, seed = max(band_cells, key=lambda cell: cell[2])
        assert seed == Decimal(expected) and seed < Decimal("0.05")
        theta = GROWTH * point(seed)
        rate = -theta.log()
        if band == 3:
            below(theta, "0.5791")
        print(f"I{band}: X <= {seed} (max cell [{a}, {b}])")
        show("  theta(x0)", theta, 12)
        for label, value, claimed in (
            ("m", rate / 4, gap),
            ("sigma_flat", rate / 32, flat),
            ("sigma_plus", (rate + point("0.835")) / 32, strong),
        ):
            above(value, claimed)
            show(f"  {label}", value, 12)


def check_defect():
    print("\nDifetti, eccesso e slab / defects, excess and slabs")
    for x, psi_cap, phi_cap in (
        ("0.069", "12.9", "19.89"),
        ("0.05", "11.03", "17.71"),
        ("0.0740538", None, None),
    ):
        seed = point(x)
        y1, y2, psi, phi = defect_step(seed)
        below(y2 - LOG2, "0")
        show(f"  Psi({x})/x^2", psi / seed**2)
        show(f"  Phi({x})/x^2", phi / seed**2)
        if psi_cap is None:
            below(psi / seed, "1")
        else:
            below(psi / seed**2, psi_cap)
            below(phi / seed**2, phi_cap)

    seed = point("0.069")
    y1, y2, _, _ = defect_step(seed)
    for argument, cap in (
        (seed, "0.51832"), (y1, "1.09990"), (y2, "2.53905")
    ):
        below(eta(argument) / seed, cap)
    for argument, cap in (
        (seed, "0.001615"), (y1, "0.00732")
    ):
        below((eta(argument) / seed / GROWTH)**2, cap)
    for argument, cap in (
        (seed, "0.0032288"), (y1, "0.0145396")
    ):
        below(omega(argument) / (GROWTH * seed)**2, cap)

    # After the terms with i=0,1,2, bound the rest by their first
    # exponential factor and sum only the weights geometrically.
    a = THETA_MAX
    series = (1 + a**2 / 8 + a**6 / 64 + a**14 / (64 * 7)) / 8
    excess_cap = point("0.11953") * series
    below(point("19.89") / GROWTH**2, "0.11953")
    below(excess_cap, "0.01655")
    show("  delta_c coefficient", excess_cap)

    x = seed
    slab_sum = point(0)
    for k in range(10):
        _, _, next_x, phi = defect_step(x, sharp=True)
        if k >= 3:
            slab_sum += phi / 8**(k - 2)
        x = next_x
        if k <= 4:
            show(f"  sharp X{k+1}", x, 12)
        # Once the decreasing tail is below 1e-8, bound its sum
        # by a geometric series without evaluating tiny defects.
        if k >= 4 and x.hi < Decimal("0.00000001"):
            slab_sum += point("19.89") * x**2 / (7 * 8**(k - 2))
            break
    else:
        raise AssertionError("decreasing defect tail was not reached")
    below(slab_sum, "0.00073051")
    show("  sharp delta_4 upper bound", slab_sum)

    for x, psi_cap, omega_cap in (
        ("0.1049", "2.72", "0.5593"),
        ("0.0116", "2.06", "0.5059"),
    ):
        seed = point(x)
        y1 = 2 * seed + omega(seed)
        below(omega(y1) / seed**2, psi_cap)
        below(omega(seed) / seed**2, omega_cap)
    chi = point("0.3602") * a**2
    slab_cap = (2 * point("0.5593") + point("2.72")) / point("2.72")**2
    below(slab_cap, "0.518842")
    below(slab_cap * (1 + chi**2 / 4 + chi**6 / 12) / 4, "0.13236")
    below(((point("0.266") * chi).exp() - 1) / chi, "0.28")
    below(((point("0.133") * chi).exp() - 1) / chi, "0.14")
    chi = point("0.03") * a**2
    slab_cap = 2 * point("0.1202") + 1 / point("2.06")
    below(slab_cap * (1 + chi**2 / 3) / 4, "0.1826")
    below((2 * point("0.0032288") + point("0.0145396")) / point("0.03") / 4 +
          slab_cap * chi / 12, "0.1826")
    below(eta(point("0.00286")) / point("0.00286"), "0.5008")
    below((point("0.0116").exp() - 1) / point("0.0116"), "1.006")
    below(((point("0.3652") * chi).exp() - 1) / chi, "0.367")
    above(-point("0.3602").log(), "1.021")
    above(-point("0.03").log(), "3.5065")
    above(-C.log(), "6.42")
    above(LOG2 / D, "41.8")


def check_vortex():
    print("\nTubi e tensione / tubes and tension")
    above(2 * (-THETA_MAX.log()) - P0, "0")
    rate = -THETA_MAX.log()
    below(4 * D / point(1).exp() * (1 + point("0.835") / rate) / (2 * rate), "0.855")
    below(4 * (point("0.51832") + point("1.09990") + point("2.53905")) / GROWTH, "1.29")
    start = C + point("0.01464") / (1 - point("0.01464") * THETA_MAX**2)
    below(start, "0.01643")
    show("  vortex start coefficient", start)
    levels = list(map(point, (
        "4.3414", "11.3558", "35.5848", "128.3243",
        "495.6445", "1962.8155", "7829.1628",
    )))
    initial = -point("0.01643").log() + P0 - levels[0]
    above(initial, "0")
    show("  initial margin", initial)
    margins = []
    for j, (energy, next_energy) in enumerate(zip(levels, levels[1:])):
        length = 4 * 3**j
        thermal = (-P0 * 2**j).exp()
        y = length * (-energy).exp()
        z1 = y + (C * thermal)**(2 * length) / 2
        z2 = z1**4 * (8 * length * D * thermal).exp()
        below(z2, "0.5")
        step = 2 * ((C * thermal**2)**(length // 2) + 2 * z2 / (1 - 2 * z2)) / length
        margin = -step.log() - next_energy
        above(margin, "0")
        margins.append(margin)
        print(f"  E{j}={energy.lo}, E{j+1}={next_energy.lo}")
        show("    z2", z2)
        show("    step margin", margin)
    show("  minimum step margin", Interval(min(m.lo for m in margins), min(m.hi for m in margins)))

    # Closed affine loss sum: sum (a+b*j)/4^(j+1), j>=6.
    a = 3 * point(4).log() + point("4.01").log()
    b = 3 * point(3).log()
    tail_floor = levels[-1] / 4**6 - ((a + 6 * b) / 3 + b / 9) / 4**6
    above(tail_floor, "1.909266")
    below(levels[-1] / 4**6, "1.912")
    for j, energy in enumerate(levels):
        above(energy / 4**j, str(P0.lo + Decimal("1.67")))
    show("  closed tail floor", tail_floor)
    show("  closed tail margin above target", tail_floor - P0 - point("1.67"))

    # Uniform tail prerequisites; their monotone comparison is in the report.
    j = 6
    length = 4 * 3**j
    thermal = (-P0 * 2**j).exp()
    below(8 * length * D * thermal, "0.000131")
    below(3 * thermal, "1")
    above(P0 * length / 2**j, "10.6")
    below((point(-2) * 4**j).exp(), "0.000001")
    below((point(-19) * 4**j).exp(), "0.000001")
    below((1 + point("0.000001"))**4 * length**4 *
          (-point("7.6") * 4**j + point("0.000131")).exp(), "0.000001")
    below(4 * (1 + point("0.000001"))**4 *
          point("0.000131").exp() / (1 - point("0.000002")) +
          point("0.000002") * point("0.000131").exp(), "4.01")

    # Proposition 18.7 uses only the one-step map and a scalar induction.
    flat_z2 = point("0.06601")**4 * point("0.835").exp()
    below(point("0.066") + C**8 / 2, "0.06601")
    below(flat_z2, "0.0000438")
    below(C**2 + 2 * flat_z2 / (1 - 2 * flat_z2), "0.0000904")
    max_mtheta = 1 / (point(1).exp() * (-THETA_MAX.log()))
    below(max_mtheta, "3.163")
    # For dyadic m>=2, the maximum occurs at m=8:
    # f(2m)/f(m)=2 theta^m is decreasing in m.
    above(2 * THETA_MAX**4, "1")
    below(2 * THETA_MAX**8, "1")
    below(8 * THETA_MAX**8, "3.153")
    below(16 * D * point("3.153"), "0.835")
    below(D * max_mtheta, "0.0523")
    below((point("0.0165") + C) / 2, "0.00906")
    below(point("0.1324") * THETA_MAX**2, "0.1049")
    below(point("2.72") * point("0.1324"), "0.3602")
    below(point("2.06") * point("0.0145396"), "0.03")
    below(point("0.0032288") * THETA_MAX**2, "0.00286")
    above(point("0.1202") * point("0.03") - point("0.0032288"), "0")
    below(point("0.5059") / point("2.06")**2, "0.1202")
    below(point("0.5008") * point("0.1202"), "0.0613")
    below(point("0.00906") * point("0.0523").exp(), "0.0096")

    # Flat tubes of 18.17(c), separate from the cubic tail.
    below(point("0.03") * (point("8.173") * point("3.153") + THETA_MAX**4), "0.7936")
    below(point("0.732") * point("0.7936") *
          (1 + point("0.01884") / 2 + point("0.01884")**3 / 2) / 2, "0.294")
    below(point("1.006") / point("2.06"), "0.489")
    e0 = point("7.61136")
    below((2 * e0 / point("3.97") + 1) * (-e0).exp(), "0.0024")
    below(4 * point("0.0613")**8 * (-3 * e0).exp(), "0.0000002")
    below((1 + point("0.0000001"))**2 * point("0.0024")**2 *
          (point("0.732") * point("0.7936")).exp(), "0.000011")
    below((1 + point("0.0000001"))**2 / (1 - point("0.000022")) +
          point("0.489")**4 / 32, "1.0025")
    below(point("4.01") * point("0.0024") *
          (point("0.732") * point("0.7936")).exp(), "1")
    below(point("4.01").log() + point("0.294"), "1.71")


def check_comparison():
    print("\nConfronto locale / local comparison")
    x = point("0.1446")
    r = ((1 + x)**8 - 1 - 8 * x) / (8 * x**2)
    below(r, "4.718")
    below(2 * point("4.74").sqrt() + (point("0.11") / point("1.11")).sqrt(), "4.67")
    delta = point("0.08348")
    q = (point("1.25") * delta).exp()
    below(q, "1.11")
    show("  Q at delta=0.08348", q)
    below(point("4.84") * (q * (q - 1) / delta).sqrt(), "5.86")
    below((q + 1) / delta.sqrt(), "7.31")
    below(point("7.31") * point("0.1324").sqrt(), "2.71")
    above(4 / point(49) * (-point(6) * LOG2 / 7).exp(), "0.045")
    above(point("22.3") * point("0.045"), "1")
    print("  Tutti i controlli superati / All checks passed")


if __name__ == "__main__":
    check_band()
    check_defect()
    check_vortex()
    check_comparison()

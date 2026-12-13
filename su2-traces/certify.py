"""Outward enclosures for 2j <= 2 in the variational subspace, beta = 1/2 or 1."""
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import factorial, inf, isqrt, nextafter
import ctypes

import numpy as np

from trace import ELECTRIC_CUT, array, library, states

DIGITS = 48
S = 10**DIGITS
N = 20


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    @classmethod
    def enclose(cls, value):
        if isinstance(value, cls):
            return value
        number = Fraction(value)
        floor, rest = divmod(S*number.numerator, number.denominator)
        return cls(floor, floor + bool(rest))

    def __add__(self, other):
        other = self.enclose(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.enclose(other)

    def __rsub__(self, other):
        return self.enclose(other) + -self

    def __mul__(self, other):
        other = self.enclose(other)
        products = (self.lo*other.lo, self.lo*other.hi,
                    self.hi*other.lo, self.hi*other.hi)
        return Interval(min(products)//S, -(-max(products)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.enclose(other)
        assert other.lo > 0
        return self * Interval(S*S//other.hi, -(-S*S//other.lo))

    def __pow__(self, power):
        assert isinstance(power, int) and power >= 0
        result = self.enclose(1)
        base = self
        while power:
            if power % 2:
                result *= base
            power //= 2
            if power:
                base *= base
        return result

    def sqrt(self):
        assert self.lo >= 0
        return Interval(isqrt(S*self.lo), isqrt(S*self.hi)+1)

    def upper(self):
        return Interval(self.hi, self.hi)

    def lower(self):
        return Interval(self.lo, self.lo)

    def abs_upper(self):
        return Interval(max(-self.lo, self.hi), max(-self.lo, self.hi))

    def log(self):
        assert self.lo > 0
        z = (self-1)/(self+1)
        abs_z = z.abs_upper()
        assert abs_z.hi < S
        square, term = z*z, z
        value = self.enclose(0)
        for k in range(40):
            value += 2*term/(2*k+1)
            term *= square
        remainder = 2*abs_z**81/81/(1-abs_z**2)
        return value + Interval(-remainder.hi, remainder.hi)

    def fmt(self, places=14):
        quantum = 10**(DIGITS-places)

        def decimal(n):
            whole, rest = divmod(abs(n), 10**places)
            sign = "-" if n < 0 else ""
            return f"{sign}{whole}.{rest:0{places}d}"

        return decimal(self.lo//quantum), decimal(-(-self.hi//quantum))


I = Interval.enclose
ZERO = I(0)


@cache
def bessel(order, beta):
    x = beta/2
    term = x**order / factorial(order)
    total = term
    for k in range(1, 41):
        term *= x*x/(k*(k+order))
        total += term
    ratio = x*x/(41*(41+order))
    remainder = term*ratio/(1-ratio)
    return I(total) + Interval(0, I(remainder).hi)


@cache
def ratio(n, beta):
    return bessel(n+1, beta)/bessel(1, beta)


@cache
def c0(beta):
    return 2*bessel(1, beta)/beta


def geometric(beta, start, d_power, t):
    x = beta/2
    first = (start+1)**d_power * (x**start/factorial(start+1))**t
    quotient = Fraction(start+2, start+1)**d_power * (x/(start+2))**t
    return I(first/(1-quotient)).upper()


@cache
def exp(beta):
    term, total = Fraction(1), Fraction(1)
    for k in range(1, 41):
        term *= beta/k
        total += term
    q = beta/41
    return I(total) + Interval(0, I(term*q/(1-q)).hi)


@cache
def eta(beta):
    return (exp(beta)*c0(beta)*geometric(beta, N+1, 2, 1)).upper()


def fuse(a, b, size):
    return range(abs(a-b), min(a+b+1, size), 2)


@cache
def commutator_moments():
    # Integral of chi_n([U,V]) chi_2(U) chi_2(V), with doubled spin labels.
    # The class coordinate of the commutator is 1 - 2*t.
    moments, semicircle, uniform = [], Fraction(1), Fraction(1)
    for k in range(N+1):
        moments.append((semicircle*(Fraction(4, 2*k+4)-1))**2*uniform)
        semicircle *= Fraction(2*k+3, 2*k+4)
        uniform *= Fraction(2*k+2, 2*k+3)
    prev, curr = [], [1]
    result = []
    for n in range(N+1):
        result.append(I(sum(c*m for c, m in zip(curr, moments))))
        if n == N:
            break
        nxt = [0]*(len(curr)+1)
        for k, coeff in enumerate(curr):
            nxt[k] += 2*coeff
            nxt[k+1] -= 4*coeff
        for k, coeff in enumerate(prev):
            nxt[k] -= coeff
        prev, curr = curr, nxt
    return result


class SpatialInterval:
    def __init__(self, area, beta):
        self.area = area
        self.beta = beta
        self.size = N+5
        self.r = [ratio(n, beta) if n <= N else ZERO for n in range(self.size)]
        self.c = [(n+1)*r for n, r in enumerate(self.r)]

    @cache
    def powers(self, count):
        return [r**count for r in self.r]

    @cache
    def entry(self, kind, a=0, b=0, strip_area=0):
        n = self.size
        area = self.area
        if kind == "strip":
            u, v = self.powers(strip_area), self.powers(area-strip_area)
            return sum(u[i]*v[j] for i in range(n) for j in fuse(i,a,n)
                       if j in fuse(i,b,n))
        if kind == "crossed":
            assert a == b == 2
            return sum((j+1)*p*m for j, (p,m) in
                       enumerate(zip(self.powers(area), commutator_moments())))
        if kind == "rectangle":
            u, v = self.powers(2), self.powers(area-2)
            return sum(u[j]*v[i]*Fraction(j+1,i+1)
                       for i in range(n) for j in fuse(i,a,n))

        def insert(i, label):
            return sum(self.c[j] for j in fuse(i,label,n))/(i+1)

        if kind == "plaq":
            return sum(p*insert(i,a)*insert(i,b) for i,p in enumerate(self.powers(area-2)))
        if kind == "mixed":
            return sum(p*insert(i,a) for i,p in enumerate(self.powers(area-1))
                       if i in fuse(i,b,n))
        assert kind == "same"
        return sum(p*sum(self.c[k] for j in fuse(i,a,n) for k in fuse(j,b,n))/(i+1)
                   for i,p in enumerate(self.powers(area-1)))

    def matrix(self, block):
        side = isqrt(self.area)
        return np.array([[self.pair(row, col, side) for col in block] for row in block],
                        dtype=object)

    def pair(self, row, col, side):
        ki, di, pi, a, _, _ = row
        kj, dj, pj, b, _, _ = col
        if ki == kj == "wind":
            if di == dj:
                return self.entry("strip", a, b, (pi-pj) % side * side)
            return self.entry("crossed", a, b)
        if ki == "wind":
            return self.entry("mixed", b, a)
        if kj == "wind":
            return self.entry("mixed", a, b)
        return self.entry("same" if pi == pj else "plaq", a, b)


library.electric_trace_upper.argtypes = [ctypes.c_int, ctypes.c_int, array]
library.electric_trace_upper.restype = ctypes.c_double


def check_electric_kernel():
    weight = nextafter(1., inf)
    for L in (2, 3):
        row = np.empty((1,1))
        library.electric_rows(L,0,np.array([weight]),row,1)
        actual = Fraction.from_float(library.electric_trace_upper(L,1,row))
        assert actual >= Fraction.from_float(weight)**(2*L*L)


@cache
def electric_upper(L, beta, t):
    cut = ELECTRIC_CUT
    weights = [(n+1)*ratio(n,beta)**t for n in range(cut+1)]
    binary_upper = np.array([nextafter(float(Fraction(w.hi,S)), inf) for w in weights])
    count = (cut+1)**L
    rows = np.empty((count,count))
    library.electric_rows(L, cut, binary_upper, rows, 1)
    upper = I(Fraction.from_float(library.electric_trace_upper(L,count,rows))).upper()
    tail = geometric(beta, cut+1, 3, t)
    links = 2*L*L
    tail *= links * (sum((n+1)**2*w for n,w in enumerate(weights))+tail)**(links-1)
    return (upper+tail).upper()


def trace(mat):
    return sum(np.diag(mat))


def trace_power(mat, t):
    square = mat @ mat
    return trace(square) if t == 2 else np.sum(square*mat.T)


def squared_norm(data):
    return sum(x.abs_upper()**2 for x in data.flat)


def roots(block, beta):
    return np.array([(ratio(n,beta)**length).sqrt() for _,_,_,n,length,_ in block],
                    dtype=object)


def sandwich(mat, diagonal):
    return diagonal[:,None] * mat * diagonal


def purity(reserved):
    # The residual maximizes squared masses when added to the largest lower
    # endpoint. The first entry is for sector 00.
    fixed = [mass.lower() for mass in reserved]
    free = 1-sum(fixed)
    assert free.lo >= 0 and fixed[0].lo >= max(x.hi for x in fixed[1:])
    return -((fixed[0]+free)**2 + sum(x**2 for x in fixed[1:])).log()


def bounds(L, beta):
    area = L*L
    space = SpatialInterval(area,beta)
    second = SpatialInterval(area,2*beta)
    eps = eta(beta)
    chosen = states(L,2,wind=True)
    rhalf = ratio(1,beta)
    assert rhalf.lo >= I(beta/6).hi
    finite, leak, leak_a = ZERO, ZERO, ZERO
    center_mass = []
    for center in range(3):
        block = [state for state in chosen if state[-1] == center]
        root = roots(block,beta)
        W = space.matrix(block)
        scale = (c0(2*beta)/c0(beta)**2*(1+eps)**2/(1-eta(2*beta)))**area
        W2 = second.matrix(block)*scale
        B = sandwich(W,root)
        V = sandwich(W2 - W@W,root)
        tr = trace_power(B,L)
        finite += tr
        center_mass.append(tr)
        energy = 4 if L == 2 else (6 if center == 0 else 5)
        dmax = rhalf**energy
        if L == 3 and center == 0:
            shell = 18*space.entry("rectangle",1)**2 + 6*space.entry("strip",1,1,3)**2
            u = (rhalf**8*V[0,0] + (dmax-rhalf**8)*shell).upper()
            v = (dmax*trace(V[1:,1:])).upper()
            leak += u+v
            leak_a += (B[0,0]*u + 2*squared_norm(B[0,1:]).sqrt()*(u*v).sqrt()
                       + squared_norm(B[1:,1:]).sqrt()*v)
        else:
            leak += dmax*trace(V)
            leak_a += dmax*np.sum(B*V.T)

    def discarded(t):
        sum_in = sum(((n+1)*ratio(n,beta)**t)**length for _,_,_,n,length,_ in chosen)
        beta_t = t*beta
        moment_space = SpatialInterval(area,beta_t)
        moment = sum(moment_space.powers(area)) / (1-eta(beta_t))**area
        moment *= ((1+eps)**t*c0(beta_t)/c0(beta)**t)**area
        return (moment*(electric_upper(L,beta,t)-sum_in)).upper()

    c2 = discarded(2)
    if L == 2:
        correction = 2*leak+c2
    else:
        operator = (exp(beta)/c0(beta)*(1+eps))**area * rhalf**5
        norm_c = min(c2.sqrt().upper(), operator.upper(), key=lambda x: x.hi)
        correction = 3*(leak_a+norm_c*leak)+discarded(3)

    z_min = (finite/(1+eps)**(L*area)).lower()
    z_max = ((finite+correction)/(1-eps)**(L*area)).upper()
    masses = [m/((1+eps)**(L*area)*z_max) for m in center_mass]
    first_purity = purity(masses)

    rect = SpatialInterval(2*area,beta)
    wind = np.array([[rect.entry("strip",1,1,((i-j)%(2*L))*L)*rhalf**L
                      for j in range(2*L)] for i in range(2*L)], dtype=object)
    rect_denominator = (1+eps)**(2*L*area)*z_max**2
    rect_vac = sum(rect.powers(2*area))**L / rect_denominator
    rect_mass = trace_power(wind,L) / rect_denominator
    second_purity = purity([rect_vac,rect_mass])

    large = SpatialInterval(4*area,beta)
    trial = states(2*L,2,wind=False)
    trial_b = sandwich(large.matrix(trial),roots(trial,beta))
    vector = trial_b[0,:].copy()
    vector[0] = I(1)
    rayleigh = (vector @ trial_b @ vector)/(vector @ vector)
    large_lower = (rayleigh/(1+eps)**(4*area))**(2*L)

    delta_lo = (4*first_purity+2*second_purity).lower()
    delta_hi = (z_max**8/large_lower).log().upper()
    bulk = 3*L**3*c0(beta).log()
    return {
        "logZhat": Interval(z_min.log().lo,z_max.log().hi),
        "logZ": Interval((bulk+z_min.log()).lo,(bulk+z_max.log()).hi),
        "logZhat_doubled_lower": large_lower.log().lower(),
        "delta": Interval(delta_lo.lo,delta_hi.hi),
        "trace_correction_upper": correction.upper(),
        "eta_upper": eps,
    }


if __name__ == "__main__":
    check_electric_kernel()
    for beta in (Fraction(1,2),Fraction(1)):
        for L in (2,3):
            print(f"beta={beta}, L={L}", flush=True)
            for key, value in bounds(L,beta).items():
                print(f"{key} {' '.join(value.fmt(32 if key == 'eta_upper' else 14))}",
                      flush=True)

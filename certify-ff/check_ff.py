"""Weak full-seed enclosures and the outward-rounded tight FF map."""
from fractions import Fraction
import sys

from trace22 import I, Interval, SpatialInterval, bounds, check_electric_kernel, eta, exp
from certify import S


def capped(x, ceiling=1):
    return min(I(ceiling).upper(), max(I(0), x.upper(), key=lambda v: v.hi),
               key=lambda v: v.hi)


def exp_upper(x):
    endpoint = Fraction(x.hi, S)
    magnitude = abs(endpoint)
    steps = max(1, -(-magnitude.numerator//magnitude.denominator))
    value = exp(magnitude/steps)**steps
    return (value if endpoint >= 0 else I(1)/value).upper()


def log_upper(x):
    assert x.hi > 0
    endpoint = Fraction(x.hi, S)
    scale = 0
    while endpoint >= 2:
        endpoint /= 2
        scale += 1
    while endpoint < 1:
        endpoint *= 2
        scale -= 1
    return (I(endpoint).log()+scale*I(2).log()).upper()


def L(r):
    return (1+r*r).log().upper()


def G(s, r, label):
    v = capped((1+r*r)*exp_upper(s)-1)
    if v.hi >= S:
        raise ValueError(label)
    return log_upper(I(1)/(1-v*v))


def ff(x, y, z, r0, r1, r2, r3, r4, R):
    a = G(z, r2, "a")
    gy = G(y, r1, "gy")
    B = 2*z+a+2*L(r3)
    rb = capped(2*r2*r2*exp_upper(gy))
    b = G(B, rb, "b")
    C = 2*B+b+2*L(capped(2*r3*r3*exp_upper(gy)))
    gx = G(x, r0, "gx")
    d = G(2*y+gy+2*L(r4), capped(2*r1*r1*exp_upper(gx)), "d2_42")
    c = G(C, capped(2*rb*rb*exp_upper(d)), "c")
    return (4*a+2*b+c+8*log_upper(1+R)).upper()


def vacuum(beta, area, t, m):
    values = SpatialInterval(area, beta).powers(area)
    val = sum((-1)**(m*n)*r for n, r in enumerate(values))
    assert val.lo > 0
    return ((val/(1+eta(beta))**area)**t).lower()


def trial(beta):
    torus = ((4, 2), (4, 4), (8, 4), (16, 4))
    z0 = [bounds(beta, t)[0](0).upper() for t in (2, 4)]
    z0.extend((z0[-1]**2, z0[-1]**4))
    if beta == Fraction(3, 2):
        z0[-1] = exp_upper(I("0.441969999048109439"))
    print("Z ordinary upper:", *(value.fmt(9)[1] for value in z0))
    Ylo = [[vacuum(beta, A, t, m) for m in (0, 1)] for A, t in torus]
    for index, pair in enumerate(Ylo):
        print("torus", index, "T0/T1 lower:", *(value.fmt(9)[0] for value in pair))
    Plo = [(sum(pair)/2).lower() for pair in Ylo]
    # Projected Z is at most ordinary Z by the two-step twist comparison.
    defects = [log_upper(z0[k]**2/Plo[k+1]) for k in range(3)]

    # For a twist normal to time, bound (Y0-Y1)/(Y0+Y1).
    r0, r4 = [capped((z0[k]-Ylo[k][1])/(z0[k]+Ylo[k][1])) for k in (0, 1)]
    # The other electric sector has only the universal upper ratio here.
    R = (z0[-1]/Plo[-1]-1).upper()
    for label, value in zip(("x", "y", "z", "r0", "r4", "8log(1+R)"),
                            (*defects, r0, r4, (8*log_upper(1+R)).upper())):
        print(label, value.fmt(9)[1], end="  ")
    try:
        result = ff(*defects, r0, I(1), I(1), I(1), r4, R)
    except ValueError as error:
        print("First G outside certified domain:", error)
    else:
        print("FF upper", result.fmt(9)[1])


if __name__ == "__main__":
    check_electric_kernel()
    for threshold in ("0.031", "0.050"):
        budget = exp(Fraction(threshold)/8)-1
        print("R budget", threshold, *budget.fmt(12))
    assert ff(*[I(0)]*9).fmt(9) == ("0.000000000", "0.000000000")
    for beta in map(Fraction, sys.argv[1:]):
        print(beta)
        trial(beta)

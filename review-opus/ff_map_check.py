"""Independent re-implementation of the strict FF map (paper-ff Theorem FF) and of the
Temple step of CFF4, in exact rationals, from the numbers printed in the logs.

Written from the statement in paper-ff/paper.tex (lines 262-303), not from check_ff.py.
Upper bounds: exp by Taylor (degree 30) + remainder, -log(1-w) and log(1+w) by series
with explicit tails; everything rounded UP on a 1e-30 grid.

Inputs (all printed upper endpoints, i.e. already rounded up by the producer):
  CFF2 beta=1.5 and CFF4 beta=1.5, 1.75 from certify-ff/assemble.log, assemble-cff4.log.
"""
from fractions import Fraction as Q
from math import factorial

GRID = 10**30


def up(x):
    return Q(-((-x.numerator * GRID) // x.denominator), GRID)


def dn(x):
    return Q((x.numerator * GRID) // x.denominator, GRID)


def exp_up(s):
    s = Q(s)
    assert 0 <= s <= 1
    return up(sum(s**k / factorial(k) for k in range(31)) + 3 * s**31 / factorial(31))


def log1p_up(w):          # log(1+w) <= alternating partial sum ending with + term
    w = Q(w)
    assert 0 <= w < 1
    return up(sum((-1)**(k + 1) * w**k / k for k in range(1, 40)))   # 39 terms, last positive


def mlog1m_up(w):         # -log(1-w)
    w = Q(w)
    assert 0 <= w < Q(1, 2)
    return up(sum(w**k / k for k in range(1, 60)) + w**60 / 60 / (1 - w))


def L(r):
    return log1p_up(Q(r)**2)


def cap(r):
    return min(Q(1), max(Q(0), Q(r)))


def G(s, r, label):
    v = max((1 + Q(r)**2) * exp_up(s) - 1, Q(0))
    if v >= Q(1, 2):  # our series needs v^2 < 1/2; true domain is v < 1
        raise ValueError(label + " v=%.6f" % float(v))
    return mlog1m_up(up(v * v))


def ff(xh, yh, zh, r0, r1, r2, r3, r4, R2):
    """Theorem FF, rows in the order of paper-ff/paper.tex l.271-282."""
    gx = G(xh, r0, "gx")
    gy = G(yh, r1, "gy")
    a = G(zh, r2, "a")
    B1 = up(2 * zh + a + 2 * L(r3))
    rb = cap(2 * r2**2 * exp_up(gy))
    b = G(B1, rb, "b")
    rc2 = cap(2 * r3**2 * exp_up(gy))
    C1 = up(2 * B1 + b + 2 * L(rc2))
    rh = cap(2 * r1**2 * exp_up(gx))
    h = G(up(2 * yh + gy + 2 * L(r4)), rh, "h")
    rc = cap(2 * rb**2 * exp_up(h))
    c = G(C1, rc, "c")
    ret = 8 * log1p_up(R2)
    total = up(4 * a + 2 * b + c + ret)
    return dict(gx=gx, gy=gy, a=a, B1=B1, b=b, C1=C1, h=h, c=c, ret=up(ret), total=total)


CASES = {
    # name: (inputs upper, value printed by the project)
    "CFF2 beta=1.5": (dict(xh='0.004634668', yh='0.010312988', zh='0.020627008', r0='0.033497080',
                           r1='0.000718446', r2='0.000000946', r3='0.004343852', r4='0.065098153',
                           R2='0.000056606'), '0.013779427'),
    "CFF4 beta=1.5": (dict(xh='0.004634668', yh='0.008271903', zh='0.016544838', r0='0.033497080',
                           r1='0.000718446', r2='0.000000946', r3='0.004263381', r4='0.064488825',
                           R2='0.000054535'), '0.008816712'),
    "CFF4 beta=1.75 (alpha)": (dict(xh='0.029221036', yh='0.025895271', zh='0.026374502',
                                    r0='0.066052975', r1='0.003927199', r2='0.000038498',
                                    r3='0.014892898', r4='0.115640263', R2='0.000661406'),
                               '0.028139595'),
}


def log_lo(x):
    x = Q(x)
    z = (x - 1) / (x + 1)
    return 2 * sum(z**(2 * k + 1) / (2 * k + 1) for k in range(30))


def main():
    ds_lo = dn(log_lo(Q(98, 97)))
    C = Q(147, 5)
    for name, (inp, printed) in CASES.items():
        vals = {k: Q(v) for k, v in inp.items()}
        out = ff(**vals)
        print(name)
        for k, v in out.items():
            print("   %-5s <= %.12f" % (k, float(v)))
        print("   project printed %s ; difference ours - project = %.3e"
              % (printed, float(out['total'] - Q(printed))))
        tot = out['total']
        for thr, lab in ((ds_lo, "delta_s(lower)"), (Q('0.031'), "0.031"), (Q('0.050'), "0.050")):
            print("   margin to %-15s %+.9f" % (lab, float(thr - tot)))
        if tot <= ds_lo:
            # gap lower bound from the first row of the ordinary lemma with eps0 = tot, n0 = 4
            m = log_lo(1 / (C * tot)) / 4 if 1 / (C * tot) < 2 else None
            import math
            print("   ordinary lemma row 1 (n0=4): m_M > %.4f for all M >= 4 (float log)"
                  % (math.log(1 / float(C * tot)) / 4))
    # sensitivity: which input is binding (counterfactual zeros)
    inp = {k: Q(v) for k, v in CASES["CFF4 beta=1.5"][0].items()}
    print("CFF4 beta=1.5 sensitivity (one input set to 0):")
    for k in inp:
        mod = dict(inp); mod[k] = Q(0)
        print("   %-3s -> %.9f" % (k, float(ff(**mod)['total'])))

    # Temple arithmetic from temple-cff4.log and cff2 logs (beta = 3/2)
    print("Temple re-derivation at beta=1.5 (from printed log numbers):")
    S2 = {0: Q('1.094647385714'), 1: Q('1.026352967232')}   # min over cff2 logs, neutral, t=2
    mu = {0: Q('1.044700143217'), 1: Q('1.011736195661')}   # Rayleigh lower endpoints
    var = {0: Q('0.000215964777'), 1: Q('0.000156323404')}  # variance upper (r^10 tail)
    printed = {0: '1.192158537193', 1: '1.048460381549'}
    for m in (0, 1):
        resid = S2[m] - mu[m]**2          # eta(beta) ~ 1e-24 neglected here (makes no visible change)
        nu = resid ** 0.5 if False else None
        import math
        nu = Q(math.sqrt(float(resid)) * (1 + 1e-12))
        gap = mu[m] - nu
        top = mu[m] + var[m] / gap
        cap4 = top**4 + resid**2
        print("   m=%d: S2=%.9f mu=%.9f  sum_{i>=1} lambda_i^2 <= %.6e  nu <= %.6f  mu-nu >= %.6f"
              % (m, S2[m], mu[m], float(resid), float(nu), float(gap)))
        print("        Temple lambda0 <= %.12f ; Tr P0 T^4 <= %.12f (printed %s)"
              % (float(top), float(cap4), printed[m]))


if __name__ == "__main__":
    main()

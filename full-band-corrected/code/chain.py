"""From the independently computed enclosures (twobytwo_N*.json, fourbyfour_*.json) to the
nine inputs of the strict FF map and to the bound on Delta(4) at beta = 3/2.

All arithmetic in exact rationals (fractions.Fraction); logarithms by the atanh series with a
rigorous geometric tail; every upper bound is rounded up, every lower bound down.
The FF map itself is evaluated with review-opus/ff_map_check.ff (an independent re-implementation
of Theorem FF in exact rationals, written by the referee) and cross-checked with
review-cfb/ff_referee.py when available.

The inequalities used (see README, section "Catena / Chain"):
  P222 = (S2_0 + S2_1)/2,  S2_m = Tr(P00 T_m^2) on 2x2         [time 2]
  P422 = (Y_0 + Y_1)/2,    Y_m  = Tr(P00 T_m^4) on 2x2         [time 4]
  r0 <= (S2_0^+ - S2_1^-)/(S2_0^+ + S2_1^-),   r4 <= (Y_0^+ - Y_1^-)/(Y_0^+ + Y_1^-)
  r1 <= max_{e single charge} (A_{0,e}^+ + A_{1,e}^+)/(2 P422^-),  A_{m,e} = Tr(P_e T_m^4) <= Tr(P_e T_m^2)^2
  P442 <= P422^2 (1 + r1^2)                 (purity along the doubled axis of length 2)
  P442 >= (mu_0^2 + mu_1^2)/2,  P444 >= (mu_0^4 + mu_1^4)/2,  Z444 >= mu_0^4   (4x4 Rayleigh)
  Q0 = (Tr T_0^4 - Tr T_1^4)/2 on 2x2 (all sectors), Q1 = same with the cut insertion S
  delta(444) <= 2 Q0^4 / Z444,  R2 <= 1/(1 - 3 delta/2) - 1
  r3 <= (Q0^2 + Q1^2)/(2 P442^-),  r2 <= 2 r1^2 exp(yh)
  xh = 2 log P222 - log P422,  yh = 2 log P422 - log P442,  zh = 2 log P442 - log P444.
"""
import sys, os, json, glob
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))   # project root (full-band/code -> mass_gap_YM)
GRID = 10 ** 30


def up(x):
    x = Q(x)
    return Q(-((-x.numerator * GRID) // x.denominator), GRID)


def dn(x):
    x = Q(x)
    return Q((x.numerator * GRID) // x.denominator, GRID)


def _log_ge1(x, upper):
    """log x for x >= 1: 2 sum t^{2k+1}/(2k+1), t=(x-1)/(x+1); tail <= t^{2K+1}/((2K+1)(1-t^2))."""
    t = (x - 1) / (x + 1)
    s, term, k = Q(0), t, 0
    t2 = t * t
    while True:
        s += term / (2 * k + 1)
        term *= t2
        k += 1
        if term < Q(1, 10 ** 40):
            break
    tail = term / ((2 * k + 1) * (1 - t2))
    return up(2 * (s + tail)) if upper else dn(2 * s)


def log_up(x):
    x = Q(x)
    assert x > 0
    return _log_ge1(x, True) if x >= 1 else -_log_ge1(1 / x, False)


def log_dn(x):
    x = Q(x)
    assert x > 0
    return _log_ge1(x, False) if x >= 1 else -_log_ge1(1 / x, True)


def exp_up(x):
    x = Q(x)
    assert 0 <= x <= 1
    s, term = Q(0), Q(1)
    for k in range(40):
        s += term
        term = term * x / (k + 1)
    return up(s + 2 * term)


def load(path):
    with open(path) as fh:
        return json.load(fh)


def main():
    two = load(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'twobytwo_N10.json'))
    four = load(sys.argv[2] if len(sys.argv) > 2 else sorted(glob.glob(os.path.join(HERE, 'fourbyfour_*.json')))[-1])
    assert Q(two['beta']) == Q(four['beta']), ('beta mismatch between the two JSON inputs', two['beta'], four['beta'])   # RSR
    S = two['sectors']
    g = lambda e, m, k: [Q(x) for x in S[f'{e},{m}'][k]]
    S2 = {m: g(0, m, 'S2') for m in (0, 1)}
    Y = {m: g(0, m, 'Y4') for m in (0, 1)}
    A = {(e, m): Q(S[f'{e},{m}']['A4_hi']) for e in (1, 2, 3) for m in (0, 1)}
    mu0 = Q(four['m0']['mu'][0])
    mu1 = Q(four['m1']['mu'][0])

    P222 = (dn((S2[0][0] + S2[1][0]) / 2), up((S2[0][1] + S2[1][1]) / 2))
    P422 = (dn((Y[0][0] + Y[1][0]) / 2), up((Y[0][1] + Y[1][1]) / 2))
    r0 = up((S2[0][1] - S2[1][0]) / (S2[0][1] + S2[1][0]))
    r4 = up((Y[0][1] - Y[1][0]) / (Y[0][1] + Y[1][0]))
    r1 = up(max(A[(1, 0)] + A[(1, 1)], A[(2, 0)] + A[(2, 1)]) / (2 * P422[0]))
    P442_hi = up(P422[1] ** 2 * (1 + r1 ** 2))
    P442_lo = dn((mu0 ** 2 + mu1 ** 2) / 2)
    Z444_lo = dn(mu0 ** 4)
    Q0 = up((Y[0][1] - Y[1][0] + sum(A[(e, 0)] for e in (1, 2, 3))) / 2)
    Q1 = up((Y[0][1] - Y[1][0] + sum(max(A[(e, 0)], A[(e, 1)]) for e in (1, 2, 3))) / 2)
    delta = up(2 * Q0 ** 4 / Z444_lo)
    P444_lo = max(dn((mu0 ** 4 + mu1 ** 4) / 2), dn(Z444_lo * (1 - 3 * delta / 2)))
    R2 = up(1 / (1 - 3 * delta / 2) - 1)
    r3 = up((Q0 ** 2 + Q1 ** 2) / (2 * P442_lo))
    xh = up(2 * log_up(P222[1]) - log_dn(P422[0]))
    yh = up(2 * log_up(P422[1]) - log_dn(P442_lo))
    zh = up(2 * log_up(P442_hi) - log_dn(P444_lo))
    r2 = up(2 * r1 ** 2 * exp_up(max(yh, Q(0))))   # exp_up needs an argument >= 0; max keeps an upper bound
    for name, val in (('P222', P222), ('P422', P422)):
        print(f'{name} in [{float(val[0]):.12f}, {float(val[1]):.12f}]')
    print(f'P442 in [{float(P442_lo):.12f}, {float(P442_hi):.12f}]')
    print(f'P444 >= {float(P444_lo):.12f}   Z444 >= {float(Z444_lo):.12f}   '
          f'log Z444 >= {float(log_dn(Z444_lo)):.12f}')
    print(f'Q0 <= {float(Q0):.9f}  Q1 <= {float(Q1):.9f}  delta(444) <= {float(delta):.3e}')
    inputs = dict(xh=xh, yh=yh, zh=zh, r0=r0, r1=r1, r2=r2, r3=r3, r4=r4, R2=R2)
    print('FF inputs (upper bounds):', {k: f'{float(v):.9f}' for k, v in inputs.items()})
    sys.path.insert(0, HERE)   # local copy of review-opus/ff_map_check.py
    from ff_map_check import ff
    out = ff(**inputs)
    total = out['total']
    ds_lo = dn(log_dn(Q(98, 97)))
    print('FF map (review-opus/ff_map_check.ff):', {k: f'{float(v):.9f}' for k, v in out.items()})
    print(f'Delta(4) <= {float(up(total)):.9f}   delta_s >= {float(ds_lo):.10f}   '
          f'margin >= {float(dn(ds_lo - total)):.9f}')
    # sensitivity
    for k in inputs:
        mod = dict(inputs)
        mod[k] = Q(0)
        print(f'   {k} -> 0 : {float(ff(**mod)["total"]):.9f}')
    res = dict(inputs={k: str(v) for k, v in inputs.items()}, total=str(up(total)),
               P222=[str(x) for x in P222], P422=[str(x) for x in P422],
               P442=[str(P442_lo), str(P442_hi)], P444_lo=str(P444_lo), Z444_lo=str(Z444_lo),
               Q0=str(Q0), Q1=str(Q1), delta=str(delta), margin=str(dn(ds_lo - total)))
    res['beta'] = two['beta']
    # direct seed n0 = 2: Delta(2) = 8 log Z222 - log Z444 <= 8 log(sum_e S2_e^+) - 4 log mu0^-
    Z222_hi = up(sum(Q(S[f'{e},0']['S2'][1]) for e in range(4)))
    d2 = up(8 * log_up(Z222_hi) - log_dn(Z444_lo))
    res['Z222_hi'] = str(Z222_hi); res['Delta2_direct'] = str(d2)
    print(f'Z222 <= {float(Z222_hi):.12f}   Delta(2) <= 8 log Z222 - log Z444 <= {float(d2):.9f}')
    with open(sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, 'chain.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
    # cross-check with the other independent map (review-cfb), if importable
    try:
        sys.path.insert(0, os.path.join(ROOT, 'review-cfb'))
        import ff_referee as R
        v = R.ff(*(inputs[k] for k in ('xh', 'yh', 'zh', 'r0', 'r1', 'r2', 'r3', 'r4', 'R2')))
        print('review-cfb/ff_referee.ff:', v if not isinstance(v, Q) else f'{float(v):.9f}')
    except Exception as exc:  # informative only
        print('review-cfb cross-check not run:', type(exc).__name__, exc)


if __name__ == '__main__':
    main()

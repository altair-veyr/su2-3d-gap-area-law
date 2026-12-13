#!/usr/bin/env python3
"""Certified cells for the seed n0 = 4 on the intermediate range: an upper bound of Delta(4; beta) valid for EVERY
beta in each closed cell [a, b], through the strict FF map (paper Theorem FF, n = 2) and the chain of
seed-reimpl/chain.py (2x2-slice traces + 4x4-slice Rayleigh quotients only).

Pointwise data (grid points g): out/twobytwo_b*_N10_EP8.json  ->  enclosures of
    S2_m = Tr(P_00 T_m^2) (torus 2^3, V = 8),  Y_m = Tr(P_00 T_m^4) (torus 4x2x2, V = 16),  m = 0, 1,
    upper bounds of the charged traces S2_{e,m} = Tr(P_e T_m^2), e = 1, 2, 3.
Interpolation on a piece [s, s'] of a cell [a, b] (README section 3; facts 1-2 are those of the paper, Sec. 6.5):
  (F1) raw log-convexity: f_raw = c0^{3V} f is log-convex and non-decreasing in beta for f = S2_m, Y_m.
       upper: chord of the raw upper bounds at a, b;  lower: exterior secants (left: valid for beta >= a; right: valid
       for beta <= b) or monotonicity (f_raw(beta) >= f_raw(a));
  (F0) log c0 convex, increasing, (log c0)' = r_1: tangent at s from below, chord on [s, s'] from above;
  (F2) charged traces: phi = log S2_{e,m} + 24 log c0 + 8 beta is convex in log(beta): phi <= max(phi(a), phi(b)) on [a, b];
  (F3) Rayleigh on a piece: ray44.mu_piece (fixed trial state; numerator non-decreasing, denominator log-convex).
Every majorant/minorant is affine on the piece, so extrema are at the endpoints.  Exact rationals (grid 1e-30),
logs/exps by series with rigorous tails; the FF map is code/ff_map_check.py (copy of review-opus/ff_map_check.py).
Usage: python cells_ff.py LO HI [pieces=8] > out/cells_ff.log     (cells between consecutive grid points in [LO, HI])
"""
import sys, os, json, glob, time
from fractions import Fraction as Q
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'code'))
from chain import log_up as _log_up, log_dn as _log_dn, up, dn
from bessel import c0, r_ratio
from ff_map_check import ff
import ray44

_L2 = (_log_dn(Q(2)), _log_up(Q(2)))


def _reduce(x):
    """x = y * 2^k with 1 <= y < 2 (the atanh series of chain.py converges slowly far from 1)."""
    x = Q(x)
    assert x > 0
    k = 0
    while x >= 2:
        x, k = x / 2, k + 1
    while x < 1:
        x, k = x * 2, k - 1
    return x, k


def log_up(x):
    y, k = _reduce(x)
    return up(k * (_L2[1] if k >= 0 else _L2[0]) + _log_up(y))


def log_dn(x):
    y, k = _reduce(x)
    return dn(k * (_L2[0] if k >= 0 else _L2[1]) + _log_dn(y))


VOL = {'S2_0': 8, 'S2_1': 8, 'Y_0': 16, 'Y_1': 16}
DS = dn(log_dn(Q(98, 97)))
THR = [('delta_s', DS), ('0.031', Q(31, 1000)), ('0.050', Q(1, 20))]


def exp_pos(x, upper):
    """exp(x) for rational 0 <= x <= 2: Taylor sum; tail <= term/(1 - x/(k+1))."""
    assert 0 <= x <= 2
    s, term, k = Q(0), Q(1), 0
    while k < 12 or term > Q(1, 10 ** 36):
        s += term
        k += 1
        term = term * x / k
    return up(s + term / (1 - x / (k + 1))) if upper else dn(s)


def _exp_any(x, upper):
    """exp(x) for rational x >= 0 by argument halving: exp(x) = exp(x/2^j)^(2^j), x/2^j <= 1."""
    j = 0
    while x > 1:
        x, j = x / 2, j + 1
    v = exp_pos(x, upper)
    for _ in range(j):
        v = up(v * v) if upper else dn(v * v)
    return v


def exp_up(x):
    return _exp_any(x, True) if x >= 0 else up(1 / _exp_any(-x, False))


def exp_dn(x):
    return _exp_any(x, False) if x >= 0 else dn(1 / _exp_any(-x, True))


_c = {}


def lc0(s):
    """(lower, upper) bounds of log c0(s) and lower bound of r_1(s)."""
    if s not in _c:
        lo, hi = c0(s)
        _c[s] = (log_dn(dn(lo)), log_up(up(hi)), dn(Q(r_ratio(1, s)[0])))   # round to the 1e-30 grid first (speed)
    return _c[s]


def load_points():
    pts = {}
    for f in sorted(glob.glob(os.path.join(HERE, 'out', 'twobytwo_b*_N10_EP8.json'))):
        d = json.load(open(f))
        g = Q(d['beta'])
        S = d['sectors']
        v = {'S2_0': S['0,0']['S2'], 'S2_1': S['0,1']['S2'], 'Y_0': S['0,0']['Y4'], 'Y_1': S['0,1']['Y4']}
        l0, h0, _ = lc0(g)
        p = {'norm': {k: (Q(x[0]), Q(x[1])) for k, x in v.items()}}
        p['Uraw'] = {k: up(log_up(Q(x[1])) + 3 * VOL[k] * h0) for k, x in v.items()}
        p['Lraw'] = {k: dn(log_dn(Q(x[0])) + 3 * VOL[k] * l0) for k, x in v.items()}
        p['ch'] = {(e, m): Q(S[f'{e},{m}']['S2'][1]) for e in (1, 2, 3) for m in (0, 1)}
        p['phi'] = {k: up(log_up(x) + 24 * h0 + 8 * g) for k, x in p['ch'].items()}
        pts[g] = p
    return pts


def chain_ff(S2, Y, Sch, mu0, mu1):
    """Same inequalities as seed-reimpl/chain.py; S2[m], Y[m] = (lo, hi); Sch[(e,m)] = upper bound of Tr(P_e T_m^2)."""
    A = {k: up(v * v) for k, v in Sch.items()}                 # Tr(P_e T_m^4) <= Tr(P_e T_m^2)^2
    P222 = (dn((S2[0][0] + S2[1][0]) / 2), up((S2[0][1] + S2[1][1]) / 2))
    P422 = (dn((Y[0][0] + Y[1][0]) / 2), up((Y[0][1] + Y[1][1]) / 2))
    r0 = max(Q(0), up((S2[0][1] - S2[1][0]) / (S2[0][1] + S2[1][0])))
    r4 = max(Q(0), up((Y[0][1] - Y[1][0]) / (Y[0][1] + Y[1][0])))
    r1 = up(max(A[(1, 0)] + A[(1, 1)], A[(2, 0)] + A[(2, 1)]) / (2 * P422[0]))
    P442_hi = up(P422[1] ** 2 * (1 + r1 ** 2))
    P442_lo = dn((mu0 ** 2 + mu1 ** 2) / 2)
    Z444_lo = dn(mu0 ** 4)
    Q0 = max(Q(0), up((Y[0][1] - Y[1][0] + sum(A[(e, 0)] for e in (1, 2, 3))) / 2))
    Q1 = max(Q(0), up((Y[0][1] - Y[1][0] + sum(max(A[(e, 0)], A[(e, 1)]) for e in (1, 2, 3))) / 2))
    delta = up(2 * Q0 ** 4 / Z444_lo)
    assert delta < Q(1, 3)
    P444_lo = max(dn((mu0 ** 4 + mu1 ** 4) / 2), dn(Z444_lo * (1 - 3 * delta / 2)))
    R2 = up(1 / (1 - 3 * delta / 2) - 1)
    r3 = up((Q0 ** 2 + Q1 ** 2) / (2 * P442_lo))
    xh = max(Q(0), up(2 * log_up(P222[1]) - log_dn(P422[0])))
    yh = max(Q(0), up(2 * log_up(P422[1]) - log_dn(P442_lo)))
    zh = max(Q(0), up(2 * log_up(P442_hi) - log_dn(P444_lo)))
    r2 = up(2 * r1 ** 2 * exp_up(yh))
    inputs = dict(xh=xh, yh=yh, zh=zh, r0=r0, r1=r1, r2=r2, r3=r3, r4=r4, R2=R2)
    return inputs, up(ff(**inputs)['total'])


def piece_bounds(pts, grid, i, s, s2, rays):
    """Enclosures valid for every beta in [s, s2] subset [grid[i], grid[i+1]]."""
    a, b = grid[i], grid[i + 1]
    pa, pb = pts[a], pts[b]
    prev = grid[i - 1] if i > 0 else None
    nxt = grid[i + 2] if i + 2 < len(grid) else None
    l_s, h_s, r_s = lc0(s)
    _, h_s2, _ = lc0(s2)
    lam, lam2 = (s - a) / (b - a), (s2 - a) / (b - a)
    enc = {}
    for k, V in VOL.items():
        Ua, Ub, La, Lb = pa['Uraw'][k], pb['Uraw'][k], pa['Lraw'][k], pb['Lraw'][k]
        # upper: chord (raw) minus tangent minorant of 3V log c0
        C1, C2 = Ua + lam * (Ub - Ua), Ua + lam2 * (Ub - Ua)
        hi = max(C1 - 3 * V * l_s, C2 - 3 * V * (l_s + r_s * (s2 - s)))
        # lower: best of the admissible lines, each minus the chord majorant of 3V log c0
        lines = [(La, La)]                                                   # monotone: f_raw(beta) >= f_raw(a)
        if prev is not None:
            sl = (La - pts[prev]['Uraw'][k]) / (a - prev)                    # slope lower bound on [a, +inf)
            lines.append((La + sl * (s - a), La + sl * (s2 - a)))
        if nxt is not None:
            sr = (pts[nxt]['Uraw'][k] - Lb) / (nxt - b)                      # slope upper bound on (-inf, b]
            lines.append((Lb - sr * (b - s), Lb - sr * (b - s2)))
        lo = max(min(v1 - 3 * V * h_s, v2 - 3 * V * h_s2) for v1, v2 in lines)
        enc[k] = (exp_dn(dn(lo)), exp_up(up(hi)))
    Sch = {k: exp_up(up(max(pa['phi'][k], pb['phi'][k]) - 24 * l_s - 8 * s)) for k in pa['phi']}
    mu = []
    for m in (0, 1):
        mu.append(max(Q(ray44.mu_piece(r, m, s, s2)) for r in rays))
    return (enc['S2_0'], enc['S2_1']), (enc['Y_0'], enc['Y_1']), Sch, mu[0], mu[1]


def dec_up(x, nd=12):
    """Decimal string of a non-negative rational, rounded UP at nd digits."""
    x = Q(x)
    q = -((-x.numerator * 10 ** nd) // x.denominator)
    t = str(q).rjust(nd + 1, '0')
    return t[:-nd] + '.' + t[-nd:]


def dec_dn(x, nd=12):
    """Decimal string of a non-negative rational, rounded DOWN at nd digits."""
    x = Q(x)
    q = (x.numerator * 10 ** nd) // x.denominator
    t = str(q).rjust(nd + 1, '0')
    return t[:-nd] + '.' + t[-nd:]


def main():
    lo, hi = Q(sys.argv[1]), Q(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    t0 = time.time()
    pts = load_points()
    grid = sorted(pts)
    anchors = {}
    for f in sorted(glob.glob(os.path.join(HERE, 'out', 'ray44_*.json'))):
        d = json.load(open(f))
        anchors[Q(d['anchor_beta'])] = d
    print(f'# grid {len(grid)} points, {len(anchors)} Rayleigh trial states, pieces K = {K}')
    print(f'# delta_s >= {dec_dn(DS)}')
    # consistency: pointwise chain at the anchors that are grid points (compare with out/chain_b*.log)
    for g in sorted(anchors):
        if g in pts and lo <= g <= hi and not os.environ.get('NOPOINTS'):
            p = pts[g]['norm']
            mu = [Q(ray44.mu_piece(anchors[g], m, g, g)) for m in (0, 1)]
            inp, tot = chain_ff((p['S2_0'], p['S2_1']), (p['Y_0'], p['Y_1']), pts[g]['ch'], mu[0], mu[1])
            print(f'POINT {float(g):.4f} Delta(4) <= {dec_up(tot)}  zh <= {dec_up(inp["zh"], 9)}', flush=True)
    worst = {}
    for i in range(len(grid) - 1):
        a, b = grid[i], grid[i + 1]
        if a < lo or b > hi:
            continue
        best, arg = Q(-1), None
        try:
            for j in range(K):
                s, s2 = a + (b - a) * Q(j, K), a + (b - a) * Q(j + 1, K)
                near = sorted(anchors, key=lambda g: abs(g - (s + s2) / 2))[:2]   # two nearest trial states
                rays = [anchors[g] for g in near]
                S2, Y, Sch, mu0, mu1 = piece_bounds(pts, grid, i, s, s2, rays)
                inp, tot = chain_ff(S2, Y, Sch, mu0, mu1)
                if tot > best:
                    best, arg = tot, (j, inp)
        except (ValueError, AssertionError) as exc:
            print(f'CELL [{float(a):.4f}, {float(b):.4f}] FAIL ({type(exc).__name__}: {exc})', flush=True)
            continue
        name = next((n for n, t in THR if best < t), None)
        j, inp = arg
        ins = ' '.join(f'{k}<={dec_up(v, 9)}' for k, v in inp.items())
        if name is None:
            print(f'CELL [{float(a):.4f}, {float(b):.4f}] {dec_up(best)} FAIL  worst piece {j}: {ins}', flush=True)
            continue
        worst[name] = max(worst.get(name, Q(0)), best)
        if name == 'delta_s':      # first row of the doubling lemma, n0 = 4, C = 147/5: m_M > (1/4) log(1/(C eps))
            gap = dec_dn(dn(log_dn(1 / (Q(147, 5) * best)) / 4), 4)
        else:                      # (1/8) log(500/147) and (1/16) log(500/147), rounded down
            gap = '0.1530' if name == '0.031' else '0.0765'
        print(f'CELL [{float(a):.4f}, {float(b):.4f}] Delta(4) <= {dec_up(best)} < {name}  margin >= '
              f'{dec_dn(dict(THR)[name] - best)}  m_M > {gap} (M >= 4)  worst piece {j}: {ins}', flush=True)
    for n, v in worst.items():
        print(f'# largest cell bound below {n}: {dec_up(v)}')
    print(f'# time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()

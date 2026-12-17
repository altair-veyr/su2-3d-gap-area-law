"""Independent referee check of osare-astra-14 (OSA14).  Exact rationals, outward rounding,
own exp/log (verified inversion, no log series) from indep13.py (= review-osare-astra-13/indep.py).

For a seed e(s) <= x:
  * radii r_n (upper) along n = s, s+1, ... with the OSA13 step, tail of OSA13 sec. 2;
  * m = lower bound of inf_{n>=s} (-log r_n)/n  (includes n = s, the OSA14 addition);
  * the hypotheses of OSA14 sec. 3 with L = 2s: m L >= 2.562, r_s <= 0.0284, r_L <= 0.01, r_2L <= 0.005;
  * all constants of the tube induction (sec. 3) re-derived as rational inequalities;
  * tension lower bound log(1/p)/L^2, p = 0.026.
"""
import sys
from fractions import Fraction as Q
from indep13 import exp_b, log_iv, dinv_up, step, tail, rd, ru, fl

def seed_run(x, s, N=50):
    r = dinv_up(exp_b(Q(x), True))
    rs = r
    m = rd(-log_iv(r)[1] / s)                     # n = s
    radii = {s: r}
    for n in range(s, N):
        v, r = step(r, n)
        radii[n + 1] = r
        m = min(m, rd(-log_iv(r)[1] / (n + 1)))   # r_{n+1}
    G = tail(r, N)
    assert G is not None
    m = min(m, rd(G / N))                         # r_n <= e^{-G n / N} for n >= N
    return m, rs, radii

def tube_constants(m):
    """OSA14 sec. 3 with mL >= M0 = 2.562 (we use M0 itself; true mL is larger)."""
    M0 = Q('2.562'); p = Q('0.026')
    out = []
    def chk(name, cond):
        out.append((name, cond)); assert cond, name
    # base
    r, z = Q('0.0284'), Q('0.0284') ** 2
    capC = 1 - ((1 - 2 * z) / (1 + r)) ** 2
    chk('base: (C) gives u_L(L) < 0.06', capC < Q('0.06'))
    uL = (2 * z + r * r) / (1 - 2 * r - Q('0.06'))
    chk('base: (D) gives u_L(L) < 0.003', uL < Q('0.003'))
    chk('base: 1.5*u_L(L) <= 0.18 p', Q(3, 2) * uL <= Q('0.18') * p)
    # step: 4 delta <= 0.48
    chk('j=0: 48*0.01 <= 0.48 and r_{4L} <= e^{-4M0} <= 0.01', exp_b(-4 * M0, True) <= Q('0.01'))
    chk('j=1: 96*0.005 <= 0.48 and r_{4L} <= e^{-4M0} <= 0.005', exp_b(-4 * M0, True) <= Q('0.005'))
    worst = max(48 * 2 ** j * exp_b(-M0 * 2 ** j, True) for j in range(2, 12))
    chk('j>=2: 48*2^j*e^{-M0 2^j} <= 0.48 (j=2..11; decreasing beyond)', worst <= Q('0.48'))
    chk('R_{4h}(l,l) <= e^{-6 M0 k} < 0.002 p^k (k=1, then powers)', exp_b(-6 * M0, True) < Q('0.002') * p)
    zl = (4 * Q('0.18') + Q('0.002')) / 2
    chk('z_l(4h) <= 2.01*0.18 p^k', zl <= Q('2.01') * Q('0.18'))
    chk('e^{0.48} <= 1.62', exp_b(Q('0.48'), True) <= Q('1.62'))
    A = Q('1.62') * (Q('2.01') * Q('0.18')) ** 4
    chk('z_{2l}(4h) < 0.028 p^{4k}', A < Q('0.028'))
    chk('j=0: r^2 <= 0.01^6 <= 0.052 p^4', Q('0.01') ** 6 <= Q('0.052') * p ** 4)
    chk('j>=1: (e^{-1.5 M0}/p)^{16} <= 0.052', (exp_b(-Q(3, 2) * M0, True) / p) ** 16 <= Q('0.052'))
    rt, zt = Q('0.001'), Q('0.001')
    chk('target: r, z < 0.001 -> (C) u < 0.01', 1 - ((1 - 2 * zt) / (1 + rt)) ** 2 < Q('0.01'))
    chk('target: 1-2r-u >= 0.9', 1 - 2 * rt - Q('0.01') >= Q('0.9'))
    chk('target: (2*0.028+0.052)/0.9 <= 0.18', (2 * Q('0.028') + Q('0.052')) / Q('0.9') <= Q('0.18'))
    chk('S4: e^{-1.5 M0 k} <= p^k so 2z <= 1.18 p^k', exp_b(-Q(3, 2) * M0, True) <= p)
    return out

if __name__ == '__main__':
    p = Q('0.026')
    lp = log_iv(1 / p)[0]
    print('# log(1/p) >= %s ; sigma >= log(1/p)/36 = %s (L=6), /64 = %s (L=8), /16 = %s (L=4)'
          % (fl(lp, 9), fl(lp / 36, 6), fl(lp / 64, 6), fl(lp / 16, 6)))
    for name, ok in tube_constants(None):
        print('  [%s] %s' % ('ok' if ok else 'FAIL', name))
    rows = [('beta=2, OSA14 row', '0.055112', 3),
            ('(0,1.80] OSA14 row', '0.044889', 4),
            ('(0,0.50] e(4) via Lemma e4', '0.005695761148', 4),
            ('[0.50,1.425] Delta(4)', '0.009670890603', 4),
            ('(1.425,1.50) Delta(4)', '0.016781039253', 4),
            ('I1=[1.50,1.63] Delta(4)', '0.010128943967', 4),
            ('I2=(1.63,1.76] Delta(4)', '0.030952011481', 4),
            ('I3=(1.76,1.80] Delta(4)', '0.044888407760', 4),
            ('(0,0.50] s=2, Delta(2) <= 0.024798784190', '0.024798784190', 2),
            ('(0,0.60] s=2, Delta(2) < 0.031', '0.031', 2),
            ('(0,0.70] s=2, Delta(2) < 0.050', '0.050', 2)]
    sel = sys.argv[1:]
    print('# range | x | s | L | gap m > | m*L | r_s | r_L | r_2L | OSA14 sec.3 hypotheses')
    for i, (name, x, s) in enumerate(rows):
        if sel and str(i) not in sel:
            continue
        m, rs, radii = seed_run(x, s)
        L = 2 * s
        ok = (m * L >= Q('2.562') and rs <= Q('0.0284') and radii[L] <= Q('0.01')
              and radii[2 * L] <= Q('0.005'))
        print('%s | %s | %d | %d | %s | %s | %s | %s | %s | %s' % (
            name, x, s, L, fl(m), fl(m * L, 4), fl(rs, 6), fl(radii[L], 6), fl(radii[2 * L], 6),
            'all hold -> sigma >= log(1/p)/%d' % (L * L) if ok else 'FAIL'))
        sys.stdout.flush()

"""Line-by-line table of the beta = 181/100 chain (exact rationals, outward rounding to 12 digits),
using the helpers of indep_chain.py.  Usage: python chain181_table.py DIR"""
import json, sys
from fractions import Fraction as Q
from indep_chain import r, sqrt_hi, sqrt_lo, root3_hi, rfun_hi, log_hi, ival

D = sys.argv[1] if len(sys.argv) > 1 else '../seed-3x3'
J = lambda f: json.load(open(f'{D}/{f}'))


def up(x, d=12):
    x = Q(x); n = -((-x.numerator * 10 ** d) // x.denominator); return f'{n / 10 ** d:.{d}f}' if abs(n) < 2**52 else str(float(x))


def dn(x, d=12):
    x = Q(x); n = (x.numerator * 10 ** d) // x.denominator; return f'{n / 10 ** d:.{d}f}'


b = Q(181, 100)
s, top, mass, ray, br = J('plus181.json'), J('top181.json'), J('mass181.json'), J('ray181.json'), J('bridge_181_100.json')
eta = Q(s['eta_hi'])
r1lo, r1hi = r(1, b)
print(f'| r1 = I2/I1 | [{dn(r1lo)}, {up(r1hi)}] |')
print(f'| eta (N=11) | <= {float(eta):.6e} |')
z = [[Q(v) for v in br['Z'][m][j]] for m in '01' for j in range(2)]
for k, name in enumerate(['z00 (no twist)', 'z01 (twist normal to A)', 'z10 (twist normal to C)', 'z11 (both)']):
    print(f'| bridge {name} | [{dn(z[k][0])}, {up(z[k][1])}] |')
S = {}
for c in (1, -1):
    tot = Q(0)
    for a in (1, -1):
        v = sum((hi if sg > 0 else -lo) for sg, (lo, hi) in zip((1, a, c, a * c), z)) / 4
        p = v * sqrt_hi(v)
        tot += p
        print(f'| p_(c={c:+d},a={a:+d}) <= | {up(v)} ; p^(3/2) <= {up(p)} |')
    S[c] = tot / (1 - eta) ** 18
    print(f'| s_{"+" if c > 0 else "-"} = S/(1-eta)^18 <= | {up(S[c])} (JSON {s["evenN_hi" if c > 0 else "oddN_hi"]!r}) |')
H = Q(0)
for m in '01':
    mlo, mhi = ival(s[m]['mu'])
    rho = Q(mass['rho_hi']); alpha = r1hi ** 12
    t_old, v_old = Q(top[m]['tail_hi']), Q(top[m]['var_hi'])
    t_new = rho * t_old + (1 - rho) * alpha * Q(mass[m]['mass_hi'])
    V = v_old - t_old + t_new
    C = Q(s[m]['chargedN_lo'])
    X = S[1] - mlo ** 2 - C
    nu = sqrt_hi(X)
    L = mhi + V / (mlo - nu)
    exc = X ** 3 + 2 * S[-1] ** 3
    U = (L ** 6 + exc) * (1 + eta) ** 54
    H += U * U / 2
    tag = 'U (no twist)' if m == '0' else 'T (twist)'
    print(f'| m={m} mu | [{dn(mlo)}, {up(mhi)}] |')
    print(f'| m={m} R=10 tail, var <= | {up(t_old)}, {up(v_old)} |')
    print(f'| m={m} rho, alpha*mass <= | {up(rho)}, {up(alpha * Q(mass[m]["mass_hi"]))} |')
    print(f'| m={m} new tail, var <= | {up(t_new)}, {up(V)} |')
    print(f'| m={m} C >= | {dn(C)} |')
    print(f'| m={m} X = s_+ - mu^2 - C <=, nu <= | {up(X)}, {up(nu)} |')
    print(f'| m={m} Temple L = mu + V/(mu-nu) <= | {up(L)} |')
    print(f'| m={m} X^3 + 2 s_-^3 <= | {up(exc)} |')
    print(f'| m={m} {tag} <= | {up(U)} (JSON {s[m]["Z_hi"]!r}) |')
M = Q(ray['mu_lo'])
print(f'| H = (U^2+T^2)/2 <= | {up(H)} |')
print(f'| M (6x6 Rayleigh, degree 5) >= | {dn(M)} |')
A0 = H * H / M ** 6
e3 = 2 * log_hi(H / M ** 3)
print(f'| A0 = (H/M^3)^2 <= | {up(A0)} ; e(3) <= 2 log(H/M^3) <= {up(e3)} |')
A = A0
for i in (1, 2):
    rr = rfun_hi(A)
    A = root3_hi((1 + rr) ** 10)
    print(f'| r(A{i-1}) <= {up(rr)} ; A{i} = (1+r)^(10/3) <= | {up(A)} |')
rr = rfun_hi(A)
t = root3_hi(rr ** 5)
e5 = 2 * log_hi(1 + t)
print(f'| r(A2) <= {up(rr)} ; r^(5/3) <= {up(t)} | e(5) <= 2 log(1 + r^(5/3)) <= {up(e5)} |')

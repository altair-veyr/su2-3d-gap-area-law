"""Line-by-line exact-rational chain at beta = 2 (R = 16), with the helpers of indep_chain.py.
Usage: python beta2_chain.py REF.json   (bridge_2.json and ray6.json read from seed-3x3/)"""
import json, sys
from fractions import Fraction as Q
from indep_chain import r, bessel, exp_hi, sqrt_hi, root3_hi, rfun_hi, log_hi, ival, caps

s = json.load(open(sys.argv[1]))
br = json.load(open('seed-3x3/bridge_2.json'))
ray = json.load(open('seed-3x3/ray6.json'))
b = Q(2)
assert Q(s['beta']) == b == Q(br['beta']) == Q(ray['beta']) and ray['L'] == 6 and s['R'] == 16
up = lambda x, d=12: f'{-((-Q(x).numerator * 10 ** d) // Q(x).denominator) / 10 ** d:.{d}f}'
dn = lambda x, d=12: f'{(Q(x).numerator * 10 ** d) // Q(x).denominator / 10 ** d:.{d}f}'
N = s['N']
r1lo, r1hi = r(1, b)
assert r1lo >= b / 6
tau = sum((n + 1) ** 2 * r(n, b)[1] for n in range(N + 1, N + 61)) + 2 * (N + 62) ** 2 * r(N + 61, b)[1]
eta = tau / (1 / exp_hi(b) / (2 * bessel(1, b)[1] / b) - tau)
etaU = Q(s['eta_hi'])
assert eta <= etaU
print(f'| eta (own series) | {float(eta):.6e} <= eta_hi {float(etaU):.6e} |')
cp = caps(br['Z'], etaU)
assert cp[1] <= Q(s['evenN_hi']) and cp[-1] <= Q(s['oddN_hi'])
print(f'| s_+, s_- (own transform of bridge_2) | {up(cp[1])}, {up(cp[-1])} (JSON {s["evenN_hi"]!r}, {s["oddN_hi"]!r}) |')
even, odd = Q(s['evenN_hi']), Q(s['oddN_hi'])
H = Q(0)
for m in '01':
    x = s[m]
    mlo, mhi = ival(x['mu'])
    V, t = Q(x['var_hi']), Q(x['tail_hi'])
    C = Q(x['chargedN_lo'])
    X = even - mlo ** 2 - C
    nu = sqrt_hi(X)
    assert mlo > nu
    L = mhi + V / (mlo - nu)
    exc = X ** 3 + 2 * odd ** 3
    U = (L ** 6 + exc) * (1 + etaU) ** 54
    assert U <= Q(x['Z_hi']) * (1 + Q(1, 10 ** 13))
    H += U * U / 2
    print(f'| m={m}: mu | [{dn(mlo)}, {up(mhi)}] ; V <= {up(V)} (tail {up(t)}) ; V <= 0.005563: {V <= Q(5563, 10**6)} |')
    print(f'| m={m}: C >= {dn(C)} ; X <= {up(X)} ; nu <= {up(nu)} ; L <= {up(L)} ; X^3+2s_-^3 <= {up(exc)} |')
    print(f'| m={m}: {"U" if m == "0" else "T"} <= {up(U)} (JSON {x["Z_hi"]!r}) |')
M = Q(ray['mu_lo'])
A = H * H / M ** 6
e3 = 2 * log_hi(H / M ** 3)
print(f'| H <= {up(H)} ; M >= {dn(M)} ; A0 = (H/M^3)^2 <= {up(A)} ; e(3) <= {up(e3)} ; <= 0.067: {e3 <= Q(67, 1000)} |')
for i in (1, 2):
    rr = rfun_hi(A)
    A = root3_hi((1 + rr) ** 10)
    print(f'| r(A{i-1}) <= {up(rr)} ; A{i} <= {up(A)} |')
rr = rfun_hi(A)
tq = root3_hi(rr ** 5)
e5 = 2 * log_hi(1 + tq)
print(f'| r(A2) <= {up(rr)} ; r^(5/3) <= {up(tq)} ; e(5) <= {up(e5)} ; < 0.05: {e5 < Q(1, 20)} |')

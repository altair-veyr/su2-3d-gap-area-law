"""Part B of the referee of seed-certified-t22: is the continuum growth factor M ~ 739 / 8837 credible?
Referee Claude Opus, 14 Dec 2026.  Everything here is NUMERICAL [N] or a MODEL/SCENARIO [S]; no certificate.
Run from review-seed-certified-t22/ with python -B (one thread, < 5 s).
Data read only: coverage-map/map7_deltas.json (delta_G2), coverage-map/out4_flux_energies_n{4,6}.csv (glueball energies).
"""
import ast, json, math, csv
import numpy as np
from scipy.special import iv
K1 = 0.633383
d7 = json.loads(open('../coverage-map/map7_deltas.json').read())
G2 = sorted((ast.literal_eval(k)[0], ast.literal_eval(k)[1], v['d'], v['e']) for k, v in d7.items() if ast.literal_eval(k)[2] == 'G2')

def fit(rows, kap, deg=2, form='M1'):
    n, b, d, s = np.array(rows).T
    x = n / (b - kap) if form == 'M1' else (n / b) * (1 + kap / b)
    X = np.column_stack([x**k for k in range(deg + 1)]); w = d / s
    p = np.linalg.lstsq(X * w[:, None], np.log(d) * w, rcond=None)[0]
    return p, float(np.sum(((X @ p - np.log(d)) * w)**2)), x
def lphi(p, x): return sum(c * x**k for k, c in enumerate(p))
fitrows = [r for r in G2 if r[0] >= 4 and r[2] > 3 * r[3]]

print('== B1. Reproduction of the author refit (M1, kappa_1, n>=4, delta>3 sigma) and model variants [N/S]')
p, chi, x = fit(fitrows, K1)
print(f'   M1 kappa_1: N={len(fitrows)} coeff={np.round(p,5)} chi2={chi:.2f} x range [{x.min():.3f},{x.max():.3f}]')
def Mfac(p, t, n0=4, kap=K1, form='M1'):
    b0 = n0 / t; x0 = n0 / (b0 - kap) if form == 'M1' else t * (1 + kap / b0)
    return math.exp(lphi(p, t) - lphi(p, x0)), x0
print('   variant                         chi2   M(t=20/9)  M(t=5/2)   x0(20/9) x0(5/2)')
for lab, kap, deg, form in [('M1 kappa_1 quadratic (author)', K1, 2, 'M1'), ('M1 kappa_1 linear', K1, 1, 'M1'),
                            ('M1 kappa_1 cubic', K1, 3, 'M1'), ('M1 kappa=0.425 (M1+c/n^2 best)', 0.425, 2, 'M1'),
                            ('M1 kappa=0.30', 0.30, 2, 'M1'), ('M2 kappa=0.985', 0.985, 2, 'M2'), ('M1 kappa=0 (no shift)', 0.0, 2, 'M1')]:
    q, c, _ = fit(fitrows, kap, deg, form)
    (m1, a1), (m2, a2) = Mfac(q, 20 / 9, kap=kap, form=form), Mfac(q, 2.5, kap=kap, form=form)
    print(f'   {lab:31s} {c:7.1f} {m1:10.3g} {m2:10.3g}   {a1:6.3f}  {a2:6.3f}')

print('\n== B2. Out-of-sample test of the shift form at strong coupling: measured delta_G2 at n=2,3 vs Phi(x), x=n/(beta-kappa_1) [N]')
print('    n  beta    x      measured +- err          Phi(x) (M1)    measured/Phi')
for n, b, d, s in G2:
    if n in (2, 3, 4) and b > K1 + 0.3:
        xx = n / (b - K1)
        if 2.3 <= xx <= 5.2:
            print(f'   {n:2d} {b:6.4f} {xx:6.3f}  {d:11.3e} +- {s:8.1e}   {math.exp(lphi(p, xx)):11.3e}   {d/math.exp(lphi(p, xx)):10.3g}')

def u(b): return iv(2, b) / iv(1, b)
print('\n== B3. Leading strong coupling for delta_G2 on n x 2n x n: delta ~ 2*(2n)*u^(n^2) (wrapping n x n planes through the twist) [S]')
print('    n  beta    measured +- err      SC lead     ratio')
for n, b, d, s in G2:
    if (n == 2 and b <= 1.95) or (n == 3 and b <= 2.13) or (n == 4 and b <= 2.43):
        sc = 4 * n * u(b)**(n * n)
        print(f'   {n:2d} {b:6.4f}  {d:11.3e} +- {s:8.1e}  {sc:10.3e}  {d/sc:7.2f}')
for t in (20 / 9, 2.5):
    b0 = 4 / t; sc = 16 * u(b0)**16; ph = math.exp(lphi(p, 4 / (b0 - K1)))
    print(f'   seed n=4 beta0={b0:.3f}: SC delta_G2 ~ {sc:.2e} (x1..3) vs M1 Phi(x0)={ph:.2e}: M1 low by {sc/ph:.0f}x..{3*sc/ph:.0f}x;'
          f'  delta_G2 factor Phi(t)/SC = {math.exp(lphi(p,t))/(3*sc):.0f}..{math.exp(lphi(p,t))/sc:.0f} (vs author {Mfac(p,t)[0]:.0f})')

print('\n== B4. Lattice glueball energy a*m(beta): strong coupling -4 ln u, bare fit 6.3/beta(1+0.9/beta), measured (G channel) [N/S]')
meas = {}
for fn in ('../coverage-map/out4_flux_energies_n4.csv', '../coverage-map/out4_flux_energies_n6.csv'):
    for r in csv.DictReader(open(fn)):
        meas.setdefault(float(r['beta']), []).append((r['Lx'] + 'x' + r['Ly'], float(r['E_G']), float(r['err_G'])))
for b in (1.6, 1.8, 2.0719, 2.2301, 2.4216, 2.6585, 2.8507, 2.96, 3.0798, 3.3579):
    m = ' '.join(f'{s}:{e:.2f}' for s, e, _ in meas.get(b, []))
    print(f'   beta {b:6.4f}: SC {-4*math.log(u(b)):5.2f}  fit {6.3/b*(1+0.9/b):5.2f}  measured {m}')
print('   (measured values are mostly 2-3 point effective masses, biased high; they lie between SC and the bare fit at beta<=2.7,')
print('    and the gap measured-SC shrinks with beta: 0.25 at 2.07, 0.27 at 2.23, 0.29-0.37 at 2.42, 0.34-0.36 at 2.66)')

def lat_sum(am, n):          # sum over momenta of a (2n)^2 slice of exp(-n aE(p)), cosh aE = cosh am + sum(1-cos p)
    k = 2 * np.pi * np.arange(2 * n) / (2 * n); c = (1 - np.cos(k))[:, None] + (1 - np.cos(k))[None, :]
    E = np.arccosh(np.cosh(am) + c); return float(np.sum(np.exp(-n * E)))
def e_seed(am, n=4, flat=False):  # e ~ 2 log(1+X) - log(1+X2), X = single-glueball sum
    X = (2 * n)**2 * math.exp(-n * am) if flat else lat_sum(am, n)
    return 2 * math.log1p(X) - math.log1p(X * X / (2 * n)**2)
def e_cont(t, mg2=1.586, sq=0.3351):     # continuum: time L, spatial torus 2L x 2L, L g^2 = 4t, E = sqrt(m^2+p^2), p = pi k/L
    l = mg2 * 4 * t; k = np.arange(-60, 61); kk = k[:, None]**2 + k[None, :]**2
    X = float(np.sum(np.exp(-np.sqrt(l * l + math.pi**2 * kk))))
    # torelons winding a 2L cycle (2 orientations), sqrt(sigma)/g^2 = 0.3351, Luscher term -pi/(6*2L), momentum along the other cycle
    Lg = 4 * t; ET = sq**2 * 2 * Lg - math.pi / (6 * 2 * Lg)          # in units of g^2
    X += 2 * float(np.sum(np.exp(-Lg * np.sqrt(ET**2 + (math.pi * k / Lg)**2))))
    return 2 * math.log1p(X), l

print('\n== B5. The factor that CP-prime bookkeeping would need, for e itself: M_e = e_inf(t)/e(4; 4/t) [S]')
E = {20 / 9: 0.012309597711, 2.5: 0.001038289587}   # corrected certified n=4 bounds (this review, A)
for t in (20 / 9, 2.5):
    b0 = 4 / t; sc = -4 * math.log(u(b0)); fitm = 6.3 / b0 * (1 + 0.9 / b0)
    einf, l = e_cont(t); einf_lo, _ = e_cont(t, 1.586 * 1.1); einf_hi, _ = e_cont(t, 1.586 * 0.9)
    print(f'   t={t:.4f}: continuum m L = {l:.2f}; e_inf ~ {einf:.2e}  (m/g^2 +-10%: {einf_lo:.1e} .. {einf_hi:.1e})')
    print(f'      pessimistic spectrum (m/g^2 and sqrt(sigma)/g^2 both x0.7): e_inf ~ {e_cont(t, 1.586*0.7, 0.3351*0.7)[0]:.1e}')
    for lab, am in (('SC-0.3', sc - 0.3), ('SC', sc), ('SC+0.2 (trend)', sc + 0.2), ('SC+0.5', sc + 0.5), ('bare fit (extreme)', fitm)):
        es, esf = e_seed(am), e_seed(am, flat=True)
        print(f'      a m(beta0={b0:.2f}) = {am:5.2f} [{lab:18s}]: e(4) ~ {es:.2e} (flat disp. {esf:.2e});  M_e = {einf/esf:8.3g} .. {einf/es:8.3g}')
    print(f'      certified E = {E[t]:.6f}; additive (one_cutoff) E + e_inf = {E[t]+einf_hi:.6f};  M_e*E with M_e<=5: {5*E[t]:.4f}; with M=author: {Mfac(p,t)[0]*E[t]:.2f}')

print('\n== B6. Where would a seed be needed under the author M1 model (only meaningful where x0 <= 2.237, i.e. inside the data)')
print('    n0  beta0   t      x0     M1 factor  seed needed h/M (h=.05)   glueball-only e(n0) [fit .. SC+0.2]   e_inf(t) glueball+torelon')
for n0, bl in ((4, (1.6, 1.8, 2.0, 2.2, 2.42, 2.66, 3.0, 3.36)), (6, (2.4, 2.7, 3.08, 3.31, 3.70, 4.14))):
    for b0 in bl:
        t = n0 / b0; x0 = n0 / (b0 - K1); M = math.exp(lphi(p, t) - lphi(p, x0))
        sc = -4 * math.log(u(b0)); fitm = 6.3 / b0 * (1 + 0.9 / b0)
        flag = '' if x0 <= 2.237 and t >= 1.465 else ' (extrapolated)'
        print(f'   {n0:3d} {b0:6.3f} {t:6.3f} {x0:6.3f} {M:10.3g}  {0.05/M:10.2e}{flag:16s}  {e_seed(fitm,n0):.1e} .. {e_seed(sc+0.2,n0):.1e}   {e_cont(t)[0]:.1e}')

print('\n== B7. Model sequence e(N; N/t) along the two rays, glueball channel only [S]: a m = SC+0.2 at N=4 (beta<2), bare fit for N>=8 (beta>=3.2)')
for t in (20 / 9, 2.5):
    row = []
    for N in (4, 8, 16, 32):
        b = N / t; am = (-4 * math.log(u(b)) + 0.2) if b < 2 else 6.3 / b * (1 + 0.9 / b)
        row.append(f'N={N} (beta {b:.2f}, N*am {N*am:.1f}): {e_seed(am, N):.1e}')
    print(f'   t={t:.4f}: ' + ';  '.join(row) + f';  continuum {e_cont(t)[0]:.1e}')
print('   -> non-monotone: first increment negative (strong coupling), then rising to e_inf from below; sum of positive parts <= e_inf')

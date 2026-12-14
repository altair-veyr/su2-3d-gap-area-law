"""[numerical] sanity tests of the analytic steps of the n=3 criterion on models where every
quantity is known exactly (review-seed-certified).
1) Massive Gaussian lattice field in 3D (positive transfer matrix in every direction,
   axis-permutation symmetric): checks each inequality of the n=3 chain and its slack.
2) Commuting involutions on a random positive spectrum: subadditivity of twist deficits and
   squaring of odd traces (the two facts behind Z442 <= P442 + 2 O^2 + Q^2).
Not a proof; a test that no inequality is reversed."""
import numpy as np
from math import log, sqrt

def F(n):
    """log Z of the massive Gaussian field on the torus n (up to c*V, which cancels in D)."""
    ks = [2*np.sin(np.pi*np.arange(k)/k)**2*2 for k in n]   # 4 sin^2(pi k/n)
    lam = M2 + ks[0][:, None, None] + ks[1][None, :, None] + ks[2][None, None, :]
    return -0.5*np.log(lam).sum()

def D(s, a, b):
    return 2*F((s, a, b)) - F((2*s, a, b))

def W(x):
    return 1/(1-(x-1)**2/2)

print('# Gaussian field: e2=D(2;4,4); each line checks bound >= true value')
print('# m2  e2  D444<=logW  D248<=2e2+D444  D448<=logW(B)  D266<=9/4e2+9/8D444+9/16D448<=logH  e3_true<=e3_bound  monotone F/a')
for M2 in [400.0, 200.0, 100.0, 60.0, 40.0, 30.0, 20.0, 15.0]:
    e2 = D(2, 4, 4); A = np.exp(e2)
    if (A-1)**2 >= 2 or A*A*W(A) >= 1+sqrt(2): print(f"{M2}: outside domain of W"); continue
    d444, d248, d448, d266, e3 = D(4, 4, 4), D(2, 4, 8), D(4, 4, 8), D(2, 6, 6), D(3, 6, 6)
    B = A*A*W(A); H = (A**36*W(A)**18*W(B)**9)**(1/16)
    mid = 9/4*e2 + 9/8*d444 + 9/16*d448
    ok = [d444 <= log(W(A)), d248 <= 2*e2 + d444, B < 1+sqrt(2) and d448 <= log(W(B)),
          d266 <= mid <= log(H) + 1e-15]
    if H >= 2: print(f"{M2}: H>=2, criterion silent"); continue
    r = 2/(1+sqrt(2/H-1))-1
    e3b = 2*log(1+r**1.5)
    ok.append(e3 <= e3b)
    tol = 1e-12*abs(F((4, 8, 8)))   # float64 rounding of nearly equal sums at huge mass
    mono = all(F((2, 6, b))/6 <= F((2, 4, b))/4 + tol for b in (4, 6)) and all(F((4, a, 8))/a >= F((4, 8, 8))/8 - tol for a in (6,))
    print(f"{M2:4.2f} {e2:.6f} {d444:.2e}<={log(W(A)):.2e} {d248:.5f}<={2*e2+d444:.5f} {d448:.2e}<={log(W(B)):.2e} "
          f"{d266:.5f}<={mid:.5f}<={log(H):.5f} {e3:.6f}<={e3b:.6f} {mono} {'OK' if all(ok) else 'FAIL'}")

print('\n# commuting involutions: random tests of deficit subadditivity and odd-trace squaring')
rng = np.random.default_rng(1)
worst = 0.0
for trial in range(20000):
    n = rng.integers(2, 40)
    lam = rng.random(n)**rng.uniform(0.5, 6)            # positive spectrum
    s1, s2 = rng.choice([-1, 1], n), rng.choice([-1, 1], n)
    s1[np.argmax(lam)] = s2[np.argmax(lam)] = 1
    t = rng.integers(1, 4)
    Z0 = (lam**t).sum(); Z1 = (s1*lam**t).sum(); Z2 = (s2*lam**t).sum(); Z12 = (s1*s2*lam**t).sum()
    d1, d2, d12 = Z0-Z1, Z0-Z2, Z0-Z12
    assert d12 <= d1 + d2 + 1e-12
    odd = ((1-s1)/2*lam**t).sum(); odd2 = ((1-s1)/2*lam**(2*t)).sum()
    assert odd2 <= odd**2 + 1e-12
    worst = max(worst, d12-(d1+d2))
print('20000 trials: d12 <= d1+d2 and odd(2t) <= odd(t)^2 always hold; max(d12-d1-d2) =', worst)

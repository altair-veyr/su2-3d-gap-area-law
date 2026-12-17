"""Double-precision stress test (NOT a proof) of the scalar tube inequalities of OSA14 sec. 2.
Random ordinary spectra x_i = lambda_i/lambda_0 (x_0 = 1) and twisted spectra b_i >= 0 with b_0 <= 1,
subject only to the constraint used in the proof: sum_i b_i^t <= sum_i x_i^t at t = h/2 and t = h
(Z^- <= Z on the tori of length h/2 and h).  With 1 - 2z = sum b^h / sum x^h, u = 1 - b_0^h,
R_h = sum_{i>0} x_i^h, r = R_{h/2}, check
 (A) 2z <= u + R_h ; (C) u <= 1 - ((1-2z)/(1+r))^2 ; (D) u(1-2r-u) <= 2z + r^2 ; (B) u(ch) <= c u(h)."""
import numpy as np
rng = np.random.default_rng(14)
worst = dict(A=-1e9, C=-1e9, D=-1e9, B=-1e9); n = 0
for _ in range(300000):
    k = rng.integers(1, 30); h = 2 * rng.integers(1, 6)
    x = np.concatenate([[1.0], rng.random(k) ** rng.uniform(1, 40)])
    b = rng.random(rng.integers(1, 30)) ** rng.uniform(0.2, 40)
    b = np.sort(b)[::-1] * rng.uniform(0.5, 1.0)
    if b[0] > 1: continue
    Zh2, Zh = np.sum(x ** (h // 2)), np.sum(x ** h)
    if np.sum(b ** (h // 2)) > Zh2 or np.sum(b ** h) > Zh: continue
    n += 1
    z = (1 - np.sum(b ** h) / Zh) / 2
    u = 1 - b[0] ** h; Rh = Zh - 1; r = Zh2 - 1
    worst['A'] = max(worst['A'], 2 * z - u - Rh)
    worst['C'] = max(worst['C'], u - (1 - ((1 - 2 * z) / (1 + r)) ** 2))
    worst['D'] = max(worst['D'], u * (1 - 2 * r - u) - 2 * z - r * r)
    c = rng.uniform(1, 5)
    worst['B'] = max(worst['B'], (1 - b[0] ** (c * h)) - c * u)
print('admissible samples:', n)
for k_, v in worst.items():
    print('max violation %s: %.3e' % (k_, v))

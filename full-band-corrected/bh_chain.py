"""Area law on (0, 1.80] via Sussman-Alpoge Theorem BH (criterion at side l = 4).

Seeds (read from logs, certified with hypotheses):
  (0, 0.50]  : Delta(2) <= eps2   (full-band/out/cells_n2.log)  -> one step of the tight map
               (paper Lemma lem:map with n = 2) gives e(4) = d3(8,8,4) = c <= F(4 eps2 + 2a + b).
  [0.50,1.50]: Delta(4) <= eps4   (full-band/out/cells_ff.log)  -> e(4) <= Delta(4)  (Lemma XDelta).
  [1.50,1.80]: paper-2026 Table tab:BH (three ranges).
Exact rational arithmetic for the map (F majorised as in paper App. app:arithmetic, but with
12 series terms + geometric tail, rounded UP to 1e-15); logs with decimal.Decimal.ln at 60 digits, rounded DOWN.
"""
import re, sys
from fractions import Fraction as Q
from math import factorial
from decimal import Decimal as D, getcontext, ROUND_FLOOR
getcontext().prec = 60
import os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..") + "/"
NEWDIR = os.environ.get("BHDIR", ROOT + "full-band-corrected/")   # BHDIR=.../full-band reproduces the original

def up(x, d=10**15):            # round a Fraction up to a multiple of 1/d
    n = -((-x.numerator * d) // x.denominator)
    return Q(n, d)

def E(u):                        # majorant of e^u - 1, 0 <= u <= 1 (paper App. arithmetic)
    s = sum(u**k / factorial(k) for k in range(1, 13))
    return s + u**12 / factorial(12) * (u / 13) / (1 - u / 13)

def Fup(u):                      # F(u) = -log(1 - (e^u-1)^2/2) <= v/(1-v), v = E(u)^2/2
    v = E(u)**2 / 2
    assert v < 1 and u < Q(881, 1000)   # domain u < log(1+sqrt 2) = 0.8813...
    return up(v / (1 - v))

def tight(eps):                  # paper Lemma lem:map at scale n, with z <= Delta(n) <= eps
    z = Q(eps)
    a = Fup(z); b = Fup(2*z + a); c = Fup(4*z + 2*a + b)
    return a, b, c, up(4*a + 2*b + c)

def consts(x0):                  # SA (57): theta = 12.9 x0, Lambda = log(1/theta), sigma+ = (Lambda+0.835)/(2 l^2), l = 4
    assert 0 < x0 <= Q(69, 1000)
    th = Q(129, 10) * x0
    Lam = (D(th.denominator) / D(th.numerator)).ln() - D('1e-40')   # Decimal ln: correctly rounded at 60 digits
    dn = lambda y: y.quantize(D('0.000001'), rounding=ROUND_FLOOR)
    return float(up(th, 10**6)), dn(Lam), dn(Lam / 4), dn((Lam + D('0.835')) / 32), dn(Lam / 32)

rows = []
for line in open(NEWDIR + "out/cells_n2.log"):
    m = re.match(r"CELL (\S+ \S+) ([0-9.]+) <", line)
    if m:
        cell, eps = m.group(1), Q(m.group(2))
        a, b, c, D4 = tight(eps)
        rows.append(("n0=2", cell, eps, D4, c) + consts(c))
for line in open(NEWDIR + "out/cells_ff.log"):
    m = re.match(r"CELL (\S+ \S+) Delta\(4\) <= ([0-9.]+)", line)
    if m:
        cell, eps = m.group(1), Q(m.group(2))
        rows.append(("n0=4 FF", cell, eps, eps, eps) + consts(eps))
for name, eps in [("paper I1 [1.50,1.63]", "0.010128943967"), ("paper I2 (1.63,1.76]", "0.030952011481"),
                  ("paper I3 (1.76,1.80]", "0.044888407760")]:
    rows.append(("paper", name, Q(eps), Q(eps), Q(eps)) + consts(Q(eps)))

print("# seed | cell | seed bound | Delta(4)<= | x0=e(4)<= | theta<= | Lambda>= | gap Lambda/4>= | sigma+>= | sigma_el>=")
for r in rows:
    print(f"{r[0]:8s} {r[1]:22s} {float(r[2]):.12f} {float(r[3]):.12f} {float(r[4]):.12f} {r[5]:.6f} "
          f"{r[6]} {r[7]} {r[8]} {r[9]}")
# summaries
def summ(sel, lab):
    rr = [r for r in rows if sel(r)]
    print(f"# {lab}: max x0 = {float(max(r[4] for r in rr)):.12f}; min sigma+ >= {min(r[8] for r in rr)}; "
          f"min sigma_el >= {min(r[9] for r in rr)}; min gap(slices>=8) >= {min(r[7] for r in rr)}")
summ(lambda r: r[0] == "n0=2" and float(Q(r[1].split(',')[1].strip(' ]'))) <= 0.5, "n0=2 cells on (0,0.50]")
summ(lambda r: r[0] == "n0=2", "n0=2 cells on (0,0.70] (all 18)")
summ(lambda r: r[0] == "n0=4 FF", "FF cells on [0.50,1.50]")
summ(lambda r: r[0] == "paper", "paper band [1.50,1.80]")
# worst case of the tight map at the largest n0=2 seed threshold 0.050 (for the record)
a, b, c, D4 = tight(Q(1, 20))
print(f"# tight map from Delta(2) <= 1/20: a<={float(a):.9f} b<={float(b):.9f} e(4)=c<={float(c):.9f} Delta(4)<={float(D4):.9f}")

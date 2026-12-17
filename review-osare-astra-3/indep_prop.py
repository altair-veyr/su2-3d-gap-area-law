"""Propagazione di OSA3 §2 ricontrollata [cert, razionali propri] e una variante con gap uniforme migliore.

Da Delta(4) <= 0.075 (e(4) <= Delta(4)): mappa stretta (paper Lemma tight three-step) fino a Delta(n) <= 0.050,
poi Lemma ordinario. Per 4 <= M: n <= M < 2n diadico e e^{-n m_M} <= e^{Delta(n)} - 1 (paper eq. gap,
d_1(n,M,M) <= Delta(n) per n <= M <= 2n). Variante: si prosegue fino a Delta(n1) <= delta_s e si usa la riga
simmetrica del Lemma ordinario (m_M > n1^{-1} log(1/(C eps0)), C = 147/5) per M >= n1.
"""
from fractions import Fraction as Q
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ratbounds import exp_up, log_up, log_lo, rup, rdn, show_up, show_dn


def F_up(x):
    v = rup((exp_up(x) - 1) ** 2 / 2)
    assert v < 1
    return log_up(1 / (1 - v))


def tight(z):
    a = F_up(z)
    b = F_up(2 * z + a)
    c = F_up(4 * z + 2 * a + b)
    return c, rup(4 * a + 2 * b + c)


ds = rdn(-log_up(Q(97, 98)))           # delta_s per difetto
C = Q(147, 5)
z, D, n = Q('0.075'), Q('0.075'), 4
gap_small = None                       # minimo dei minoranti per 4 <= M < n_finale
table = []
while True:
    g = rdn(log_lo(1 / rup(exp_up(D) - 1)) / n)   # m_M >= g per n <= M < 2n
    table.append((n, z, D, g))
    gap_small = g if gap_small is None else min(gap_small, g)
    if D < Q('0.05') and n >= 128:
        break
    z, D = tight(z)
    n *= 2
print(" n     e(n) <=        Delta(n) <=     m_M >= (n <= M < 2n)")
for (nn, zz, DD, gg) in table:
    print(f" {nn:<5} {show_up(zz, 9)}   {show_up(DD, 9)}     {show_dn(gg, 6)}")
n0 = table[-1][0]
g050 = rdn(log_lo(Q(500, 147)) / (4 * n0))
print(f"OSA3: Delta({n0}) <= {show_up(table[-1][2], 9)} <= 0.050 -> m_M > log(500/147)/{4*n0} >= {show_dn(g050, 6)} per M >= {n0}")
print(f"      per 4 <= M < {n0}: min m_M >= {show_dn(min(t[3] for t in table[:-1]), 6)}  (e^Delta - 1 max = "
      f"{show_up(max(exp_up(t[2]) - 1 for t in table[:-1]), 6)} < 0.13)")
print(f"=> gap uniforme OSA3: m_M > {show_dn(min(g050, min(t[3] for t in table[:-1])), 6)} per ogni M >= 4")

# Variante: un passo in piu'
z, D = tight(table[-1][1])
n1 = 2 * n0
print(f"\nvariante: Delta({n1}) <= {show_up(D, 9)}  (delta_s = {show_dn(ds, 9)})")
if D <= ds:
    gsym = rdn(log_lo(1 / (C * D)) / n1)
    gmid = table[-1][3]                 # per n0 <= M < 2 n0, da e^{-n0 m} <= e^{Delta(n0)} - 1
    print(f"   M >= {n1}: m_M > log(1/(C Delta))/{n1} >= {show_dn(gsym, 6)};  {n0} <= M < {n1}: m_M >= {show_dn(gmid, 6)}")
    print(f"   => gap uniforme migliorato: m_M > {show_dn(min(gsym, gmid, min(t[3] for t in table[:-1])), 6)} per ogni M >= 4")

#!/usr/bin/env python3
"""complete-theory/lemma_v.py -- costanti del Lemma V e del raddoppio in d = 3, 4.

Aritmetica razionale esatta (fractions); ogni maggiorante e' arrotondato PER ECCESSO
a 10^-30 dopo ogni passo (ceil_q), cosi' i numeri stampati sono maggioranti validi
delle espressioni scritte nel README (dato il maggiorante razionale di F).
  F(u) = -log(1 - (e^u - 1)^2 / 2) <= Fbar(u) := u^2 / (2 (1-u)^2 - u^2),  0 <= u < 2 - sqrt(2)
  (da e^u - 1 <= u/(1-u) e -log(1-v) <= v/(1-v)).
  e^u - 1 <= u/(1-u) per 0 <= u < 1.
Nessun input in virgola mobile: i semi sono letti come decimali esatti.
"""
from fractions import Fraction as Fr
import math, sys

Q = 10**30
def ceil_q(x):            # arrotonda per eccesso a 1e-30
    return Fr(math.ceil(x * Q), Q)
def Fbar(u):
    den = 2 * (1 - u) ** 2 - u ** 2
    assert 0 <= u < 1 and den > 0, "fuori dominio"
    return ceil_q(u * u / den)
def expm1_up(u):
    assert 0 <= u < 1
    return ceil_q(u / (1 - u))
def f(x, nd=12):
    return f"{float(x):.{nd}g}"

def chain3(eps0, steps=7):
    """3D, mappa stretta di paper-ff (prova del Lemma 'Ordinary seed'):
       a <= F(z), b <= F(2z+a), c <= F(4z+2a+b), con z <= Delta(n)."""
    D = [Fr(eps0)]; z = Fr(eps0); rows = []; zs = [z]
    for k in range(steps):
        a = Fbar(z); b = Fbar(2 * z + a); c = Fbar(4 * z + 2 * a + b)
        D.append(ceil_q(4 * a + 2 * b + c)); rows.append((a, b, c)); z = c; zs.append(z)
    return D, rows, zs

def chain4(eps0, steps=7):
    """4D, mappa di feasibility-4d: a_k = F(2^{k-1} x4 + sum_{j<k} 2^{k-1-j} a_j), x4 <= Delta."""
    D = [Fr(eps0)]; x4 = Fr(eps0); rows = []; zs = [x4]
    for s in range(steps):
        a = []
        for k in range(1, 5):
            arg = 2 ** (k - 1) * x4 + sum(2 ** (k - 1 - (j + 1)) * a[j] for j in range(k - 1))
            a.append(Fbar(arg))
        D.append(ceil_q(8 * a[0] + 4 * a[1] + 2 * a[2] + a[3])); rows.append(tuple(a)); x4 = a[3]; zs.append(x4)
    return D, rows, zs

def report(d, eps0, label):
    """Stampa D_k >= Delta(2^k n0), eta_k e il limite 4 d sum_{j>=k} eta_j (distanza dal limite).
    Coda oltre l'ultimo passo calcolato J [D, README C.4]: se z_J <= 1e-5 allora
      d = 3: z_{j+1} <= 29 z_j^2 <= z_j/3, D_j <= 7 z_j, eta_j <= expm1(63 z_j)  => sum_{j>=J} eta_j <= 100 z_J;
      d = 4: z_{j+1} <= 161 z_j^2 <= z_j/60, D_j <= 15 z_j, eta_j <= expm1(255 z_j) => sum_{j>=J} eta_j <= 260 z_J."""
    D, rows, zs = (chain3 if d == 3 else chain4)(eps0)
    J = len(D) - 1
    print(f"\n[d={d}] seme Delta(n0) <= {eps0}   ({label})")
    print("  k   Delta(2^k n0) <=      eta_k = exp(2^d D_k + D_(k+1)) - 1 <=     4 d eta_k <=     4 d sum_(j>=k) eta_j <=")
    etas = []
    for k in range(J):
        u = 2 ** d * D[k] + D[k + 1]
        etas.append(expm1_up(u) if u < 1 else None)
    assert zs[J] <= Fr(1, 10**5), "coda non coperta: aumentare i passi"
    tail = (100 if d == 3 else 260) * zs[J]
    for k in range(5):
        if etas[k] is None:
            print(f"  {k}   {f(D[k]):>18}   (esponente >= 1: nessun limite)"); continue
        tot = None if any(e is None for e in etas[k:]) else sum(etas[k:]) + tail
        print(f"  {k}   {f(D[k]):>18}   {f(etas[k]):>18}   {f(4 * d * etas[k]):>16}   {f(4 * d * tot) if tot is not None else '-':>16}")
    print(f"  z_J al passo J = {J}: <= {f(zs[J],3)};  coda sum_(j>=J) eta_j <= {f(tail,3)}")
    return D

if __name__ == "__main__":
    print("== Lemma V: costanti (razionali esatti, maggioranti arrotondati per eccesso a 1e-30) ==")
    ds = -math.log(97 / 98)
    print(f"delta_s = -log(97/98) = {ds:.10f} (virgola mobile, solo per riferimento)")
    for eps, lab in [("0.001531471807", "beta = 1,50, [cert] band-grid via continuum/ C1"),
                     ("0.00777", "beta = 1,5, [cert] seed-reimpl via nucleo/ par. 6"),
                     ("0.0102566", "soglia simmetrica delta_s (arrotondata per eccesso)"),
                     ("0.031", "soglia asimmetrica"), ("0.050", "soglia asimmetrica")]:
        report(3, eps, lab)
    print("\n== Raddoppio 4D: ricontrollo indipendente delle soglie di feasibility-4d ==")
    for eps in ["0.010", "0.014", "0.0175", "0.020", "0.025"]:
        try:
            D, rows, _ = chain4(eps, steps=4)
            mx = [max(r) for r in rows]
            print(f"  Delta <= {eps}: max_j a_j dopo 1,2,3 gradini <= {f(mx[0],10)}, {f(mx[1],10)}, {f(mx[2],10)};"
                  f"  Delta ai gradini 1,2,3 <= {f(D[1],6)}, {f(D[2],6)}, {f(D[3],6)}")
        except AssertionError as e:
            print(f"  Delta <= {eps}: mappa fuori dominio ({e})")
    for eps in ["0.010", "0.014"]:
        report(4, eps, "soglia 4D")
    print("\n== Lemma C in d dimensioni: taglia minima t*E1 >= 2 ln(2 W / eps0), W = 2^d - 1 ==")
    for d, eps in [(3, 0.031), (3, 0.050), (4, 0.010), (4, 0.0175)]:
        W = 2 ** d - 1
        print(f"  d={d}, eps0={eps}: t*E1 >= {2 * math.log(2 * W / eps):.3f}  [aritmetica in virgola mobile]")
    print("\n== 4D: passi 'fattore 2' fra accoppiamento di riferimento e crossover (un loop) [stima] ==")
    b = 11 * 2 / (24 * math.pi ** 2)   # b = 11 C_A / (24 pi^2), C_A = 2: 1/g^2 = 1/gbar^2 + b log(1/a)
    dbeta = 4 * b * math.log(2)        # beta = 4/g^2 (SU(2))
    print(f"  b = 11*2/(24 pi^2) = {b:.5f};  d beta per raddoppio = 4 b ln 2 = {dbeta:.4f}")
    for bbar in [2.5, 3.0, 4.0, 6.0, 10.0, 20.0]:
        k = (bbar - 2.3) / dbeta
        print(f"  beta_bar = {bbar:5.1f}: passi fattore 2 fino a beta ~ 2,3: {k:6.1f}; rapporto di scala 2^k = {2**k:.3g}")

def gap_table(d, eps0, n0, label, J=4):
    """Corollario R (fette rettangolari): per ogni fetta S con lati in [m_k, 4 m_k], m_k = 2^k n0,
       gap(S) >= ln(1/eta_k)/m_k.  Per k >= J (d = 3, z_J <= 1e-5): eta_k <= 64 z_k, 29 z_k <= (29 z_J)^(2^(k-J))
       => gap >= [ln(1/(29 z_J)) - ln(64/29)] / (2^J n0).  Log in virgola mobile, stampati arrotondati per difetto."""
    D, rows, zs = (chain3 if d == 3 else chain4)(eps0)
    fl = lambda x: math.floor(x * 1000) / 1000
    out = []
    for k in range(J):
        u = 2 ** d * D[k] + D[k + 1]
        if u >= 1: out.append(None); continue
        e = expm1_up(u)
        out.append(fl(math.log(1 / float(e)) / (2 ** k * n0)) if e < 1 else None)
    assert d == 3 and zs[J] <= Fr(1, 10**5)
    tail = fl((math.log(1 / (29 * float(zs[J]))) - math.log(64 / 29)) / (2 ** J * n0))
    print(f"  [d={d}] seme {eps0} a n0={n0} ({label}): gap >= {out} per k=0..{J-1}; per ogni k >= {J}: >= {tail};"
          f"  minimo sui k con limite: {min([o for o in out if o is not None] + [tail])}")

if __name__ == "__main__":
    print("\n== Corollario R: gap (unita' di reticolo) su fette con lati in [2^k n0, 4*2^k n0] ==")
    gap_table(3, "0.001531471807", 4, "beta = 1,50")
    gap_table(3, "0.00777", 4, "beta = 1,5 (seed-reimpl)")
    gap_table(3, "0.0102566", 4, "celle sotto delta_s")
    gap_table(3, "0.031", 4, "celle sotto 0,031", J=5)
    gap_table(3, "0.050", 4, "celle sotto 0,050", J=6)

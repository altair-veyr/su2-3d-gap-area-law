import os
#!/usr/bin/env python3
"""Referee: (a) riesegue le soglie di fluxfree_numbers.py; (b) variante 'stretta' della mappa FF che usa
le simmetrie esatte di permutazione (d_1(n,2n,2n)=z, d_2(2n,n,2n)=z, d_3(4n,2n,n)=d_2(4n,n,2n));
(c) sensibilita' del maggiorante alle incertezze sui dati. Tutto [N] sul modello [C] dell'autore."""
import sys, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/..")
from fluxfree_numbers import *

def ff_tight(xh, yh, zh, r0, r1, r2, r3, r4, R2):
    a = G(zh, r2)                                        # d_1(2n,2n,2n) <- d_1(n,2n,2n) = z
    gy = G(yh, r1)
    B1 = 2*zh + a + 2*L2(r3)                             # d_3(4n,2n,n) = d_2(4n,n,2n)
    rho_b = min(1.0, 2*r2*r2*math.exp(gy))
    b = G(B1, rho_b)
    rho_c2 = min(1.0, 2*r3*r3*math.exp(gy))
    C1 = 2*B1 + b + 2*L2(rho_c2)
    rho_3_42 = min(1.0, 2*r2*r2*math.exp(gy))
    gx = G(xh, r0)
    rho_2_4 = min(1.0, 2*r1*r1*math.exp(gx))
    d2_42 = G(2*yh + gy + 2*L2(r4), rho_2_4)
    rho_c = min(1.0, 2*rho_3_42**2*math.exp(d2_42))
    c = G(C1, rho_c)
    return 4*a + 2*b + c + 8*math.log1p(R2)

if __name__ == "__main__":
    print("soglie (riesecuzione del codice dell'autore, poi variante stretta)")
    for name, d in (("delta_s", DS), ("0.031", 0.031), ("0.050", 0.050)):
        s1 = threshold(lambda s: ff_bound(*seed(s)), d)
        s2 = threshold(lambda s: ff_tight(*seed(s)), d)
        print(f"  {name}: FF autore {s1}   FF stretta {s2}")
    print("\nconfronto maggiorante autore vs stretto (modello):")
    for s in (1.5, 1.6, 1.8, 2.0):
        sd = seed(s)
        print(f"  s={s}: autore {ff_bound(*sd):.5f}  stretto {ff_tight(*sd):.5f}")
    print("\nsensibilita' a s=1.826 (delta=0.031), perturbazioni additive sui dati:")
    s = 1.826
    base = list(seed(s)); b0 = ff_bound(*base)
    names = ["xh", "yh", "zh", "r0", "r1", "r2", "r3", "r4", "R2"]
    print(f"  base {b0:.5f}")
    for k, nm in enumerate(names):
        for eps in (1e-3, 1e-4):
            p = list(base); p[k] += eps
            print(f"   +{eps:g} su {nm}: {ff_bound(*p)-b0:+.2e}", end="")
        print()

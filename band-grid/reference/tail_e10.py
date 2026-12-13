#!/usr/bin/env python3
"""RE10: tetti di coda elettrica dai pesi di Bessel, in aritmetica razionale.

Reimplementazione indipendente: nessun import da certify-ff/.
I_n(x) = somma_k (x/2)^(n+2k) / (k! (n+k)!) con x = beta.
r_n = I_{n+1}(beta) / I_1(beta)  (n = etichetta di spin raddoppiata).

Per ogni configurazione neutra di link si valuta d_s = prod_e r_{n_e}
(maggiorante). Si confrontano:
  - max_{E=10, c=0} d_s   contro  r_1^12   (coda CFF4)
  - max_{E=12, c=0} d_s   contro  r_1^14   (coda raffinata E10)
Uso: .venv/bin/python review-e10/tail_e10.py
"""
from fractions import Fraction as Fr
import sys
from math import factorial

sys.path.insert(0, __file__.rsplit('/', 1)[0])
from basis_count import configurations          # enumeratore indipendente

ORDERS = 70


def bessel_interval(n, beta):
    """(lo, hi) razionali di I_n(beta), n intero >= 0, termini tutti positivi."""
    x = Fr(beta) / 2
    term = x**n / factorial(n)
    total = term
    for k in range(1, ORDERS + 1):
        term = term * x * x / (k * (k + n))
        total += term
    # coda: termine successivo e rapporto geometrico maggiorato
    nxt = term * x * x / ((ORDERS + 1) * (ORDERS + 1 + n))
    ratio = x * x / ((ORDERS + 2) * (ORDERS + 2 + n))
    assert ratio < 1
    tail = nxt / (1 - ratio)
    return total, total + tail


def r_interval(n, beta, cache):
    """(lo, hi) razionali di r_n = I_{n+1}/I_1; cache per ordine, non per n."""
    def I(m):
        if m not in cache:
            cache[m] = bessel_interval(m, beta)
        return cache[m]
    lo_n, hi_n = I(n + 1)
    lo_1, hi_1 = I(1)
    return lo_n / hi_1, hi_n / lo_1


def unconstrained_max(energy, beta, cache):
    """Max prod r_{n_e} su TUTTE le assegnazioni di link con somma E (nessun
    vincolo di vertice): serve a dire quanto la neutralita' morde."""
    best = (Fr(0), None)
    from basis_count import compositions
    for spins in compositions(energy, 8):
        prod_hi = Fr(1)
        for a in spins:
            if a:
                prod_hi *= r_interval(a, beta, cache)[1]
        if prod_hi > best[0]:
            best = (prod_hi, spins)
    return best


def main():
    for beta in (Fr(7, 4), Fr(9, 5)):
        cache = {}
        print(f"\n=== beta = {beta} = {float(beta)}")
        for n in range(0, 15):
            lo, hi = r_interval(n, beta, cache)
            print(f"  r_{n:2d} in [{float(lo):.15e}, {float(hi):.15e}]")
        for energy in (10, 12):
            weights = []
            for E, charge, spins, _ in configurations(energy):
                if E != energy or charge != 0:
                    continue
                prod_hi = Fr(1)
                prod_lo = Fr(1)
                for a in spins:
                    if a:
                        lo, hi = r_interval(a, beta, cache)
                        prod_lo *= lo
                        prod_hi *= hi
                weights.append((prod_hi, prod_lo, spins))
            best_hi = max(w[0] for w in weights)
            best = max(weights, key=lambda w: w[0])
            print(f"  E={energy} neutre: {len(weights)} configurazioni")
            print(f"    max d_s (sup)  = {float(best_hi):.15e}"
                  f"   spins {best[2]}")
            print(f"    (minorante corrispondente {float(best[1]):.15e})")
            ub, ub_spins = unconstrained_max(energy, beta, cache)
            print(f"    max senza vincoli di vertice = {float(ub):.15e}"
                  f"  spins {ub_spins}")
            power = 12 if energy == 10 else 14
            lo, hi = r_interval(1, beta, cache)
            v_lo, v_hi = lo**power, hi**power
            print(f"    r_1^{power} in [{float(v_lo):.15e}, "
                  f"{float(v_hi):.15e}]")
            alpha = max(best_hi, v_hi)
            alpha_name = "alpha_10" if energy == 10 else "alpha_12"
            print(f"    {alpha_name} = max{{r_1^{power}, max d_s}} = "
                  f"{float(alpha):.14e}  -> {alpha:.14e}")
        # quante configurazioni realizzano il massimo (il tetto e' il sup su
        # tutte, non su una sola): utile per dire quanto e' robusto
        top = max(w[0] for w in weights)
        n_top = sum(1 for w in weights if w[0] == top)
        ties = sorted({w[2] for w in weights if w[0] == top})
        print(f"    configurazioni a E={energy} che realizzano il massimo: "
              f"{n_top}")
        for t in ties:
            print(f"      {t}")
        # ipotesi della coda: (a) beta/6 <= r_1; (b) I_{m+1}/I_m <= r_1 per
        # m >= 2, da cui r_n <= r_1^n per induzione.
        lo1, hi1 = r_interval(1, beta, cache)
        print("    ipotesi della coda r_n <= r_1^n:")
        print(f"      beta/6 = {float(Fr(beta)/6):.9f}  <= r_1 = "
              f"{float(lo1):.9f}? {Fr(beta)/6 <= lo1}")
        bad = []
        bad_std = []
        for m in range(2, 21):
            lo_m, hi_m = cache[m]        # cache[m] = I_m (popolata sopra)
            lo_n, hi_n = cache[m + 1] if (m + 1) in cache else \
                bessel_interval(m + 1, beta)
            cache[m + 1] = (lo_n, hi_n)
            if not hi_n / lo_m <= hi1:
                bad.append(m)
            # forma dichiarata in CFF4: I_{m+1}/I_m <= beta/(2(m+1))
            if not hi_n / lo_m <= Fr(beta) / (2*(m+1)):
                bad_std.append(m)
        print(f"      I_(m+1)/I_m <= r_1 per m = 2..20: "
              f"{bad if bad else 'nessuna violazione'}")
        print(f"      I_(m+1)/I_m <= beta/(2(m+1)) per m = 2..20: "
              f"{bad_std if bad_std else 'nessuna violazione'}")
        bad = [n for n in range(2, 21)
               if not r_interval(n, beta, cache)[1] <= hi1**n]
        print(f"      r_n <= r_1^n per n = 2..20: "
              f"{bad if bad else 'nessuna violazione'}")
        # le quattro code stampate nei log, con la stessa formattazione
        r1lo, r1hi = r_interval(1, beta, cache)

        def exact_max(energy):
            top = Fr(0)
            for E, charge, spins, _ in configurations(energy):
                if E == energy and charge == 0:
                    prod = Fr(1)
                    for a in spins:
                        if a:
                            prod *= r_interval(a, beta, cache)[1]
                    top = max(top, prod)
            return top

        # ordine identico a temple-e10.py: (r_1^10, alpha_10, r_1^12, alpha_12)
        tails = [r1hi**10, max(exact_max(10), r1hi**12), r1hi**12,
                 max(exact_max(12), r1hi**14)]
        # forma chiusa del massimo: d_s = prod r_{n_e}
        r2hi = r_interval(2, beta, cache)[1]
        r3hi = r_interval(3, beta, cache)[1]
        print(f"    forma chiusa: max d_s(E=10) = r_1^7 r_3 = "
              f"{float(r1hi**7*r3hi):.14e}")
        print(f"                  max d_s(E=12) = r_1^4 r_2^4 = "
              f"{float(r1hi**4*r2hi**4):.14e}")
        print(f"                  r_1^14 = {float(r1hi**14):.14e}  "
              f"(rapporto alpha_12/r_1^14 = "
              f"{float(max(exact_max(12), r1hi**14)/r1hi**14):.3f})")
        print("    code stampate nei log, ordine "
              "(r_1^10, alpha_10, r_1^12, alpha_12):")
        print("      ricalcolo " + " ".join(f"{float(t):.14e}" for t in tails))
        if beta == Fr(7, 4):
            print("      log       ['0.00008256268732', '0.00003136292636', "
                  "'0.00001259333002']")
        else:
            print("      log       ['0.00010322390030', '0.00003946373392', "
                  "'0.00001646403641', '0.00000407579278']")


if __name__ == "__main__":
    main()

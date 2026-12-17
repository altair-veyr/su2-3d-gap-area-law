"""Controllo indipendente delle costanti del Teorema del flusso (osare-astra-3 §1) [cert, aritmetica razionale].

Non importa nulla dal progetto: exp/log da ratbounds.py (scritto qui). Ogni riga riproduce una disuguaglianza
del README OSA3 nella forma usata dalla prova (dove la prova usa -log(1-2w), qui si usa log_up esatto, non la
maggiorazione 2w/(1-2w)). In fondo: dipendenza di s dalla soglia Delta(4) [cert per i valori stampati,
ottimizzazione di q e B solo numerica].
Uso (dalla radice): .venv/bin/python -B review-osare-astra-3/indep_flux.py
"""
from fractions import Fraction as Q
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ratbounds import exp_up, exp_lo, log_up, log_lo, rup, rdn, show_up, show_dn

ok = []


def check(label, lhs, rhs, strict=True):
    good = lhs < rhs if strict else lhs <= rhs
    ok.append(good)
    print(f"{'OK ' if good else 'NO '} {label}: {show_up(lhs, 12)} < {show_dn(rhs, 12)}   [{float(lhs):.4e} < {float(rhs):.4e}]")


def F_up(x):
    """F(x) = -log(1 - (e^x-1)^2/2), maggiorante (F crescente)."""
    v = rup((exp_up(x) - 1) ** 2 / 2)
    assert v < 1
    return log_up(1 / (1 - v))


def tight(z):
    """Mappa stretta (paper Lemma tight three-step): da z >= e(n) maggioranti di e(2n) e Delta(2n)."""
    a = F_up(z)
    b = F_up(2 * z + a)
    c = F_up(4 * z + 2 * a + b)
    return c, rup(4 * a + 2 * b + c)


def flux(D4, a=Q('0.001615'), d=Q('0.01655'), t=None, v=None, q=Q('0.00028'), B=Q('0.0173'), verbose=True):
    """Ripercorre la prova di OSA3 §1 con ipotesi Delta(4) <= D4; restituisce True se tutte le disuguaglianze valgono."""
    res = []

    def chk(label, lhs, rhs):
        good = lhs < rhs
        res.append(good)
        if verbose:
            ok.append(good)
            print(f"{'OK ' if good else 'NO '} {label}: {show_up(lhs, 12)} < {show_dn(rhs, 12)}   [{float(lhs):.4e} < {float(rhs):.4e}]")
    theta4 = Q('12.9') * D4
    if t is None:
        t = rup(theta4 * 1000 + Q(1, 10**9)) / 1000
    chk("theta(4) = 12.9*Delta4 < t", theta4, t)
    chk("criterio BH a l=4: Delta4 <= 0.069", D4, Q('0.069') + Q(1, 10**15))
    e8, _ = tight(D4)
    theta8 = Q('12.9') * e8
    if v is None:
        v = rup(theta8 * 1000 + Q(1, 10**9)) / 1000
    chk("theta(8) = 12.9*e(8) < v  [e(8) <= c(D4), mappa stretta]", theta8, v)
    R, E = a * t * t, d * t * t
    D = (D4 + E) / 8
    w = rup((exp_up(5 * D) - 1) ** 4)
    chk("z(8,20,8) <= A(4,20)^4 <= (e^{5D}-1)^4 = w;  2w < 1", 2 * w, Q(1))
    u8 = rup(2 * (R * R + log_up(1 / (1 - 2 * w))))
    chk("base u_8 <= (8/4)[r_16 - log(1-2w)] < B q", u8, B * q)
    chk("2 t^2 < 1  (=> h t^{2h} <= t^2 per h = 2^j)", 2 * t * t, Q(1))
    chk("t^68 < q", t ** 68, q)
    chk("v^26 < q^4", v ** 26, q ** 4)
    C = 17 * B + a ** 34 / 2
    H = rup(C ** 4 * exp_up(136 * E))
    chk("2 H q^4 < 1", 2 * H * q ** 4, Q(1))
    step = rup((a ** 13 + log_up(1 / (1 - 2 * H * q ** 4)) / q ** 4) / 4)
    # -log(1-2H q^{4h^2})/q^{4h^2} e' crescente nell'argomento; il massimo e' a h=1, cioe' q^4
    chk("passo: [a^13 - log(1-2Hq^4)/q^4]/4 < B/2", step, B / 2)
    chk("t^32 < q", t ** 32, q)
    chk("M>=128: (32B + a^16/2) e^{64E} < 1", rup((32 * B + a ** 16 / 2) * exp_up(64 * E)), Q(1))
    chk("16<=M<128: (8B + R^2/(2q)) e^{16E} < 1", rup((8 * B + R * R / (2 * q)) * exp_up(16 * E)), Q(1))
    chk("4<=M<16: (e^{4D}-1)^4 < q", rup((exp_up(4 * D) - 1) ** 4), q)
    s_lo = rdn(log_lo(1 / q) / 64)
    if verbose:
        print(f"    s = log(1/q)/64 >= {show_dn(s_lo, 9)}")
    return all(res), s_lo


print("== 1. Le costanti di OSA3 §1 con Delta(4) <= 0.0449, t = 0.58, v = 0.274 ==")
good, s = flux(Q('0.0449'), t=Q('0.58'), v=Q('0.274'))
check("s > 0.127823", Q('0.127823'), s)

print("\n== 2. Applicazione: Delta(2) <= 0.050 su (0;0.50] => Delta(4) ==")
_, D4from2 = tight(Q('0.05'))
check("Delta(4) <= 4a+2b+c da z = 0.05", D4from2, Q('0.0449'))
print("   (OSA3 dichiara 0.043852797)")
for lab, val in [("[0.50;1.50] (full-band-corrected/out/cells_ff.log, max)", '0.016781039253'),
                 ("[1.50;1.80] (band-grid-2/cells-final.log, cella [1.79;1.795])", '0.044888407760')]:
    check("Delta(4) " + lab, Q(val), Q('0.0449'))
print("   margine minimo sull'ipotesi: 0.0449 - 0.044888407760 =", show_dn(Q('0.0449') - Q('0.044888407760'), 12))

print("\n== 3. Sensibilita' [cert per ogni riga OK; scelta di q, B numerica] ==")
print("   Delta4      q          B        s >=      (stessa struttura: m=20,n=16; 34h,26h)")
for D4 in ['0.0449', '0.031', '0.016781039253', '0.0102565', '0.005']:
    best = None
    for qs in ['0.00028', '0.0001', '0.00005', '0.00002', '0.00001', '0.000005', '0.000002', '0.000001']:
        for Bs in ['0.0173', '0.017', '0.016', '0.015', '0.012', '0.01', '0.008', '0.005']:
            g, s = flux(Q(D4), q=Q(qs), B=Q(Bs), verbose=False)
            if g and (best is None or s > best[2]):
                best = (qs, Bs, s)
    if best:
        print(f"   {D4:<12} {best[0]:<10} {best[1]:<8} {show_dn(best[2], 6)}")
    else:
        print(f"   {D4:<12} nessuna scelta della griglia chiude")
# Soglia oltre la quale lo schema (con t, v adattati) non chiude con q = 0.00028, B = 0.0173
lo_, hi_ = Q('0.0449'), Q('0.069')
for _ in range(30):
    mid = (lo_ + hi_) / 2
    if flux(mid, verbose=False)[0]:
        lo_ = mid
    else:
        hi_ = mid
print(f"   con q=0.00028, B=0.0173 lo schema chiude fino a Delta(4) ~ {float(lo_):.6f} [N, bisezione]")

print("\nTUTTO OK" if all(ok) else "\nATTENZIONE: qualche disuguaglianza fallisce")

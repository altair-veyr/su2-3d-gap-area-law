"""Ricostruzione indipendente della cella [1.80, t] di OSA3 §2 dai valori puntuali dell'archivio HG2.

Indipendente da bridge.py: non importa ff-referee-grid.py ne' ff_map_check.py; exp/log da ratbounds.py (scritto qui);
mappa FF riscritta dall'enunciato del Teorema FF (paper-2026/paper.tex, riga ~586); c0 con serie propria.
Differenze di metodo rispetto a bridge.py (volute, per non replicarne eventuali errori):
 - corda in log(beta) per le tracce cariche presa esatta e maggiorata, su ogni pezzo [x0,x1], dalla sua
   tangente in x0 (la corda in log x e' concava in x), invece del resto (b-a)^2/(8a^2 log(b/a)) congelato;
 - la cella e' divisa in K pezzi; su ogni pezzo ogni ingresso e' una differenza affine, massimizzata agli estremi;
 - variante "solo archivi": la pendenza dei minoranti usa solo i punti d'archivio primitivi 1.70 e 1.75
   (non i punti interpolati 1.78, 1.79, 1.795 prodotti da cell-grid.py).
Ingressi usati come dati (non ricontrollati): band-grid-2/points-final.log (ipotesi HG2 §3, H2-H5, Lemma M).
Uso (dalla radice): .venv/bin/python -B review-osare-astra-3/indep_cell.py
"""
from fractions import Fraction as Q
from math import factorial
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ratbounds import exp_up, exp_lo, log_up, log_lo, rup, rdn, show_up, show_dn

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
rows = {Q(r['beta']): r for r in map(json.loads, open(os.path.join(ROOT, 'band-grid-2/points-final.log')))}
A, B = Q('1.80'), Q('1.85')
V = [8, 16, 32, 64]                     # tori 222, 422, 442, 444
LEFT_ALL = [Q(s) for s in ('1.70', '1.75', '1.78', '1.79', '1.795')]
LEFT_ARCH = [Q(s) for s in ('1.70', '1.75')]


def logc0(beta, upper):
    """c0 = sum_k (beta^2/4)^k / (k!(k+1)!) = 2 I_1(beta)/beta; 30 termini, coda <= 2 * termine 30."""
    u = beta * beta / 4
    s = sum(u ** k / (factorial(k) * factorial(k + 1)) for k in range(30))
    if upper:
        s += 2 * u ** 30 / (factorial(30) * factorial(31))
        return log_up(rup(s))
    return log_lo(rdn(s))


def logP(s, i, upper):
    """log P_raw (normalizzazione c0^{3V} ripristinata) al punto s, torus i."""
    p = Q(rows[s]['traces'][i]['P'][1 if upper else 0])
    return (log_up(p) if upper else log_lo(p)) + 3 * V[i] * logc0(s, upper)


def logN_end(s, i, j):
    """maggiorante di log N_raw + V s all'estremo s; j >= 0: numeratore r_j su torus i; j = -1: O su 422."""
    if j >= 0:
        v = logP(s, i, True) + log_up(Q(rows[s]['r_upper'][j]))
    else:
        v = log_up(Q(rows[s]['odd_422_upper'])) + 3 * V[i] * logc0(s, True)
    return v + V[i] * s


class Cell:
    def __init__(self, t, left):
        self.t = t
        # maggiorante di log P_raw: corda tra A e B (convessita' in beta)
        self.UA = [logP(A, i, True) for i in range(4)]
        self.UB = [logP(B, i, True) for i in range(4)]
        # minorante: retta da A con pendenza max delle secanti sinistre
        self.LA = [logP(A, i, False) for i in range(4)]
        self.S = [max((self.LA[i] - logP(s, i, True)) / (A - s) for s in left if s in rows) for i in range(4)]
        self.lAB = log_lo(B / A)

    def Pup(self, i, x):
        return self.UA[i] + (self.UB[i] - self.UA[i]) * (x - A) / (B - A)

    def Plo(self, i, x):
        return self.LA[i] + self.S[i] * (x - A)

    def Tup(self, i, j, x0):
        """retta (affine) che maggiora log N_raw(x) su [x0, B]: tangente in x0 della corda esatta in log x
        h(x) = GA + (GB-GA) log(x/A)/log(B/A) (concava, quindi sotto la sua tangente), meno V x."""
        GA, GB = logN_end(A, i, j), logN_end(B, i, j)
        assert GB > GA
        h0 = GA + (GB - GA) * (log_up(x0 / A) if x0 > A else Q(0)) / self.lAB
        sl = (GB - GA) / (self.lAB * x0)
        return lambda x: h0 + sl * (x - x0) - V[i] * x

    def inputs(self, x0, x1):
        """maggioranti dei nove ingressi su [x0, x1]: ogni differenza e' affine in x, quindi max agli estremi."""
        ends = (x0, x1)
        xyz = [rup(max(2 * self.Pup(i, x) - self.Plo(i + 1, x) for x in ends)) for i in range(3)]
        rr = []
        for j, i in enumerate([0, 1, 2, 2, 1]):
            T = self.Tup(i, j, x0)
            rr.append(exp_up(rup(max(T(x) - self.Plo(i, x) for x in ends))))
        TO = self.Tup(1, -1, x0)
        R2 = rup(3 * exp_up(rup(max(4 * TO(x) - self.Plo(3, x) for x in ends))))
        return xyz + rr + [R2]


def G(s, r):
    v = rup((1 + r * r) * exp_up(s) - 1)
    v = max(v, Q(0))
    assert v < 1, "fuori dal dominio di G"
    return log_up(1 / (1 - v * v))


def Lr(r):
    return log_up(1 + r * r)


def cap(r):
    return min(Q(1), r)


def FF(x, y, z, r0, r1, r2, r3, r4, R2):
    """Teorema FF (forma stretta), valutato per eccesso; la mappa e' monotona crescente in ogni ingresso."""
    gx, gy, a = G(x, r0), G(y, r1), G(z, r2)
    B1 = 2 * z + a + 2 * Lr(r3)
    rb = cap(rup(2 * r2 * r2 * exp_up(gy)))
    b = G(B1, rb)
    rc2 = cap(rup(2 * r3 * r3 * exp_up(gy)))
    C1 = 2 * B1 + b + 2 * Lr(rc2)
    rh = cap(rup(2 * r1 * r1 * exp_up(gx)))
    h = G(2 * y + gy + 2 * Lr(r4), rh)
    rc = cap(rup(2 * rb * rb * exp_up(h)))
    c = G(C1, rc)
    return rup(4 * a + 2 * b + c + 8 * log_up(1 + R2))


def cell_bound(t, K, left):
    c = Cell(t, left)
    worst, winp = Q(-1), None
    for k in range(K):
        x0, x1 = A + (t - A) * k / K, A + (t - A) * (k + 1) / K
        inp = c.inputs(x0, x1)
        f = FF(*inp)
        if f > worst:
            worst, winp = f, inp
    return worst, winp


if __name__ == "__main__":
    # 0) controllo del valutatore FF sul punto d'archivio 1.80: ingressi archiviati -> FF_upper archiviato
    r = rows[A]
    inp = [Q(v) for v in r['x_y_z_upper']] + [Q(v) for v in r['r_upper']] + [Q(r['R2_upper'])]
    print("FF indipendente sugli ingressi archiviati a 1.80:", show_up(FF(*inp), 9), " archivio:", r['FF_upper'])
    print("pendenze delle rette inferiori (tutti i punti / solo archivi):")
    ca, cr = Cell(A + Q(1, 1000), LEFT_ALL), Cell(A + Q(1, 1000), LEFT_ARCH)
    for i in range(4):
        print(f"   torus {['222','422','442','444'][i]}: {float(ca.S[i]):.6f} / {float(cr.S[i]):.6f}")
    print("\n t        K   punti sinistri   Delta(4) <=     ingressi del pezzo peggiore (x y z r0..r4 R2)")
    for t in ['1.801', '1.8035', '1.8042', '1.8043', '1.805']:
        for K, left, lab in [(1, LEFT_ALL, 'tutti'), (16, LEFT_ALL, 'tutti'), (16, LEFT_ARCH, 'solo archivi')]:
            f, w = cell_bound(Q(t), K, left)
            print(f" {t:<8} {K:<3} {lab:<15} {show_up(f, 9)}   " + " ".join(show_up(v, 6) for v in w), flush=True)


def sensitivity(t=Q('1.8042'), K=4):
    """[cert per ogni valutazione] massimo spostamento uniforme eps (in log) dei MAGGIORANTI archiviati a 1.85
    (P dei tori, r_j, O) che lascia la cella [1.80, t] sotto 0.075; bisezione su eps."""
    import copy
    global rows
    orig = rows
    def bound_with(eps):
        global rows
        rows = copy.deepcopy(orig)
        r = rows[B]
        f = exp_up(eps)
        for tr in r['traces']:
            tr['P'][1] = str(rup(Q(tr['P'][1]) * f))
        r['r_upper'] = [str(rup(Q(v) * f)) for v in r['r_upper']]
        r['odd_422_upper'] = str(rup(Q(r['odd_422_upper']) * f))
        b, _ = cell_bound(t, K, LEFT_ALL)
        rows = orig
        return b
    lo, hi = Q(0), Q(1, 100)
    for _ in range(25):
        mid = (lo + hi) / 2
        if bound_with(mid) < Q('0.075'):
            lo = mid
        else:
            hi = mid
    return lo


if __name__ == "__main__":
    eps = sensitivity()
    print(f"\nsensibilita': la cella [1.80, 1.8042] resta sotto 0.075 finche' i maggioranti a 1.85 crescono di "
          f"meno di un fattore exp({float(eps):.3e}) (spostamento relativo ~ {float(eps):.2e})")

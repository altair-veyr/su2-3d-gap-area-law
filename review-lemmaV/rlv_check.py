#!/usr/bin/env python3
"""review-lemmaV/rlv_check.py -- referee RLV: ricalcolo indipendente delle costanti del Lemma V,
del Corollario R e dei minoranti del teorema principale (paper-2026).

Indipendente da complete-theory/lemma_v.py (non importato). Aritmetica decimale con arrotondamento
diretto: tutte le operazioni + - * / sono eseguite nel contesto UP (ROUND_CEILING) o DN (ROUND_FLOOR);
exp e ln di `decimal` sono correttamente arrotondate (half-even), quindi le allarghiamo di 2 ulp.
Ogni quantita' stampata come "<=" e' un maggiorante rigoroso, ogni "gap >=" un minorante rigoroso,
DATE le formule (mappa stretta, Lemma C.1, Lemma V) e il seme.

Due modi per F(u) = -log(1 - (e^u - 1)^2/2) e per e^u - 1:
  'paper' : i maggioranti razionali usati in complete-theory (Fbar(u) = u^2/(2(1-u)^2 - u^2), e^u-1 <= u/(1-u))
  'exact' : F e expm1 veri, racchiusi con exp/ln rigorosi (controllo di robustezza: numeri piu' piccoli)
"""
from decimal import Decimal as D, Context, ROUND_CEILING, ROUND_FLOOR, MIN_EMIN, MAX_EMAX
import sys

P = 60
UP = Context(prec=P, rounding=ROUND_CEILING, Emin=MIN_EMIN, Emax=MAX_EMAX)
DN = Context(prec=P, rounding=ROUND_FLOOR, Emin=MIN_EMIN, Emax=MAX_EMAX)
HE = Context(prec=P, Emin=MIN_EMIN, Emax=MAX_EMAX)   # half-even per exp/ln


def ulp(x):
    x = abs(x)
    if x == 0:
        return D(0)
    return D(1).scaleb(x.adjusted() - P + 1, HE)


def exp_up(x):
    y = HE.exp(x); return UP.add(y, UP.multiply(2, ulp(y)))


def exp_dn(x):
    y = HE.exp(x); return DN.subtract(y, DN.multiply(2, ulp(y)))


def ln_up(x):
    y = HE.ln(x); return UP.add(y, UP.multiply(2, ulp(y)))


def ln_dn(x):
    y = HE.ln(x); return DN.subtract(y, DN.multiply(2, ulp(y)))


def expm1_up(u, mode):
    if mode == 'paper':
        assert u < 1
        return UP.divide(u, DN.subtract(1, u))
    if u < D('1e-20'):        # e^u - 1 <= u + u^2 (0 <= u <= 1)
        return UP.add(u, UP.multiply(u, u))
    return UP.subtract(exp_up(u), 1)


def F_up(u, mode):
    """maggiorante di F(u) = -log(1 - (e^u-1)^2/2), u >= 0."""
    if mode == 'paper':
        den = DN.subtract(DN.multiply(2, DN.multiply(DN.subtract(1, u), DN.subtract(1, u))), UP.multiply(u, u))
        assert u < 1 and den > 0, "fuori dominio"
        return UP.divide(UP.multiply(u, u), den)
    e = expm1_up(u, mode)
    v = UP.divide(UP.multiply(e, e), 2)
    assert v < 1, "fuori dominio"
    if v < D('1e-20'):        # -log(1-v) <= v/(1-v)
        return UP.divide(v, DN.subtract(1, v))
    return UP.minus(ln_dn(DN.subtract(1, v)))


def chain(seed, steps, mode):
    """mappa stretta (paper Lemma 'Tight three-step map'): z <= Delta(n); a<=F(z), b<=F(2z+a),
    c<=F(4z+2a+b); Delta(2n) <= 4a+2b+c; z' = c.  Restituisce Dk (k=0..steps) e zk."""
    z = D(seed); Ds = [D(seed)]; zs = [z]
    for _ in range(steps):
        a = F_up(z, mode)
        b = F_up(UP.add(UP.multiply(2, z), a), mode)
        c = F_up(UP.add(UP.add(UP.multiply(4, z), UP.multiply(2, a)), b), mode)
        Ds.append(UP.add(UP.add(UP.multiply(4, a), UP.multiply(2, b)), c))
        z = c; zs.append(z)
    return Ds, zs


def tail_check(mode):
    """Per z <= 1e-5: z' <= 29 z^2 e D' <= 7 z' (la mappa e' monotona, F crescente; basta il caso peggiore
    lineare: F(u) <= u^2/(2(1-u)^2-u^2) <= 0.50002 u^2). Verifica il fattore su z = 1e-5 e 1e-30 (rapporto c/z^2
    decresce con z per monotonia di Fbar(u)/u^2)."""
    for z in (D('1e-5'), D('1e-30')):
        Ds, zs = chain(z, 1, mode)
        assert zs[1] <= UP.multiply(29, UP.multiply(z, z)), (z, zs[1])
        assert Ds[1] <= UP.multiply(7, zs[1])
    return True


def analyse(seed, n0, mode, K=45, out=print, label=""):
    d = 3
    Ds, zs = chain(seed, K, mode)
    eta = []
    for k in range(K):
        u = UP.add(UP.multiply(2 ** d, Ds[k]), Ds[k + 1])
        eta.append(expm1_up(u, mode) if u < 1 else None)
    # coda oltre K: z_K tiny; eta_j <= expm1(63 z_j) <= 64 z_j, z_{j+1} <= 29 z_j^2 <= z_j/2 => sum_{j>=K} eta_j <= 128 z_K
    zK = zs[K]
    assert zK < D('1e-1000')
    tail = UP.multiply(128, zK)
    out(f"\n[{mode}] seme Delta({n0}) <= {seed}  {label}")
    out("  k   Delta(2^k n0) <=        eta_k <=            4d eta_k <=        4d sum_{j>=k} eta_j <=   gap>= ln(1/eta_k)/m_k")
    gaps = []
    for k in range(K):
        if eta[k] is None or eta[k] >= 1:
            g = None
        else:
            g = DN.divide(DN.minus(ln_up(eta[k])), n0 * 2 ** k)
        gaps.append(g)
        if k < 6:
            if eta[k] is None:
                out(f"  {k}   {float(Ds[k]):.6e}   (argomento >= 1)"); continue
            tot = None if any(e is None for e in eta[k:]) else UP.add(sum_up(eta[k:]), tail)
            out(f"  {k}   {float(Ds[k]):.10e}   {float(eta[k]):.10e}   {float(UP.multiply(4*d, eta[k])):.10e}   "
                f"{float(UP.multiply(4*d, tot)) if tot is not None else '-'!s:>18}   {float(g) if g is not None else '-'}")
    # minorante del gap per j >= K: L_j = ln(1/z_j) - ln 29 raddoppia almeno; ln(1/eta_j) >= ln(1/z_j) - ln 64
    LK = DN.subtract(DN.minus(ln_up(zK)), ln_up(D(29)))
    gtail = DN.divide(DN.subtract(LK, ln_up(UP.divide(64, 29))), n0 * 2 ** K)
    valid = [g for g in gaps if g is not None]
    first_bad = [k for k, g in enumerate(gaps) if g is None]
    gmin = min(valid + [gtail])
    kmin = gaps.index(min(valid))
    out(f"  gap (Cor. R, fette con lati in [m_k,4m_k], m_k={n0}*2^k): k=0..5: "
        + ", ".join('-' if g is None else f"{float(g):.6f}" for g in gaps[:6])
        + f"; k>={K}: >= {float(gtail):.6f}; minimo su tutti i k con eta<1: {gmin:.8}"
        + (f" (k = {kmin})" if gmin != gtail else " (coda)")
        + (f"; k con eta>=1 (nessun limite): {first_bad}" if first_bad else ""))
    return Ds, eta, gmin


def sum_up(xs):
    s = D(0)
    for x in xs:
        s = UP.add(s, x)
    return s


def main():
    lines = []
    out = lambda s="": (print(s), lines.append(s))
    tail_check('paper'); tail_check('exact')
    out("== RLV: ricalcolo indipendente (decimale a 60 cifre, arrotondamento diretto) ==")
    seeds = [("0.001531471807", "beta=1,50 [cert, continuum/]"), ("0.00777", "beta=1,5 [cert, seed-reimpl/]"),
             ("0.0102566", "soglia delta_s arrotondata"), ("0.031", ""), ("0.050", "")]
    for mode in ('paper', 'exact'):
        for s, lab in seeds:
            analyse(s, 4, mode, out=out, label=lab)
    # Teorema principale (a): minoranti del lemma ordinario
    out("\n== Teorema principale (a): minoranti m_M ==")
    C = D(147) / D(5)
    ds = DN.minus(ln_up(UP.divide(97, 98)))
    ds_up = UP.minus(ln_dn(DN.divide(97, 98)))
    out(f"  delta_s in [{ds:.15}, {ds_up:.15}];  C*delta_s <= {float(UP.multiply(C, ds_up)):.6f} (< 1/2 richiesto)")
    e0 = D("0.010128943967")
    r1 = DN.divide(DN.minus(ln_up(UP.multiply(C, e0))), 4)
    r2 = DN.divide(ln_dn(DN.divide(500, 147)), 8)
    r3 = DN.divide(ln_dn(DN.divide(500, 147)), 16)
    out(f"  riga 1, eps0 = {e0}: (1/4) ln(1/(C eps0)) >= {r1:.12}   (paper: 0.3028)")
    out(f"  riga 2: (1/8) ln(500/147) >= {r2:.12}   (paper: 0.1530)")
    out(f"  riga 3: (1/16) ln(500/147) >= {r3:.12}   (paper: 0.0765)")
    e15 = D("0.001531471807")
    out(f"  Osservazione beta=1,50, eps0 = {e15}: (1/4) ln(1/(C eps0)) >= {DN.divide(DN.minus(ln_up(UP.multiply(C, e15))), 4):.10}   (paper: 0.7751)")
    # verifiche del lemma ordinario: F(u) <= 3/5 u^2 su [0, 3/40] (F(u)/u^2 crescente: serie a coeff. positivi)
    u = D(3) / D(40)
    out(f"  F(3/40) <= {float(F_up(u,'exact')):.8f} <= (3/5)(3/40)^2 = {float(D(3)/5*u*u):.8f}: {F_up(u,'exact') <= D(3)/5*u*u}")
    x = UP.multiply(7, ds_up)
    out(f"  e^(7 delta_s) - 1 <= {float(expm1_up(x,'exact')):.6f} <= 8 delta_s = {float(8*ds_up):.6f}: {expm1_up(x,'exact') <= 8*ds_up}")
    out(f"  e^0.05 - 1 <= {float(expm1_up(D('0.05'),'exact')):.6f} < 1/19 = {1/19:.6f}: {expm1_up(D('0.05'),'exact') < D(1)/19}")
    # seme 0.050: Delta(8) dalla mappa stretta con F vero e con Fbar
    for mode in ('paper', 'exact'):
        Ds, _ = chain("0.050", 2, mode)
        out(f"  seme 0.050, mappa stretta [{mode}]: Delta(8) <= {float(Ds[1]):.6f}, Delta(16) <= {float(Ds[2]):.6f}")
    with open(sys.argv[1] if len(sys.argv) > 1 else "out/rlv_check.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""RCFB: valutatore indipendente della mappa FF stretta di certify-ff/CFB.

Nessun import di certify-ff/check_ff.py, review-fluxfree/ff_tight.py o
fluxfree/fluxfree_numbers.py: la mappa, exp e log sono reimplementati qui con
fractions.Fraction e arrotondamento verso l'esterno (serie con resto).

Uso:  .venv/bin/python review-cfb/ff_referee.py
"""
from fractions import Fraction as Fr
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CFF_CFB = ROOT / "certify-ff" / "assemble-cfb.log"
CFF_CFF4 = ROOT / "certify-ff" / "assemble-cff4.log"

# precisione di lavoro: 45 decimali esatti, molto piu' dei 9 stampati
QD = 10**45
TAIL = Fr(1, 10**60)
NTERMS = 55


def _ceil_q(x):
    """Arrotonda il razionale x per eccesso a 45 decimali."""
    n = x.numerator * QD
    return Fr(-((-n) // x.denominator), QD)


def _floor_q(x):
    """Arrotonda il razionale x per difetto a 45 decimali."""
    n = x.numerator * QD
    return Fr(n // x.denominator, QD)


# ---------------------------------------------------------------- exp / log
def exp_up(x):
    """Maggiorante razionale di exp(x): serie con coda geometrica."""
    if x < 0:
        return _ceil_q(1 / exp_lo(-x))
    x = _ceil_q(x)
    term = Fr(1)
    total = Fr(1)
    n = 1
    while True:
        term *= x / n
        total += term
        nxt = term * x / (n + 1)          # primo termine omesso
        ratio = x / (n + 2)
        if ratio < 1:
            tail = nxt / (1 - ratio)      # coda per eccesso
            if tail < TAIL:
                return _ceil_q(total + tail)
        n += 1
        if n > 4000:
            raise RuntimeError("exp_up non converge")


def exp_lo(x):
    """Minorante razionale di exp(x): somma parziale a termini positivi."""
    if x < 0:
        return _floor_q(1 / exp_up(-x))
    x = _floor_q(x)
    term = Fr(1)
    total = Fr(1)
    n = 0
    while True:
        n += 1
        term *= x / n
        total += term
        if term < TAIL or n > 4000:
            return _floor_q(total)


def _atanh_bounds(m, nterms=NTERMS):
    """(lo,hi) razionali per log(m), m in [1,2): serie di atanh + resto."""
    t = (m - 1) / (m + 1)
    t2 = t * t
    p = t
    s = Fr(0)
    for n in range(nterms):
        s += p / (2 * n + 1)
        p *= t2
    lo = 2 * s
    hi = lo + 2 * p / ((2 * nterms + 1) * (1 - t2))
    return lo, hi


LOG2_LO, LOG2_UP = _atanh_bounds(Fr(2))
LOG2_LO, LOG2_UP = _floor_q(LOG2_LO), _ceil_q(LOG2_UP)


def _split2(y):
    k = 0
    while y >= 2:
        y /= 2
        k += 1
    return y, k


def log_up(y):
    """Maggiorante razionale di log(y), y > 0."""
    assert y > 0
    if y < 1:
        return _ceil_q(-log_lo(1 / y))
    m, k = _split2(_ceil_q(y))
    lo, hi = _atanh_bounds(m)
    return _ceil_q(hi + k * LOG2_UP)


def log_lo(y):
    """Minorante razionale di log(y), y > 0."""
    assert y > 0
    if y < 1:
        return _floor_q(-log_up(1 / y))
    m, k = _split2(_floor_q(y))
    lo, hi = _atanh_bounds(m)
    return _floor_q(lo + k * LOG2_LO)


# ------------------------------------------------------------- mappa stretta
class OutOfDomain(Exception):
    pass


def capped(x):
    """Troncamento a [0,1] (tetto sui pesi)."""
    if x < 0:
        return Fr(0)
    if x > 1:
        return Fr(1)
    return x


def L(r):
    return log_up(1 + r * r)


def G(s, r):
    v = (1 + r * r) * exp_up(s) - 1
    if v >= 1 or v <= -1:
        raise OutOfDomain("v fuori da (-1,1)")
    return log_up(1 / (1 - v * v))


def ff(x, y, z, r0, r1, r2, r3, r4, R, detail=None):
    """Maggiorante FF stretto, tutto verso l'esterno.

      a  = G(z, r2)
      gy = G(y, r1)
      B  = 2z + a + 2L(r3)
      rb = cap(2 r2^2 e^{gy})
      b  = G(B, rb)
      C  = 2B + b + 2L(cap(2 r3^2 e^{gy}))
      gx = G(x, r0)
      d  = G(2y + gy + 2L(r4), cap(2 r1^2 e^{gx}))
      rc = cap(2 rb^2 e^{d})
      c  = G(C, rc)
      FF = 4a + 2b + c + 8 log(1+R)
    """
    a = G(z, r2)
    gy = G(y, r1)
    bridge = 2 * z + a + 2 * L(r3)
    rb = capped(2 * r2 * r2 * exp_up(gy))
    b = G(bridge, rb)
    arg = 2 * bridge + b + 2 * L(capped(2 * r3 * r3 * exp_up(gy)))
    gx = G(x, r0)
    d = G(2 * y + gy + 2 * L(r4), capped(2 * r1 * r1 * exp_up(gx)))
    rc = capped(2 * rb * rb * exp_up(d))
    c = G(arg, rc)
    total = 4 * a + 2 * b + c + 8 * log_up(1 + R)
    if detail is not None:
        detail.update(
            a=a, gy=gy, bridge=bridge, rb=rb, b=b, arg=arg,
            v_b=(1 + rb * rb) * exp_up(bridge) - 1,
            v_c=(1 + rc * rc) * exp_up(arg) - 1,
            Rterm=8 * log_up(1 + R),
            first_v=(1 + r2 * r2) * exp_up(z) - 1,
            total=total,
        )
    return total


# ------------------------------------------------------------------ utilita'
def ceil9(x):
    """Decimale a 9 cifre arrotondato per eccesso."""
    n = 10**9
    scaled = x * n
    k = -((-scaled.numerator) // scaled.denominator)
    sign = "-" if k < 0 else ""
    k = abs(k)
    return f"{sign}{k // n}.{k % n:09d}"


def dig(x):
    return f"{float(x):.12f}"


def num(s):
    return Fr(s.replace(",", ""))


# ---------------------------------------------------------------- parsing log
TORUS_LINE = re.compile(r"^\((\d), (\d), (\d)\) Z \('([^']+)', '([^']+)'\) "
                        r"P \('([^']+)', '([^']+)'\) elementary deficit upper "
                        r"\['([^']+)', '([^']+)', '([^']+)'\]")
HEAD = re.compile(r"^CFB (\S+) (CFF2/CFF4 generico|CFF4\+CFF3) "
                  r"(estremi ereditati|Temple)$")
INPUTS = re.compile(r"^FF inputs upper (\{.*\})$")
FFUP = re.compile(r"^FF upper (\S+) margins")
TAB = re.compile(r"^CFB tabella (\S+) (\S+) (\S+) (\S+) (\S+)$")


def _feed(cur, line):
    """Aggiorna un blocco con una riga; True se la riga e' stata usata."""
    if line.startswith("beta "):
        return True
    m = TORUS_LINE.match(line)
    if m:
        (i, j, k, zlo, zhi, plo, phi, d0, d1, d2) = m.groups()
        cur["tori"][len(cur["tori"])] = dict(zlo=num(zlo), zhi=num(zhi),
                                             plo=num(plo), phi=num(phi),
                                             delta=[num(d0), num(d1), num(d2)])
        return True
    m = INPUTS.match(line)
    if m:
        cur["upper"] = {k: num(v) for k, v in
                        re.findall(r"'([\w]+)': '([^']+)'", m.group(1))}
        return True
    if line.startswith("R term upper "):
        cur["rterm"] = num(line.split()[3])
        return True
    if line.startswith("first v upper "):
        cur["firstv"] = num(line.split()[3])
        return True
    if line.startswith("v_c al tetto decimale"):
        cur["vc"] = re.findall(r"'([^']+)'", line)
        return True
    if line.startswith("budget zhat per delta_s "):
        v = line.split()[-1]
        cur["zhbudget"] = None if v == "None" else num(v)
        return True
    if line.startswith("zh target with other ceilings fixed"):
        inner = re.search(r"\[(.*)\]", line).group(1)
        cur["zhtarget"] = [None if t.strip() == "None" else num(t.strip("' "))
                           for t in inner.split(",")]
        return True
    if line.startswith("Outside certified FF domain"):
        cur["domain_fail"] = line.split("domain", 1)[1].strip()
        return True
    m = FFUP.match(line)
    if m and cur["ff"] is None:
        cur["ff"] = num(m.group(1))
        cur["margins"] = [num(x) for x in re.findall(r"'([^']+)'", line)]
        return True
    return False


def _blank(beta, variant, mode, fname):
    return dict(beta=Fr(beta), variant=variant, mode=mode,
                label=f"{beta} {variant} {mode}", file=fname,
                tori={}, upper=None, ff=None, rterm=None,
                firstv=None, vc=None, domain_fail=None, margins=None,
                zhbudget=None, zhtarget=None)


def blocks(path):
    """Blocchi assegnati da 'CFB <beta> <variante> <modo>' (assemble-cfb.log)."""
    out, cur = [], None
    for line in path.read_text().splitlines():
        m = HEAD.match(line)
        if m:
            if cur is not None:
                out.append(cur)
            cur = _blank(*m.groups(), path.name)
            continue
        if cur is not None:
            _feed(cur, line)
    if cur is not None:
        out.append(cur)
    return out


def blocks_cff4(path):
    """Blocchi aperti da 'beta <b>' sotto un marcatore (assemble-cff4.log)."""
    out, cur, marker = [], None, "?"
    for line in path.read_text().splitlines():
        if line.startswith("Inherited endpoints"):
            marker = "estremi ereditati"
        elif line.startswith("CFF4 endpoints"):
            marker = "Temple"
        m = re.match(r"^beta (\S+)$", line)
        if m:
            if cur is not None:
                out.append(cur)
            cur = _blank(m.group(1), "CFF4", marker, path.name)
            continue
        if cur is not None:
            _feed(cur, line)
    if cur is not None:
        out.append(cur)
    return out


def tables(path):
    rows = {}
    for line in path.read_text().splitlines():
        m = TAB.match(line)
        if m:
            point, ffx, m1, m2, m3 = m.groups()
            rows.setdefault(Fr(point), []).append(
                (num(ffx), num(m1), num(m2), num(m3)))
    return rows


# ------------------------------------------------------------------- soglie
def delta_s_bounds(nterms=5):
    """log(98/97) = log(1+1/97): serie alternata, lo/hi razionali."""
    x = Fr(1, 97)
    lo = Fr(0)
    sign = 1
    for n in range(1, nterms + 1):
        lo += sign * x**n / n
        sign = -sign
    hi = lo + x**(nterms + 1) / (nterms + 1)
    return lo, hi


THRESHOLDS = [("delta_s", Fr("0.0102565")), ("0.031", Fr("0.031")),
              ("0.050", Fr("0.050"))]

TABLE_ROWS = [
    (Fr("1.50"), "0.008816712"),
    (Fr("1.55"), "0.002739695"),
    (Fr("1.60"), "0.004794357"),
    (Fr("1.65"), "0.008482763"),
    (Fr("1.70"), "0.015230106"),
    (Fr("1.75"), "0.028139595"),
    (Fr("1.80"), "0.054205322"),
    (Fr("1.85"), "0.111570508"),
    (Fr("1.90"), "0.258012748"),
]

README_MARGINS = {
    Fr("1.50"): ("0.001439788", "0.022183288", "0.041183288"),
    Fr("1.55"): ("0.007516805", "0.028260305", "0.047260305"),
    Fr("1.60"): ("0.005462143", "0.026205643", "0.045205643"),
    Fr("1.65"): ("0.001773737", "0.022517237", "0.041517237"),
    Fr("1.70"): ("-0.004973606", "0.015769894", "0.034769894"),
    Fr("1.75"): ("-0.017883095", "0.002860405", "0.021860405"),
    Fr("1.80"): ("-0.043948822", "-0.023205322", "-0.004205322"),
    Fr("1.85"): ("-0.101314008", "-0.080570508", "-0.061570508"),
    Fr("1.90"): ("-0.247756248", "-0.227012748", "-0.208012748"),
}


def zh_budget(u, thr, quantum=10**-6, top=10**6):
    """Tetto sufficiente su zh con gli altri ingressi fissi (bisezione)."""
    def passes(k):
        z = Fr(k, top)
        try:
            return ff(u["xh"], u["yh"], z, u["r0"], u["r1"], u["r2"],
                      u["r3"], u["r4"], u["R2"]) <= thr
        except OutOfDomain:
            return False

    if not passes(0):
        return None
    lo, hi = 0, 10**6
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if passes(mid):
            lo = mid
        else:
            hi = mid
    return Fr(lo, top)


def main():
    print("=" * 78)
    print("RCFB - ricontrollo indipendente della mappa FF stretta (CFB)")
    print("=" * 78)

    print("\n[0] autocontrollo del valutatore (riferimento Decimal a 60 cifre)")
    from decimal import Decimal, getcontext
    getcontext().prec = 70

    def dref(x):
        return Decimal(x.numerator) / Decimal(x.denominator)

    epts = [Fr(1, 10**9), Fr(1, 10**6), Fr(1, 10**4), Fr(1, 1000),
            Fr(1, 100), Fr(1, 10), Fr(1, 2), Fr(1), Fr(2), Fr(3), Fr(7, 2)]
    eviol = 0
    emax = Fr(0)
    for x in epts:
        lo, hi = exp_lo(x), exp_up(x)
        ref = dref(x).exp()
        if not (dref(lo) <= ref <= dref(hi)):
            eviol += 1
        emax = max(emax, hi - lo)
    lpts = [Fr(1, 10**9), Fr(1000001, 1000000), Fr(100069, 100000),
            Fr(1001, 1000), Fr(101, 100), Fr(11, 10), Fr(2), Fr(3),
            Fr(19, 7), Fr(10), Fr(1, 3)]
    lviol = 0
    lmax = Fr(0)
    for y in lpts:
        lo, hi = log_lo(y), log_up(y)
        ref = dref(y).ln()
        if not (dref(lo) <= ref <= dref(hi)):
            lviol += 1
        lmax = max(lmax, hi - lo)
    print(f"    exp: {len(epts)} punti, violazioni {eviol}, "
          f"ampiezza max {float(emax):.1e}")
    print(f"    log: {len(lpts)} punti, violazioni {lviol}, "
          f"ampiezza max {float(lmax):.1e}")
    zero = ff(*[Fr(0)] * 9)
    print(f"    FF con tutti gli ingressi nulli = {float(zero)} "
          f"(esatto {zero})")
    # monotonia in ogni coordinata, su un punto reale
    probe = next(x for x in blocks(CFF_CFB)
                 if x["beta"] == Fr("37/20") and x["mode"] == "Temple"
                 and x["variant"] == "CFF4+CFF3")["upper"]
    names = ("xh", "yh", "zh", "r0", "r1", "r2", "r3", "r4", "R2")
    base = ff(*[probe[k] for k in names])
    mono = 0
    for k in names:
        bump = dict(probe)
        bump[k] = probe[k] + Fr(1, 10**6)
        if ff(*[bump[j] for j in names]) < base:
            mono += 1
    print(f"    monotonia (9 coordinate, +1e-6): violazioni {mono}")

    dlo, dhi = delta_s_bounds(5)
    print("\n[1] soglia delta_s = log(98/97)")
    print("    serie alternata (5 termini) minorante :", float(dlo))
    print("    + resto                              :", float(dhi))
    print("    soglia usata nei margini             :",
          float(Fr("0.0102565")))
    print("    0.0102565 < minorante ?", dlo > Fr("0.0102565"),
          " scarto =", float(dlo - Fr("0.0102565")))

    allb = blocks(CFF_CFB) + blocks_cff4(CFF_CFF4)
    tab_cfb = tables(CFF_CFB)

    print("\n[2] riproduzione riga per riga")
    print("    (FF dai 'FF inputs upper' stampati, ricalcolo razionale)")

    verdicts = []
    for beta, tstr in TABLE_ROWS:
        target = num(tstr)
        found = [b for b in allb if b["beta"] == beta and b["ff"] == target]
        if not found:
            found = [b for b in allb
                     if b["beta"] == beta and b["upper"] is not None]
        if len(found) > 1:
            pref = [b for b in found if b["mode"] == "Temple"
                    and b["variant"] == "CFF4+CFF3"]
            found = pref or found
        b = found[0]

        u = b["upper"]
        det = {}
        try:
            mine = ff(u["xh"], u["yh"], u["zh"], u["r0"], u["r1"], u["r2"],
                      u["r3"], u["r4"], u["R2"], detail=det)
            err = None
        except OutOfDomain as e:
            mine, err = None, str(e)

        t = b["tori"]
        rec = {}
        try:
            rec["xh"] = log_up(t[0]["phi"]**2 / t[1]["plo"])
            rec["yh"] = log_up(t[1]["phi"]**2 / t[2]["plo"])
            rec["zh"] = log_up(t[2]["phi"]**2 / t[3]["plo"])
            rec["R2"] = 1 / (1 - sum(t[3]["delta"]) / 2) - 1
        except Exception as e:      # pragma: no cover
            rec["err"] = str(e)

        print(f"\n  beta = {float(beta):.2f}   [{b['file']} . {b['label']}]")
        print(f"    tabella README      {tstr}")
        print(f"    log 'FF upper'      {float(b['ff']):.9f}  "
              f"(stringa {b['ff']})")
        if mine is None:
            print(f"    ricalcolo           FUORI DOMINIO ({err})")
            verdicts.append((beta, "non riprodotto", None))
            continue
        print(f"    ricalcolo (esatto)  {dig(mine)}")
        print(f"    ricalcolo ceil 9    {ceil9(mine)}")
        d = mine - target
        print(f"    scarto vs tabella   {float(d):+.3e}  "
              f"({float(d) * 1e9:+.4f} unita' 1e-9)")

        # Gli ingressi sono stampati come ceiling a 9 decimali: il valore
        # interno sta in [stampato-1e-9, stampato].  Poiche' ff e' monotona,
        # il valore interno di FF sta in [ff(hi-1e-9), ff(hi)].
        shave = {k: v - Fr(1, 10**9) for k, v in u.items()}
        try:
            blo = ff(shave["xh"], shave["yh"], shave["zh"], shave["r0"],
                     shave["r1"], shave["r2"], shave["r3"], shave["r4"],
                     shave["R2"])
            cl, ch = num(ceil9(blo)), num(ceil9(mine))
            n_ulp = int((ch - cl) / Fr(1, 10**9))
            compat = cl <= target <= ch
            print(f"    finestra ingressi   [{float(blo):.12f}; "
                  f"{dig(mine)}]  (ampiezza {float(mine - blo):.2e})")
            print(f"    ceil 9 possibili    [{ceil9(blo)}; {ceil9(mine)}]  "
                  f"({n_ulp} ulp)  tabella dentro? {compat}")
        except OutOfDomain as e:
            cl = ch = None
            n_ulp = -1
            compat = False
            print(f"    finestra ingressi   non calcolabile ({e})")

        print("    margini (soglia-maggiorante), tabella / ricalcolo:")
        for idx, (name, thr) in enumerate(THRESHOLDS):
            m_tab = thr - target
            m_mine = thr - mine
            mt = README_MARGINS[beta][idx]
            ok = (mt == ceil9(m_tab)) or abs(m_tab - num(mt)) < Fr(1, 10**12)
            print(f"      {name:8s} {float(m_tab):+.9f} / "
                  f"{float(m_mine):+.9f}   README {mt}  "
                  f"{'OK' if ok else 'DIVERSO'}")

        print("    controlli su quantita' ausiliarie del log:")
        if b["rterm"] is not None:
            print(f"      R term  log {float(b['rterm']):.9f}  "
                  f"ricalc {float(det['Rterm']):.9f}  "
                  f"diff {float(det['Rterm'] - b['rterm']):+.1e}")
        if b["firstv"] is not None:
            print(f"      first v log {float(b['firstv']):.9f}  "
                  f"ricalc {float(det['first_v']):.9f}  "
                  f"diff {float(det['first_v'] - b['firstv']):+.1e}")
        if b["vc"]:
            print(f"      v_b (diagn.) ricalc {float(det['v_b']):.9f}")
            print(f"      v_c  log [{b['vc'][0]}, {b['vc'][1]}]  ricalc "
                  f"{float(det['v_c']):.9f}")
        print("    ricostruzione xh,yh,zh,R2 dai P stampati "
              "vs 'FF inputs upper':")
        for key in ("xh", "yh", "zh", "R2"):
            if key in rec:
                print(f"      {key:3s} da P {float(rec[key]):.9f}   "
                      f"log {float(u[key]):.9f}   "
                      f"diff {float(rec[key] - u[key]):+.1e}")
        print("    pesi r (non ricostruibili dai soli P):")
        for key in ("r0", "r1", "r2", "r3", "r4"):
            print(f"      {key} = {float(u[key]):.9f}")
        # vincolo interno: rho[i][j] <= zhi[i]/plo[i]-1 per il toro i
        pairs = [("r0", 0), ("r1", 1), ("r2", 2), ("r3", 2), ("r4", 1)]
        viol = []
        for key, i in pairs:
            capr = t[i]["zhi"] / t[i]["plo"] - 1
            if u[key] > capr or u[key] > 1:
                viol.append((key, float(u[key]), float(capr)))
        print(f"      vincolo r_i <= zhi_i/plo_i-1: "
              f"{'ok' if not viol else viol}")

        if compat and n_ulp == 0:
            v = "riprodotto (9 cifre univoche)"
        elif compat:
            v = f"riprodotto (finestra {n_ulp} ulp)"
        else:
            v = "non riprodotto"
        print(f"    VERDETTO: {v}")
        verdicts.append((beta, v, d))

    print("\n" + "=" * 78)
    print("[3] verdetto sintetico")
    for beta, v, d in verdicts:
        extra = "" if d is None else f"  (scarto {float(d):+.2e})"
        print(f"    beta {float(beta):.2f}: {v}{extra}")

    print("\n[4] coerenza delle righe 'CFB tabella' nei log")
    for beta, tstr in TABLE_ROWS:
        if beta in tab_cfb:
            for ffx, m1, m2, m3 in tab_cfb[beta]:
                print(f"    {float(beta):.2f}: log tabella {ffx} margini "
                      f"{m1}, {m2}, {m3}")
        else:
            print(f"    {float(beta):.2f}: nessuna riga 'CFB tabella' in "
                  f"assemble-cfb.log (riga CFF4)")

    print("\n[5] selezione del ramo (tutti i blocchi per beta)")
    for beta in (Fr("1.85"), Fr("1.90")):
        print(f"    beta {float(beta):.2f}:")
        for b in allb:
            if b["beta"] == beta:
                ffx = b["ff"] if b["ff"] is not None else "fuori dominio"
                print(f"      {b['file']:20s} {b['label']:40s} FF = {ffx}")

    print("\n[6] budget su zh (altri tetti fissi) ricalcolato per bisezione")
    for beta, tstr in TABLE_ROWS:
        b = next(x for x in allb
                 if x["beta"] == beta and x["ff"] == num(tstr))
        u = b["upper"]
        rec = {}
        for name, thr in (("delta_s", Fr("0.0102565")),
                          ("0.031", Fr("0.031")), ("0.050", Fr("0.050"))):
            rec[name] = zh_budget(u, thr)
        print(f"    beta {float(beta):.2f}: ricalcolo zh <= "
              f"{[None if rec[k] is None else float(rec[k]) for k in ('delta_s','0.031','0.050')]}"
              f"   log {[None if b['zhtarget'] is None else float(x) for x in (b['zhtarget'] or [])]}")

    print("\n[7] controllo di contenimento degli intervalli (righe 'input containment')")
    pat = re.compile(r"^input containment (\S+) ([01]) \('([^']+)', '([^']+)'\) "
                     r"\('([^']+)', '([^']+)'\)$")
    bad = 0
    seen = 0
    for path in (CFF_CFB, CFF_CFF4):
        for line in path.read_text().splitlines():
            m = pat.match(line)
            if not m:
                continue
            seen += 1
            beta, mm, alo, ahi, blo, bhi = m.groups()
            ok = (num(alo) <= num(blo) <= num(bhi) <= num(ahi))
            if not ok:
                bad += 1
                print(f"    VIOLAZIONE {path.name} beta={beta} m={mm}: "
                      f"({alo},{ahi}) vs ({blo},{bhi})")
    print(f"    righe controllate: {seen}, violazioni: {bad}")

    print("\n[8] banda di Lipschitz a beta = 1.5")
    base = num("0.008816712")
    thr = Fr("0.0102565")
    for width in (Fr("0.0000009"), Fr("0.01")):
        add = 1536 * width
        print(f"    larghezza {float(width):.7f}: tetto+1536*w = "
              f"{float(base + add):.9f}   < 0.0102565 ? "
              f"{base + add < thr}   margine "
              f"{float(thr - base - add):.9f}")
    need = (thr - base) / Fr("0.01")
    print(f"    Lipschitz richiesto su [1.5,1.51]: < {float(need):.7f}")

    print("\n[9] sensibilita' a un +10% relativo sui pesi r (non ricostruibili)")
    names = ("xh", "yh", "zh", "r0", "r1", "r2", "r3", "r4", "R2")
    print(f"    {'beta':>5} " + " ".join(f"{k:>10}" for k in
                                       ("r0", "r1", "r2", "r3", "r4")))
    for beta, tstr in TABLE_ROWS:
        b = next(x for x in allb
                 if x["beta"] == beta and x["ff"] == num(tstr))
        u = b["upper"]
        base = ff(*[u[k] for k in names])
        row = []
        for key in ("r0", "r1", "r2", "r3", "r4"):
            v = dict(u)
            v[key] = u[key] * Fr(11, 10)
            try:
                row.append(float(ff(*[v[k] for k in names]) - base))
            except OutOfDomain:
                row.append(float("nan"))
        print(f"    {float(beta):5.2f} " + " ".join(f"{d:10.2e}"
                                                   for d in row))


if __name__ == "__main__":
    main()

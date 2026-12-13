#!/usr/bin/env python3
"""bh-foundation/constants.py -- controllo indipendente delle costanti usate nella riscrittura
(README, par. 3) della catena "criterio e(l) <= x0  ==>  legge dell'area" (via elementare, SA Prop. 18.7).

Aritmetica: intervalli a virgola fissa su interi Python (scala 10^-45), ogni operazione arrotondata
verso l'esterno; exp, log, sqrt racchiusi con serie a resto maggiorato / isqrt. Nessuna virgola mobile
nei controlli. Etichetta: certificato con ipotesi (correttezza degli interi di CPython e di questo file).
Uso: ../.venv/bin/python constants.py > constants.out
"""
from math import isqrt
S = 10**45

class I:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = lo; self.hi = lo if hi is None else hi
        assert self.lo <= self.hi
    @staticmethod
    def dec(s):  # decimale esatto da stringa
        s = s.strip(); neg = s.startswith("-"); s = s.lstrip("-")
        a, _, b = s.partition(".")
        assert len(b) <= 45
        v = int(a + b) * 10**(45 - len(b))
        return I(-v if neg else v)
    def __add__(a, b): b = _c(b); return I(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__
    def __sub__(a, b): b = _c(b); return I(a.lo - b.hi, a.hi - b.lo)
    def __rsub__(a, b): return _c(b) - a
    def __mul__(a, b):
        b = _c(b)
        ps = [a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi]
        return I(min(ps)//S, -((-max(ps))//S))
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = _c(b); assert b.lo > 0
        qs = [(a.lo*S, b.lo), (a.lo*S, b.hi), (a.hi*S, b.lo), (a.hi*S, b.hi)]
        return I(min(n//d for n, d in qs), max(-((-n)//d) for n, d in qs))
    def __rtruediv__(a, b): return _c(b) / a
    def __pow__(a, n):
        r = I(S)
        for _ in range(n): r = r * a
        return r
    def up(self, nd=12):  # stringa: maggiorante arrotondato per eccesso
        q = 10**(45-nd); v = -((-self.hi)//q); return _fmt(v, nd)
    def dn(self, nd=12):  # stringa: minorante arrotondato per difetto
        q = 10**(45-nd); v = self.lo//q; return _fmt(v, nd)
def _fmt(v, nd):
    s = "-" if v < 0 else ""; v = abs(v)
    return f"{s}{v//10**nd}.{v%10**nd:0{nd}d}"
def _c(x):
    if isinstance(x, I): return x
    if isinstance(x, int): return I(x*S)
    if isinstance(x, str): return I.dec(x)
    raise TypeError(x)
def sqrt(a):
    assert a.lo >= 0
    lo = isqrt(a.lo*S); hi = isqrt(a.hi*S)
    if hi*hi < a.hi*S: hi += 1
    return I(lo, hi)
def exp(a):
    # riduzione: exp(a) = exp(a/2^k)^(2^k) con |a/2^k| <= 1/2
    k = 0; b = a
    while max(abs(b.lo), abs(b.hi)) > S//2:
        b = b / 2; k += 1
    def e1(x):  # x intero scalato, |x| <= S/2 : racchiude exp(x)
        xi = I(x); term = I(S); s = I(S); n = 0
        while True:
            n += 1; term = term * xi / n; s = s + term
            if max(abs(term.lo), abs(term.hi)) < 10: break
        # resto: |R| <= 2*|termine successivo| per |x| <= 1/2
        t = term * xi / (n+1); m = 2*max(abs(t.lo), abs(t.hi)) + 2
        return I(s.lo - m, s.hi + m)
    lo = e1(b.lo); hi = e1(b.hi); r = I(lo.lo, hi.hi)
    for _ in range(k): r = r * r
    return r
def _atanh2(u):  # 2*atanh(u), u intero scalato, 0 <= u <= S/2
    ui = I(u); u2 = ui*ui; term = ui; s = ui; n = 1
    while True:
        term = term * u2; n += 2; s = s + term / n
        if term.hi < 10: break
    # resto <= term*u2/((n+2)(1-u2)) <= term (u2 <= 1/4)
    return I(2*s.lo, 2*(s.hi + term.hi + 2))
LOG2 = None
def log(a):
    global LOG2
    assert a.lo > 0
    # implementazione semplice: log(y) = k*log2 + log(m), m in [3/4, 3/2]
    def enc(xlo, xhi):
        k = 0; lo = I(xlo); hi = I(xhi); y = I(xlo, xhi)
        while y.hi > 3*S//2: y = y / 2; k += 1
        while y.lo < 3*S//4: y = y * 2; k -= 1
        ulo = (I(y.lo) - 1) / (I(y.lo) + 1); uhi = (I(y.hi) - 1) / (I(y.hi) + 1)
        def at(u):  # 2 atanh di un intervallo puntuale u (puo' essere negativo)
            if u.lo >= 0: return I(_atanh2(u.lo).lo, _atanh2(u.hi).hi)
            if u.hi <= 0: return I(-_atanh2(-u.lo).hi, -_atanh2(-u.hi).lo)
            return I(-_atanh2(-u.lo).hi, _atanh2(u.hi).hi)
        r = I(at(ulo).lo, at(uhi).hi)
        return r, k
    if LOG2 is None:
        LOG2 = I(0); t = _atanh2(S//3); LOG2 = t  # log 2 = 2 atanh(1/3); S//3 e' per difetto
        t2 = _atanh2(S//3 + 1); LOG2 = I(t.lo, t2.hi)
    r, k = enc(a.lo, a.hi)
    return r + LOG2 * k if k >= 0 else r - LOG2 * (-k)

def varpi(x): return x / (1 + sqrt(1 - x*x))
def omega(D):
    v = varpi(exp(D) - 1); return 2 * v * v
def Y1(x): return 2*x + omega(x)
def Y2(x): y = Y1(x); return 2*y + omega(y)
def Psi(x): return omega(Y2(x))
def Phi(x): return 4*omega(x) + 2*omega(Y1(x)) + omega(Y2(x))

fails = []
def check(name, val, bound, kind="<="):
    b = _c(bound)
    ok = (val.hi <= b.lo) if kind == "<=" else (val.lo >= b.hi)
    shown = val.up() if kind == "<=" else val.dn()
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {shown} {kind} {bound}")
    if not ok: fails.append(name)

print("# autocontrollo delle funzioni elementari")
check("exp(1) sup", exp(I.dec("1")), "2.718281828459045236")
check("exp(1) inf", exp(I.dec("1")), "2.718281828459045235", ">=")
check("log(2) sup", log(I.dec("2")), "0.693147180559945310")
check("log(2) inf", log(I.dec("2")), "0.693147180559945309", ">=")
check("log(10) sup", log(I.dec("10")), "2.302585092994045685")
check("log(10) inf", log(I.dec("10")), "2.302585092994045684", ">=")
check("sqrt(2) sup", sqrt(I.dec("2")), "1.414213562373095049")

x = I.dec("0.069"); x2 = x*x
print("# K1: raddoppio (Lemma D3 del README = SA Prop. 18.15(b),(c))")
check("Y2(0.069) < log 2", Y2(x), "0.69")
check("Psi(0.069)/0.069^2", Psi(x)/x2, "12.9")
check("Phi(0.069)/0.069^2", Phi(x)/x2, "19.89")
print("# K2: numeri termici")
q1 = varpi(exp(x) - 1)/x; q2 = varpi(exp(Y1(x)) - 1)/x
check("varpi(e^x-1)/x a 0.069", q1, "0.51832")
check("varpi(e^Y1-1)/x a 0.069", q2, "1.09990")
c1 = I.dec("0.51832")**2 / I.dec("12.9")**2; c2 = I.dec("1.09990")**2 / I.dec("12.9")**2
check("c1 = 0.51832^2/12.9^2", c1, "0.001615")
check("c2 = 1.0999^2/12.9^2", c2, "0.00732")
print("# K3: eccesso delta_c(n) <= c3 theta^(n/l)")
th = I.dec("0.8901")
s = I(0)
for i in range(0, 8):
    s = s + (th ** (2*(2**i - 1))) / (8**(i+1))
s = s + I(1*S) / (8**8 * 7) * 1   # coda i >= 8: sum 8^-(i+1) = 8^-8/7
c3 = I.dec("19.89") / I.dec("12.9")**2 * s
check("c3", c3, "0.01655")
print("# K4: base del tubo  l' eps_v(l') <= c4 theta^(l'/l)")
c4 = I.dec("0.001615") + 2*I.dec("0.00732")/(1 - I.dec("0.00732"))
check("c4", c4, "0.01643")
print("# K5: sup_m m theta^m, m = 2^(j+1), theta <= 0.8901")
best = I(0)
for m in (2, 4, 8, 16, 32, 64):
    v = m * th**m
    print(f"     m={m}: {v.up(8)}")
    if v.hi > best.hi: best = v
check("0.8901^8 < 1/2 (decrescenza per m >= 8)", th**8, "0.5")
check("max m theta^m", best, "3.153")
check("16*0.01655*3.153", 16*I.dec("0.01655")*I.dec("3.153"), "0.835")
print("# K6: chiusura dell'induzione u_j <= 0.0165 2^-j theta^(2 4^j)")
z1 = I.dec("0.066") + I.dec("0.001615")**8 / 2
check("z1", z1, "0.06601")
z2 = I.dec("0.06601")**4 * exp(I.dec("0.835"))
check("z2", z2, "0.0000438")
br = I.dec("0.001615")**2 + 2*I.dec("0.0000438")/(1 - 2*I.dec("0.0000438"))
check("parentesi", br, "0.0000904")
check("parentesi <= 0.0165 (chiusura)", br, "0.0165")
check("base: 0.01643 <= 0.0165", I.dec("0.01643"), "0.0165")
print("# K7: cubi")
check("(0.0165+0.001615)/2", (I.dec("0.0165") + I.dec("0.001615"))/2, "0.00906")
Lmin = log(1/th)
check("log(1/0.8901)", Lmin, "0.11642", ">=")
check("0.01655/(e*0.11642)", I.dec("0.01655")/(exp(I.dec("1"))*I.dec("0.11642")), "0.0523")
check("0.00906*e^0.0523", I.dec("0.00906")*exp(I.dec("0.0523")), "0.0096")

print("# Tabella: tensione elementare sigma_flat = log(1/(12.9 x0))/32, l = 4 (ingressi x0 da area-law-band-opus/README.md)")
rows = [("(0; 0.50]", "0.005695761148"), ("[0.50; 1.50]", "0.016781039253"),
        ("[1.50; 1.63]", "0.010128943967"), ("(1.63; 1.76]", "0.030952011481"), ("(1.76; 1.80]", "0.044888407760")]
for name, x0 in rows:
    theta = I.dec("12.9") * I.dec(x0)
    Lam = log(1/theta)
    print(f"     {name:14s} x0 <= {x0}  theta <= {theta.up(6)}  Lambda >= {Lam.dn(5)}  sigma_flat >= {(Lam/32).dn(4)}")
print("# Teorema S (lastra di spessore 8, l = 4): rho = c1 theta^2 exp(c3 theta^2), sigma_slab = log(1/rho)/64")
for name, x0 in rows:
    theta = I.dec("12.9") * I.dec(x0); t2 = theta*theta
    rho = I.dec("0.001615") * t2 * exp(I.dec("0.01655") * t2)
    check(f"rho < 1 su {name}", rho, "1")
    print(f"     {name:14s} rho <= {rho.up(9)}  sigma_slab >= {(log(1/rho)/64).dn(4)}")
print("FAILED:", ", ".join(fails) if fails else "none")

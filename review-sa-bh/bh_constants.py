#!/usr/bin/env python3
"""RBH -- independent recomputation of the constants of Theorem BH (Sussman-Alpoge, YMM2 Sec. 18 =
YM3_II.tex sec:conf) that enter (a) the gap on every section, (b) boxes of every shape / uniqueness,
(c) the area law; plus the band table for our seed Delta(4) = X(4).

Arithmetic: Python `decimal` at 60 digits; every elementary result is widened outward by a relative
1e-50 (decimal +,-,*,/,sqrt,exp,ln are correctly rounded to 60 digits, error <= 1e-59 relative), so
every printed enclosure is rigorous under the hypothesis that the `decimal` module is correctly
rounded as documented.  Label: certified with hypotheses (Python decimal).
Written from scratch for this review; it does not import or copy code from sa-3d/src.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction
import math, sys

getcontext().prec = 60
EPS = D("1e-50")


class I:
    """closed interval [lo, hi] of Decimals, outward widened after each operation"""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = D(lo) if not isinstance(lo, D) else lo
        hi = lo if hi is None else (D(hi) if not isinstance(hi, D) else hi)
        assert lo <= hi, (lo, hi)
        self.lo, self.hi = lo, hi

    @staticmethod
    def w(lo, hi):  # widen
        return I(lo - abs(lo) * EPS, hi + abs(hi) * EPS)

    def __add__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I.w(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I.w(s.lo - o.hi, s.hi - o.lo)

    def __rsub__(s, o):
        return I(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I.w(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o)
        assert o.lo > 0 or o.hi < 0
        p = [s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi]
        return I.w(min(p), max(p))

    def __rtruediv__(s, o):
        return I(o) / s

    def __pow__(s, n):  # integer power, s >= 0
        assert s.lo >= 0 and isinstance(n, int) and n >= 0
        r = I(1)
        for _ in range(n):
            r = r * s
        return r

    def exp(s):
        return I.w(s.lo.exp(), s.hi.exp())

    def log(s):
        assert s.lo > 0
        return I.w(s.lo.ln(), s.hi.ln())

    def sqrt(s):
        assert s.lo >= 0
        return I.w(s.lo.sqrt(), s.hi.sqrt())

    def __repr__(s):
        return f"[{s.lo:.12e}, {s.hi:.12e}]"


def rpow(x, a):  # x>0 interval, a interval/real exponent
    return (x.log() * a).exp()


# ---------------------------------------------------------------- functions of Sec. 18
def varpi(x):  # x/(1+sqrt(1-x^2)), increasing on [0,1]
    return x / (1 + (1 - x * x).sqrt())


def omega(Dv):  # 2 varpi(e^D - 1)^2
    v = varpi(Dv.exp() - 1)
    return 2 * v * v


def Y1(x): return 2 * x + omega(x)
def Y2(x): y = Y1(x); return 2 * y + omega(y)
def Psi(x): return omega(Y2(x))
def Phi(x): return 4 * omega(x) + 2 * omega(Y1(x)) + omega(Y2(x))


OUT = []
FAIL = []


def rep(name, enc, claim, sense):
    """sense '<=': check enc.hi <= claim ; '>=': enc.lo >= claim"""
    ok = (enc.hi <= D(str(claim))) if sense == "<=" else (enc.lo >= D(str(claim)))
    line = f"{'OK ' if ok else 'FAIL'} {name:58s} {enc}  {sense} {claim}"
    OUT.append(line)
    print(line)
    if not ok:
        FAIL.append(name)


def P(s=""):
    OUT.append(s)
    print(s)


x069, x05 = I("0.069"), I("0.05")

P("== Prop. 18.15(c) [prop:rec]: Psi/x^2, Phi/x^2 (non-decreasing in x, so the endpoint value bounds the interval)")
rep("Psi(0.069)/0.069^2", Psi(x069) / x069 ** 2, "12.9", "<=")
rep("Phi(0.069)/0.069^2", Phi(x069) / x069 ** 2, "19.89", "<=")
rep("Psi(0.05)/0.05^2", Psi(x05) / x05 ** 2, "11.03", "<=")
rep("Phi(0.05)/0.05^2", Phi(x05) / x05 ** 2, "17.71", "<=")
rep("Y2(0.0741) < log 2", Y2(I("0.0741")) - I(2).log(), "0", "<=")
rep("Psi(0.0740538) < 0.0740538", Psi(I("0.0740538")) - I("0.0740538"), "0", "<=")
rep("Psi(0.0740539) > 0.0740539", Psi(I("0.0740539")) - I("0.0740539"), "0", ">=")

P("\n== Prop. 18.15(d): thermal numbers at x = e(n/2) <= 0.069 (ratios increasing in x)")
x = x069
e1 = varpi(x.exp() - 1) / x
e2 = varpi(Y1(x).exp() - 1) / x
e3 = varpi(Y2(x).exp() - 1) / x
rep("r_{n/2}(n,n)/x <= varpi(e^x-1)/x", e1, "0.51832", "<=")
rep("r_{n/2}(2n,n)/x <= varpi(e^Y1-1)/x", e2, "1.09990", "<=")
rep("r_{n/2}(2n,2n)/x <= varpi(e^Y2-1)/x", e3, "2.53905", "<=")
rep("4*(sum)/12.9  [Thm BH(a) constant 1.29]", 4 * (e1 + e2 + e3) / I("12.9"), "1.29", "<=")
rep("r_n(n,n): (omega(x)/2)/x^2", omega(x) / 2 / x ** 2, "0.268652", "<=")
rep("  /12.9^2  -> 0.001615", omega(x) / 2 / x ** 2 / I("166.41"), "0.001615", "<=")
rep("r_n(2n,n): e2^2/12.9^2 -> 0.00732", e2 * e2 / I("166.41"), "0.00732", "<=")
rep("d1(n): omega(x)/x^2/166.41", omega(x) / x ** 2 / I("166.41"), "0.0032288", "<=")
rep("d2(n): omega(Y1)/x^2/166.41", omega(Y1(x)) / x ** 2 / I("166.41"), "0.0145396", "<=")
# delta_c(n) <= (19.89/166.41) theta^{n/l} sum_i 8^{-i-1} theta^{(2^i-1)n/l}, theta^{n/l} <= 0.8901^2
th2 = I("0.8901") ** 2
ser = I(0)
for i in range(0, 40):
    ser = ser + I(1) / I(8 ** (i + 1)) * (th2 ** (2 ** i - 1) if i < 12 else I(0))
ser = ser + I("1e-30")  # tail i>=12 bounded by 8^-13 * th2^(4095) << 1e-30
c_delta = I("19.89") / I("166.41") * ser
rep("delta_c(n)/theta^{n/l} (sum over doublings)", c_delta, "0.01655", "<=")
P("OK  8*0.01655 = 0.1324 exactly (decimal identity)" if D(8) * D("0.01655") == D("0.1324") else "FAIL 0.1324")

P("\n== Thm BI(a),(b) [thm:crit]")
P("OK  theta = 12.9/20 = 0.645 exactly" if D("12.9") / D(20) == D("0.645") else "FAIL 0.645")
rep("17.71/166.41", I("17.71") / I("166.41"), "0.10643", "<=")
rep("theta^4/12.9 at theta=0.8901 (<= 1/20)", I("0.8901") ** 4 / I("12.9"), "0.04866", "<=")

P("\n== Prop. 18.17(b) [prop:slab]: start and recursion of the slab defect (gap on every section)")
xs = I("0.1049")
rep("0.1324*0.8901^2", I("0.1324") * th2, "0.1049", "<=")
rep("omega(Y1(x))/x^2 on (0,0.1049]", omega(Y1(xs)) / xs ** 2, "2.72", "<=")
rep("omega(x)/x^2 on (0,0.1049]", omega(xs) / xs ** 2, "0.5593", "<=")
rep("Y1(0.1049) < log 2", Y1(xs) - I(2).log(), "0", "<=")
rep("2.72*0.1324", I("2.72") * I("0.1324"), "0.3602", "<=")
rep("(2*0.5593+2.72)/2.72^2", (2 * I("0.5593") + I("2.72")) / I("2.72") ** 2, "0.518842", "<=")
chi_max = I("0.3602") * th2  # chi' <= 0.3602*theta^2
s = I(0)
for j in range(0, 30):
    # i >= 1 so 2^i >= 2: chi'^{2^{i+j}-2^i} <= chi^{2*(2^j-1)}
    s = s + I(1) / I(4 ** (j + 1)) * (chi_max ** (2 * (2 ** j - 1)) if j < 10 else I(0))
s = s + I("1e-30")
rep("delta^(N)(t_i,t_i)/chi'^{2^i}, i>=1", I("0.518842") * s, "0.13236", "<=")
rep("i=0: 0.0331/0.3602", I("0.0331") / I("0.3602"), "0.0919", "<=")
u = chi_max
rep("r_{t_i}(b,N) <= (e^{0.266 u}-1)/u at u=chi'_max", ((I("0.266") * u).exp() - 1) / u, "0.28", "<=")
rep("log(1/0.3602) [gap: Lambda/l + 1.021/n0]", (1 / I("0.3602")).log(), "1.021", ">=")

P("\n== Prop. 18.22 + Lemma 18.21 [prop:shape, lem:hinge]: boxes of every shape")
xh = I("0.1446")
Rx = (1 + xh) ** 8 - 1 - 8 * xh
rep("x^2=(0.11)/(4.74*1.11) -> x <= 0.1446", (I("0.11") / (I("4.74") * I("1.11"))).sqrt(), "0.1446", "<=")
rep("R(x)/(8x^2) at 0.1446 (increasing)", Rx / (8 * xh * xh), "4.718", "<=")
rep("2 sqrt(4.74) + sqrt(0.11/1.11)", 2 * I("4.74").sqrt() + (I("0.11") / I("1.11")).sqrt(), "4.67", "<=")
dlt = I("0.08348")
Q = (I("1.25") * dlt).exp()
rep("Q=e^{1.25*0.08348} <= 1.11", Q, "1.11", "<=")
rep("4.84 sqrt(Q(Q-1)/delta) at 0.08348 (increasing)", I("4.84") * (Q * (Q - 1) / dlt).sqrt(), "5.86", "<=")
rep("(e^{5d/4}+1)/sqrt(d) at 0.08348 (decreasing)", (Q + 1) / dlt.sqrt(), "7.31", "<=")
rep("7.31*sqrt(0.1324)", I("7.31") * I("0.1324").sqrt(), "2.71", "<=")

P("\n== Lemma 18.23 [lem:exc]: u^p-1-p(u-1) >= 0.045 min{(u-1)^2,|u-1|^p}, p=8/7")
p = I(8) / I(7)
c_taylor = p * (p - 1) / 2 * rpow(I(2), p - 2)  # min of xi^{p-2}/... on [0,2]
rep("|u-1|<=1: p(p-1)/2 * 2^{p-2}", c_taylor, "0.045", ">=")
# u = 1+v, v in [1,10]: interval branch-and-bound on g(v)/v^p
worst = None
N = 4000
for k in range(N):
    a = D(1) + D(9) * D(k) / D(N)
    b = D(1) + D(9) * D(k + 1) / D(N)
    va = I(a, b)
    # g increasing in v (g' = p((1+v)^{p-1}-1) > 0); lower bound g(a)/b^p
    ga = rpow(I(1 + a), p) - 1 - p * I(a)
    lb = ga.lo / rpow(I(b), p).hi
    worst = lb if worst is None or lb < worst else worst
rep("v in [1,10]: min g(v)/v^p  (grid lower bound)", I(worst), "0.045", ">=")
rep("v >= 10: 0.955*10^{1/7} - 1/10 - 8/7 >= 0", I("0.955") * rpow(I(10), I(1) / I(7)) - I("0.1") - p, "0", ">=")
rep("1/0.045", I(1) / I("0.045"), "22.3", "<=")

P("\n== Prop. 18.16(a) and Prop. 18.7 [prop:tub(a), prop:flat]: elementary area law")
t = I(1)  # -log(1-2*0.00732 t)/t increasing in t: evaluate at t=1
v_tub_a = I("0.001615") + (-(1 - 2 * I("0.00732") * t).log())
rep("tub(a): 0.001615 + (-log(1-0.01464))", v_tub_a, "0.01643", "<=")
rep("max over m=2^k of m*0.8901^m (m=8)", I(8) * I("0.8901") ** 8, "3.153", "<=")
for m in [2, 4, 16, 32]:
    rep(f"   m={m}", I(m) * I("0.8901") ** m, "3.153", "<=")
rep("16*0.01655*3.153", 16 * I("0.01655") * I("3.153"), "0.835", "<=")
z1 = I("0.066") + I("0.5") * I("0.001615") ** 8
rep("zbar1/theta^{2 4^j}", z1, "0.06601", "<=")
z2 = I("0.06601") ** 4 * I("0.835").exp()
rep("zbar2/theta^{2 4^{j+1}}", z2, "4.38e-5", "<=")
u_next = 2 * (I("0.001615") ** 2 + 2 * I("4.38e-5") / (1 - 2 * I("4.38e-5")))  # times 2^{-j-1}/2^{-j-1}...
# u_{j+1} <= (2/Nhat){...}, Nhat=2^{j+2}: (2/2^{j+2}) = 2^{-j-1}
u_next = I("0.001615") ** 2 + 2 * I("4.38e-5") / (1 - 2 * I("4.38e-5"))
rep("u_{j+1} * 2^{j+1}/theta^{2 4^{j+1}}", u_next, "9.04e-5", "<=")
rep("induction closes: 9.04e-5 <= 0.0165", I("9.04e-5"), "0.0165", "<=")
rep("u_0: 0.01643 <= 0.0165", I("0.01643"), "0.0165", "<=")
rep("cubes: (0.0165 M + 0.001615)/2 <= 0.00906 M (M>=1)", (I("0.0165") + I("0.001615")) / 2, "0.00906", "<=")
Lam_min = (1 / I("0.8901")).log()
rep("Lambda_min = log(1/0.8901)", Lam_min, "0.11642", ">=")
rep("0.01655 * y theta^y <= 0.01655/(e Lambda)", I("0.01655") / (I(1).exp() * I("0.11642")), "0.0523", "<=")
rep("0.00906*e^{0.0523}", I("0.00906") * I("0.0523").exp(), "0.0096", "<=")
rep("log(1/0.8901)/2 [flat tension * l^2]", Lam_min / 2, "0.0582", ">=")

P("\n== Thm BH proof Step 5 constant (strong tension)")
st5 = 4 * I("0.01655") / I(1).exp() * (1 / (2 * I("0.11642")) + I("1.67") / (4 * I("0.11642") ** 2))
rep("4*0.01655/e*(1/2L + 1.67/4L^2) at Lambda=0.11642", st5, "0.855", "<=")
rep("sigma^+ l^2 = (log(1/0.8901)+0.835)/2", (Lam_min + I("0.835")) / 2, "0.4757", ">=")

P("\n== Prop. 18.16(c) [prop:tub(c)]: numerical recursion E_0..E_6 at 2Lambda = 0.23284")
rep("2 log(1/0.8901) >= 0.23284", 2 * Lam_min, "0.23284", ">=")
rep("E_0: log(1/0.01643)+0.23284", (1 / I("0.01643")).log() + I("0.23284"), "4.3414", ">=")
Es = [I("4.3414"), I("11.3558"), I("35.5848"), I("128.3243"), I("495.6445"), I("1962.8155"), I("7829.1628")]
C1615, C1655 = I("0.001615"), I("0.01655")


def neglogH(j, E):
    Nh = 4 * 3 ** j
    tt = (-(I(2 ** j) * I("0.23284"))).exp()  # ring t_j
    ln_y = I(Nh).log() - E
    y = ln_y.exp()
    a1 = (I(2 * Nh) * (C1615 * tt).log()).exp()  # (0.001615 t)^{2Nh}
    zb1 = y + I("0.5") * a1
    c = I(8 * Nh) * C1655 * tt
    zb2 = (I(4) * zb1.log() + c).exp()
    assert zb2.hi < D("0.5")
    A = ((I(Nh) / 2) * (C1615 * tt * tt).log()).exp()
    H = I(2) / I(Nh) * (A + 2 * zb2 / (1 - 2 * zb2))
    return -(H.log()), zb2


for j in range(6):
    nl, zb2 = neglogH(j, Es[j])
    rep(f"-log H_{j}(E_{j}) - E_{j+1}  (claimed > margin)", nl - Es[j + 1], "0", ">=")
    P(f"      margin lower bound {(nl - Es[j + 1]).lo:.3e}; zbar2 <= {zb2.hi:.3e}")
# losses for j >= 6 bounded by 3 log Nhat_j + log 4.01
j = 6
Nh = 4 * 3 ** j
tt = (-(I(2 ** j) * I("0.23284"))).exp()
loss_c = I(8 * Nh) * C1655 * tt
rep("j=6: 8 Nhat 0.01655 t (decreasing for j>=6)", loss_c, "0.0024", "<=")
rep("log 4.01 - log 4", I("4.01").log() - I(4).log(), "0.0024", ">=")
# tail: 4^{-j}E_j >= 4^{-6}E_6 - sum_{i>=6} 4^{-i-1}(3 log4 + 3 i log3 + log 4.01)
x4 = Fraction(1, 4)
S0 = sum(x4 ** (i + 1) for i in range(6, 400))
S1 = sum(i * x4 ** (i + 1) for i in range(6, 400))
S0 = I(D(S0.numerator) / D(S0.denominator)) + I("1e-200")
S1 = I(D(S1.numerator) / D(S1.denominator)) + I("1e-200")
tail = S0 * (3 * I(4).log() + I("4.01").log()) + S1 * 3 * I(3).log()
lim = Es[6] / I(4096) - tail
rep("4^{-j}E_j lower bound for j>=6", lim, "1.909266", ">=")
for j in range(7):
    rep(f"4^-{j} E_{j} >= 0.23284 + 1.67", Es[j] / I(4 ** j), "1.90284", ">=")

P("\n== Prop. 18.3(a) and Thm BH(i) small checks")
rep("2 log 1.0351 <= 0.069", 2 * I("1.0351").log(), "0.069", "<=")
rep("varpi(e^0.069-1) <= 0.0357638", varpi(x069.exp() - 1), "0.0357638", "<=")

# ---------------------------------------------------------------- band table
P("\n== Band table: our cells Delta(4) <= eps0 (paper-2026 App. B, cert.) inserted as x0 = eps0")
cells = [("1.50,1.51", "0.008153308532"), ("1.51,1.52", "0.004565590190"), ("1.52,1.53", "0.004974731037"),
         ("1.53,1.54", "0.005427418756"), ("1.54,1.55", "0.005928801107"), ("1.55,1.56", "0.006484706832"),
         ("1.56,1.57", "0.007101749093"), ("1.57,1.58", "0.007787450923"), ("1.58,1.59", "0.009251456555"),
         ("1.59,1.60", "0.010128943967"), ("1.60,1.61", "0.007738146485"), ("1.61,1.62", "0.008607996920"),
         ("1.62,1.63", "0.009516546095"), ("1.63,1.64", "0.010585537484"), ("1.64,1.65", "0.011013531350"),
         ("1.65,1.66", "0.012706625372"), ("1.66,1.67", "0.014223727041"), ("1.67,1.68", "0.015899654153"),
         ("1.68,1.69", "0.017633557141"), ("1.69,1.70", "0.018273247358"), ("1.70,1.71", "0.021241093934"),
         ("1.71,1.72", "0.023939373368"), ("1.72,1.73", "0.026881370662"), ("1.73,1.74", "0.029857151369"),
         ("1.74,1.75", "0.030952011481"), ("1.75,1.76", "0.030243925232"), ("1.76,1.77", "0.034083720992"),
         ("1.77,1.775", "0.035781768195"), ("1.775,1.78", "0.037857287838"), ("1.78,1.785", "0.040026703479"),
         ("1.785,1.79", "0.042366518025"), ("1.79,1.795", "0.044888407760"), ("1.795,1.80", "0.044549004264")]
l0 = 4
P(f"{'cell':12s} {'eps0':>14s} {'theta<=':>9s} {'Lambda>=':>9s} {'gap>=L/4':>9s} "
  f"{'sig_flat>=':>10s} {'sig+>=':>8s} {'r-box':>8s}")
rows = []
for name, e in cells:
    e0 = I(e)
    th = I("12.9") * e0
    Lam = (1 / th).log()
    gap = Lam / l0
    sflat = Lam / (2 * l0 * l0)
    splus = (Lam + I("0.835")) / (2 * l0 * l0)
    rows.append((name, e, th.hi, Lam.lo, gap.lo, sflat.lo, splus.lo))
    fl = lambda v, k=4: math.floor(float(v) * 10 ** k) / 10 ** k
    ce = lambda v, k=4: math.ceil(float(v) * 10 ** k) / 10 ** k
    P(f"[{name:10s}] {e:>14s} {ce(th.hi):9.4f} {fl(Lam.lo):9.4f} {fl(gap.lo):9.4f} {fl(sflat.lo, 5):10.5f} "
      f"{fl(splus.lo, 5):8.5f} {ce(th.hi):8.4f}")
bands = {"I1=[1.50,1.63]": "0.010128943967", "I2=(1.63,1.76]": "0.030952011481", "I3=(1.76,1.80]": "0.044888407760",
         "beta=1.50 point": "0.001531471807"}
P("\nband minima (worst cell bound of each band):")
for bn, e in bands.items():
    th = I("12.9") * I(e)
    Lam = (1 / th).log()
    P(f"  {bn:16s} eps0={e}  theta<={th.hi:.6f}  Lambda>={Lam.lo:.6f}  gap>=Lambda/4={(Lam / 4).lo:.6f}  "
      f"(+1.021/n0)  sigma_flat>={(Lam / 32).lo:.6f}  sigma+>={((Lam + I('0.835')) / 32).lo:.6f}")

P("\nFAILED: " + (", ".join(FAIL) if FAIL else "none"))
with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/null", "w") as f:
    f.write("\n".join(OUT) + "\n")

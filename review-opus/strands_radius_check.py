"""Sample check of the declared error radii of su2-tail/rigorous/strands.py.

For a set of strand multisets on the 3x3 slice, every closed tensor network that the engine
contracts (captured inside Engine.evaluate) is re-evaluated independently with 50-digit
Decimal arithmetic: Clebsch-Gordan coefficients as Decimal square roots of the engine's
exact rationals (the rationals themselves are cross-checked against an independent Racah
formula written here), and a plain object-array contraction.  For each network we check

        |mid_binary64 - value_50digits| <= rad_declared

and report the ratio (actual error / declared radius).  We also check orthonormality of the
invariant bases (invariants()) in 50-digit arithmetic for all spin tuples met.
No project file is modified; the engine is imported read-only.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
from math import factorial, prod
from pathlib import Path
import itertools
import types

import numpy as np

getcontext().prec = 50
ROOT = Path(__file__).resolve().parents[1]
SRC = (ROOT / "su2-tail/rigorous/strands.py").read_text()


def load(name, source):
    mod = types.ModuleType(name)
    exec(compile(source, name, "exec"), mod.__dict__)
    return mod


F = load("strands_float", SRC)

# ---------------------------------------------------------------- independent Racah formula
def cg_racah(j1, m1, j2, m2, J, M):
    """<j1 m1 j2 m2|J M>^2 with sign, ordinary (half-integer as Fraction) arguments."""
    if m1 + m2 != M:
        return 0, Fraction(0)
    f = lambda x: factorial(int(x))
    for v in (j1 + m1, j2 + m2, J + M, j1 + j2 - J, J - j1 + j2, j1 - j2 + J):
        if v < 0 or Fraction(v).denominator != 1:
            return 0, Fraction(0)
    pref = Fraction((2 * J + 1) * f(J + j1 - j2) * f(J - j1 + j2) * f(j1 + j2 - J), f(j1 + j2 + J + 1))
    pref *= f(J + M) * f(J - M) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2)
    s = Fraction(0)
    for k in range(0, int(j1 + j2 - J) + 1):
        den = [k, j1 + j2 - J - k, j1 - m1 - k, j2 + m2 - k, J - j2 + m1 + k, J - j1 - m2 + k]
        if min(den) < 0:
            continue
        s += Fraction((-1)**k, prod(f(d) for d in den))
    if s == 0:
        return 0, Fraction(0)
    return (1 if s > 0 else -1), pref * s * s


def check_cg(maxa=8):
    n = 0
    for a1, a2, A in itertools.product(range(maxa + 1), repeat=3):
        for m1 in range(-a1, a1 + 1, 2):
            for m2 in range(-a2, a2 + 1, 2):
                M = m1 + m2
                if abs(M) > A:
                    continue
                e = F.cg_exact(a1, m1, a2, m2, A, M)
                r = cg_racah(Fraction(a1, 2), Fraction(m1, 2), Fraction(a2, 2), Fraction(m2, 2),
                             Fraction(A, 2), Fraction(M, 2))
                assert e == r, (a1, m1, a2, m2, A, M, e, r)
                n += 1
    # unitarity: sum_{m1,m2} <..|J M><..|J' M'> = delta
    for a1, a2 in itertools.product(range(maxa + 1), repeat=2):
        for A in range(abs(a1 - a2), a1 + a2 + 1, 2):
            for M in range(-A, A + 1, 2):
                tot = sum(F.cg_exact(a1, m1, a2, M - m1, A, M)[1]
                          for m1 in range(-a1, a1 + 1, 2) if abs(M - m1) <= a2)
                assert tot == 1, (a1, a2, A, M, tot)
    return n


# ---------------------------------------------------------------- 50-digit twin
H = load("strands_hp", SRC.replace("out = np.zeros(dims+[max(len(basis), 1)])",
                                   "out = np.zeros(dims+[max(len(basis), 1)], dtype=object)")
         .replace("    return s*sqrt(q) if s else 0.0",
                  "    return s*(Decimal(q.numerator)/Decimal(q.denominator)).sqrt() if s else 0")
         .replace("{(m,): 1.0}", "{(m,): 1}").replace("for m in ms(spins[0])}", "for m in ms(spins[0])}")
         .replace("import numpy as np", "import numpy as np\nfrom decimal import Decimal"))
assert H is not None


def conj_obj(a):
    C, Ci = F.conj_matrix(a)
    return C.astype(int).astype(object), Ci.astype(int).astype(object)


def contract_hp(tensors):
    ts = [(np.asarray(t, dtype=object), list(l)) for t, _, l in tensors]

    def selftrace(t, l):
        while True:
            dup = [x for x in set(l) if l.count(x) == 2]
            if not dup:
                return t, l
            x = dup[0]
            i, j = [k for k, y in enumerate(l) if y == x]
            t = np.trace(t, axis1=i, axis2=j)
            l = [y for k, y in enumerate(l) if k not in (i, j)]
    ts = [selftrace(*x) for x in ts]
    while len(ts) > 1:
        best = None
        for i in range(len(ts)):
            for j in range(i + 1, len(ts)):
                common = set(ts[i][1]) & set(ts[j][1])
                if common:
                    cdim = prod(ts[i][0].shape[ts[i][1].index(c)] for c in common)
                    size = ts[i][0].size * ts[j][0].size // max(1, cdim * cdim)
                    if best is None or size < best[0]:
                        best = (size, i, j, list(common))
        if best is None:
            (a, la), (b, lb) = ts[0], ts[1]
            ts = [(np.multiply.outer(a, b), la + lb)] + ts[2:]
            continue
        _, i, j, common = best
        (a, la), (b, lb) = ts[i], ts[j]
        ia = [la.index(c) for c in common]
        ib = [lb.index(c) for c in common]
        t = np.tensordot(a, b, axes=(ia, ib))
        l = [x for k, x in enumerate(la) if k not in ia] + [x for k, x in enumerate(lb) if k not in ib]
        t, l = selftrace(t, l)
        ts = [x for k, x in enumerate(ts) if k not in (i, j)] + [(t, l)]
    t, l = ts[0]
    assert not l
    return (t if not isinstance(t, np.ndarray) else t.item()), 0


H.contract = contract_hp
H.inv_rad = lambda inv, k: np.zeros(inv.shape, dtype=object)
H.conj_matrix = conj_obj

captured = []
_orig_nv = F.network_value


def capturing_nv(passages, strands):
    val, rad = _orig_nv(passages, strands)
    captured.append((dict(passages), list(strands), val, rad))
    return val, rad


F.network_value = capturing_nv


def check_invariants(spin_tuples):
    worst = Decimal(0)
    for sp in spin_tuples:
        inv = H.invariants(tuple(sp))
        K = inv.shape[-1]
        if K == 0:
            continue
        flat = inv.reshape(-1, K)
        G = flat.T.dot(flat)
        for a in range(K):
            for b in range(K):
                dev = abs(G[a, b] - (1 if a == b else 0))
                worst = max(worst, dev)
        # invariance check under a random SU(2) element would need Wigner D; we check
        # instead the total-M selection rule: nonzero entries only where sum m = 0
        idx = np.argwhere(np.vectorize(lambda x: x != 0)(inv))
        for row in idx:
            ms = [a - 2 * i for a, i in zip(sp, row[:-1])]
            assert sum(ms) == 0
    return worst


def main():
    n_cg = check_cg(8)
    print("Clebsch-Gordan: engine exact rationals == independent Racah formula on", n_cg,
          "entries (doubled spins <= 8); unitarity rows exact")
    beta = 1.5
    from math import exp
    # float Bessel ratios r_n = I_{n+1}/I_1 (only steer the engine; values irrelevant to radii check)
    def I(n, x):
        return sum((x / 2)**(2 * k + n) / (factorial(k) * factorial(k + n)) for k in range(40))
    N = 3
    r = [I(n + 1, beta) / I(1, beta) for n in range(N + 1)]
    eng = F.Engine(r)
    face = F.face_cycle
    wind = F.cycle_from_mask(sum(1 << (2 * v) for v in (0, 1, 2)))   # horizontal winding at y=0
    samples = [
        [(1, face(0)), (1, face(0))],
        [(1, face(0)), (1, face(1))],
        [(2, face(0)), (1, face(4)), (1, face(1))],
        [(1, wind), (1, face(0))],
        [(1, wind), (1, wind)],
        [(3, face(0)), (2, face(0)), (1, face(1))],
        [(2, face(4)), (2, face(4)), (1, face(3)), (1, face(5))],
        [(1, face(0)), (1, face(1)), (1, face(3)), (1, face(4))],
    ]
    for s in samples:
        eng.evaluate(tuple(s))
    print("captured networks:", len(captured))
    worst_ratio, worst_abs, n_zero_rad = 0.0, 0.0, 0
    n_done = n_mem = 0
    spins_seen = set()
    import resource
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))

    def size(item):
        passages, strands = item[0], item[1]
        return max((prod(strands[si][0] + 1 for si, _ in pl) for pl in passages.values()), default=1)
    skipped = sum(1 for c in captured if size(c) > 4096)
    todo = [c for c in captured if size(c) <= 4096]
    print("networks checked: %d (skipped %d with a link tensor > 4096 entries)" % (len(todo), skipped), flush=True)
    for passages, strands, val, rad in todo:
        for e, plist in passages.items():
            spins_seen.add(tuple(strands[si][0] for si, i in plist))
        try:
            hp, _ = H.network_value(passages, strands)
        except MemoryError:
            n_mem += 1
            continue
        n_done += 1
        err = abs(Decimal(val) - Decimal(hp))
        assert err <= Decimal(rad), ("RADIUS VIOLATED", val, hp, rad)
        if rad > 0:
            worst_ratio = max(worst_ratio, float(err / Decimal(rad)))
        else:
            n_zero_rad += 1
        worst_abs = max(worst_abs, float(err))
    print("%d networks evaluated in 50 digits (%d skipped: memory cap 3 GB): all satisfy |mid - exact| <= declared radius" % (n_done, n_mem))
    print("max actual/declared ratio = %.3e ; max abs error = %.3e ; zero-radius networks = %d"
          % (worst_ratio, worst_abs, n_zero_rad))
    w = check_invariants(sorted(spins_seen))
    print("invariant bases met (%d spin tuples): max |Gram - I| in 50 digits = %.3e"
          % (len(spins_seen), float(w)))


if __name__ == "__main__":
    main()

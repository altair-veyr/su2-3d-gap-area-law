"""Referee completo dell'interpolazione delle 23 celle di band-grid-2 [1.60, 1.80].

Ricostruisce in razionali esatti, dagli ingressi d'archivio:
  * i 24 punti (tracce P, twist Z, cariche, O, misto) e li confronta con points-final.log;
  * gli ingressi FF (x, y, z, r0..r4, R2) di ogni sottointervallo delle 23 celle
    e li confronta con cells-final.log;
  * il tetto FF di ogni cella con review-opus/ff_map_check.py e lo confronta
    con il valore registrato; verifica soglie e margini.

Solo Python standard, 1 thread, nessuna installazione.
Uso:  ../.venv/bin/python -B rebuild_all.py [--json out.json]
"""
import json
import runpy
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "band-grid-2"


# ---------------------------------------------------------------- arrotondamenti
def floor_q(x, places=32):
    return Q(x.numerator * 10**places // x.denominator, 10**places)


def ceil_q(x, places=32):
    return -floor_q(-x, places)


def fmt(x, places=12, lower=False):
    r = floor_q(x, places) if lower else ceil_q(x, places)
    n = r.numerator * 10**places // r.denominator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // 10**places}.{n % 10**places:0{places}d}"


# ------------------------------------------------------- log ed exp con code
def atanh_unit(u):
    """log((1+u)/(1-u)) per |u|<=1/3: serie + coda positiva."""
    n = 25
    value = 2 * sum(u**(2 * k + 1) / (2 * k + 1) for k in range(n))
    rest = 2 * abs(u)**(2 * n + 1) / ((2 * n + 1) * (1 - u * u))
    return value, rest


_v, _r = atanh_unit(Q(1, 3))
LOG2_LO, LOG2_HI = floor_q(_v), ceil_q(_v + _r)


@cache
def log_bounds(x):
    """Maggiorante/minorante razionale di log(x) per x>0."""
    assert x > 0
    k = 0
    y = x
    while y >= 2:
        y /= 2
        k += 1
    while y < 1:
        y *= 2
        k -= 1
    u = (y - 1) / (y + 1)          # |u| <= 1/3
    v, r = atanh_unit(u)
    if k >= 0:
        lo_term, hi_term = k * LOG2_LO, k * LOG2_HI
    else:
        lo_term, hi_term = k * LOG2_HI, k * LOG2_LO
    return floor_q(v) + lo_term, ceil_q(v + r) + hi_term


@cache
def exp_bounds(x):
    """Maggiorante/minorante razionale di exp(x)."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return floor_q(1 / hi), ceil_q(1 / lo)
    k = 1
    while x / k > Q(1, 8):
        k *= 2
    lo = hi = Q(1)
    for arg, upper in ((floor_q(x / k), False), (ceil_q(x / k), True)):
        term = value = Q(1)
        for j in range(1, 24):
            term *= arg / j
            value += term
        if upper:
            ratio = arg / 24
            hi = ceil_q(value + term * ratio / (1 - ratio))
        else:
            lo = floor_q(value)
    steps = k
    while steps > 1:
        lo, hi = floor_q(lo * lo), ceil_q(hi * hi)
        steps //= 2
    return lo, hi


@cache
def log_c0(beta):
    """log c0(beta), c0 = sum (beta^2/4)^k / (k! (k+1)!)."""
    t = beta * beta / 4
    term = value = Q(1)
    for k in range(1, 26):
        term *= t / (k * (k + 1))
        value += term
    ratio = t / (26 * 27)
    return log_bounds(value)[0], log_bounds(value + term * ratio / (1 - ratio))[1]


# ------------------------------------------------------------------ dati
V = (8, 16, 32, 64)
AXES = ((0, 0), (1, 1), (2, 2), (2, 0), (1, 0))   # (toro, asse) per r0..r4


def read_jsonl(name):
    out = {}
    for line in (DATA / name).read_text().splitlines():
        row = json.loads(line)
        out[Q(row["beta"])] = row
    return out


def unpack(row):
    p = [tuple(map(Q, t["P"])) for t in row["traces"]]
    z = [[tuple(map(Q, b)) for b in t["Z"]] for t in row["traces"]]
    return p, z


def raw_logs(records):
    """Serie di log grezzi (con +3V log c0) per osservabile e beta."""
    out = defaultdict(dict)
    for beta, row in records.items():
        p, z = unpack(row)
        for i, vol in enumerate(V):
            sh = (3 * vol * log_c0(beta)[0], 3 * vol * log_c0(beta)[1])
            out["p", i][beta] = (log_bounds(p[i][0])[0] + sh[0],
                                 log_bounds(p[i][1])[1] + sh[1])
            for mask in range(8):
                out["z", i, mask][beta] = (log_bounds(z[i][mask][0])[0] + sh[0],
                                           log_bounds(z[i][mask][1])[1] + sh[1])
        for j, (torus, _axis) in enumerate(AXES):
            up = Q(row["r_upper"][j]) * p[torus][1]
            sh = (3 * V[torus] * log_c0(beta)[0], 3 * V[torus] * log_c0(beta)[1])
            out["q", j][beta] = (log_bounds(up)[0] + sh[0], log_bounds(up)[1] + sh[1])
        odd = Q(row["odd_422_upper"])
        sh = (3 * V[1] * log_c0(beta)[0], 3 * V[1] * log_c0(beta)[1])
        out["odd",][beta] = (log_bounds(odd)[0] + sh[0], log_bounds(odd)[1] + sh[1])
    return out


def chord(samples, a, b):
    la, lb = samples[a][1], samples[b][1]
    return lambda x: ((b - x) * la + (x - a) * lb) / (b - a)


def charged_chord(samples, a, b, volume):
    """Corda in beta di log Q + V beta (log-convessita' in log beta)."""
    base = chord(samples, a, b)
    la, lb = samples[a][1], samples[b][1]
    slope = max(Q(0), lb - la + volume * (b - a))
    rem = (b - a)**2 / (8 * a * a * log_bounds(b / a)[0])
    pad = slope * rem
    return lambda x: base(x) + pad


def support(samples, anchor, value, forward, volume):
    if forward:
        slope = max([-3 * volume] + [(value - hi) / (anchor - x)
                                     for x, (_, hi) in samples.items() if x < anchor])
    else:
        slope = min([3 * volume] + [(hi - value) / (x - anchor)
                                    for x, (_, hi) in samples.items() if x > anchor])
    return lambda x: value + (x - anchor) * slope


def secants(samples, a, b, volume):
    return [support(samples, a, samples[a][0], True, volume),
            support(samples, b, samples[b][0], False, volume)]


# ------------------------------------------------------------ Lemma M
def maxmin(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    assert lo <= hi
    return lo, hi


def lemma(beta):
    path = ROOT / "lemma-M/out" / f"cert2_{int(200 * beta)}_200.json"
    assert (200 * beta).denominator == 1
    row = json.loads(path.read_text())
    assert Q(row["beta"]) == beta
    eta = Q(row["eta_hi"])
    assert 0 <= eta < 1
    sec = {}
    for m in range(2):
        for e in range(4):
            v = row["sectors"][f"{e},{m}"]
            sec[e, m] = (Q(v["lo"]) * (1 - eta)**16, Q(v["hi"]) * (1 + eta)**16)
        sec[0, m] = maxmin(sec[0, m], tuple(map(Q, row[f"Y4_{m}"])))
    twists = []
    for mask in range(8):
        t, a1, a2 = (mask >> bit & 1 for bit in range(3))
        pos, neg = [], []
        for e in range(4):
            (neg if (a1 * (e // 2) + a2 * (e % 2)) % 2 else pos).append(sec[e, t])
        b = tuple(sum(p[s] for p in pos) - sum(n[1 - s] for n in neg) for s in range(2))
        if mask < 2:
            b = maxmin(b, tuple(map(Q, row["F" if mask == 0 else "G"])))
        twists.append(b)
    p = tuple((sec[0, 0][s] + sec[0, 1][s]) / 2 for s in range(2))
    q1 = (sec[2, 0][1] + sec[2, 1][1]) / 2
    q2 = (sec[1, 0][1] + sec[1, 1][1]) / 2
    q4 = (sec[0, 0][1] - sec[0, 1][0]) / 2
    return p, twists, q1, 2 * q2 * q2, q4


def read_support():
    rays = {}
    for line in (DATA / "ray-support.log").read_text().splitlines():
        beta, value = map(Q, line.split())
        assert beta not in rays
        rays[beta] = value
    mixed = defaultdict(dict)
    for line in (DATA / "purity-e6-mixed.log").read_text().splitlines():
        if ":mixed " not in line:
            continue
        _label, beta, m, value = line.split()
        mixed[Q(beta)][m] = Q(value)
    assert all(set(v) == {"0", "1"} for v in mixed.values())
    return rays, {b: (v["0"] + v["1"]) / 2 for b, v in mixed.items()}


# ------------------------------------------------------- ricostruzione punti
def build_point(beta, base, raw, grid, rays, mixed):
    a, b = next((x, y) for x, y in pairwise(grid) if x <= beta <= y)

    def enclose(key, volume, charged=False):
        samples = raw[key]
        shift_lo = 3 * volume * log_c0(beta)[0]
        shift_hi = 3 * volume * log_c0(beta)[1]
        if charged:
            hi = charged_chord(samples, a, b, volume)(beta)
        else:
            hi = chord(samples, a, b)(beta)
        upper = exp_bounds(hi - shift_lo)[1]
        if charged:
            return upper
        lo = max(line(beta) for line in secants(samples, a, b, volume))
        return exp_bounds(lo - shift_hi)[0], upper

    if beta in base:
        p, z = unpack(base[beta])
        odd = Q(base[beta]["odd_422_upper"])
        q = [Q(cap) * p[i][1] for cap, (i, _) in zip(base[beta]["r_upper"], AXES)]
        mixed = max(mixed, Q(base[beta].get("projection_mixed_lower", "0")))
    else:
        p = [enclose(("p", i), vol) for i, vol in enumerate(V)]
        z = [[enclose(("z", i, m), vol) for m in range(8)] for i, vol in enumerate(V)]
        q = [enclose(("q", j), V[i], True) for j, (i, _) in enumerate(AXES)]
        odd = enclose(("odd",), V[1], True)

    lp, lz, q1, q2, q4 = lemma(beta)
    p[1] = maxmin(p[1], lp)
    z[1] = [maxmin(x, y) for x, y in zip(z[1], lz)]
    odd = min(odd, (lz[0][1] - lz[1][0]) / 2)
    q[1], q[2], q[4] = min(q[1], q1), min(q[2], q2), min(q[4], q4)
    if beta in rays:
        p[3] = maxmin(p[3], (rays[beta] - 3 * odd**4, p[3][1]))
    positive = max(Q(0), p[3][0] - q[2]**2)
    p442_lo = Q(isqrt(int(positive * 10**(2 * 32))), 10**32)
    p[2] = maxmin(p[2], (p442_lo, p[1][1]**2 + q[1]**2 - mixed))
    p[3] = maxmin(p[3], (p[3][0], p[2][1]**2 + q[2]**2))
    r = [min(1, max(0, up / p[i][0])) for up, (i, _) in zip(q, AXES)]
    if beta in base:
        r = [min(x, Q(y)) for x, y in zip(r, base[beta]["r_upper"])]
    return {
        "traces": [{"P": (floor_q(pp[0], 15), ceil_q(pp[1], 15)),
                    "Z": [(floor_q(lo, 15), ceil_q(hi, 15)) for lo, hi in zz]}
                   for pp, zz in zip(p, z)],
        "r_upper": [ceil_q(x, 15) for x in r],
        "odd_422_upper": ceil_q(odd, 15),
        "mixed_lower": floor_q(mixed, 15),
    }


def ray_anchors(raw, grid, rays):
    anchors = {b: v[0] for b, v in raw["p", 3].items()}
    for beta, ordinary in rays.items():
        a, b = next((x, y) for x, y in pairwise(grid) if x <= beta <= y)
        odd = charged_chord(raw["odd",], a, b, V[1])(beta)
        shift_lo = 3 * V[3] * log_c0(beta)[0]
        p = ordinary - 3 * exp_bounds(4 * odd - shift_lo)[1]
        if p > 0:
            anchors[beta] = max(anchors.get(beta, Q(-10**9)),
                                log_bounds(p)[0] + shift_lo)
    return anchors


# ------------------------------------------------------- ingressi di cella
def cell_inputs(start, end, raw, grid, points, anchors, pieces=16):
    a, b = next((x, y) for x, y in pairwise(grid) if x <= start and end <= y)
    assert Q("1.455") <= a < b <= Q("1.840")
    p_hi = [chord(raw["p", i], a, b) for i, _ in enumerate(V)]
    p_lo = [secants(raw["p", i], a, b, v) for i, v in enumerate(V)]
    z_hi = [[chord(raw["z", i, m], a, b) for m in range(8)] for i in range(4)]
    z_lo = [[secants(raw["z", i, m], a, b, v) for m in range(8)]
            for i, v in enumerate(V)]
    q_hi = [charged_chord(raw["q", j], a, b, V[i]) for j, (i, _) in enumerate(AXES)]
    odd_hi = charged_chord(raw["odd",], a, b, V[1])
    rho = exp_bounds(raw["z", 1, 1][b][0] - raw["z", 1, 0][b][1])[0]
    deficit = (1 - rho) / 2
    assert deficit > 0
    odd_shift = log_bounds(deficit)[1]

    breaks = {start + (end - start) * Q(i, pieces) for i in range(pieces + 1)}
    breaks.update(x for x in anchors if start < x < end)
    result = {}
    for left, right in pairwise(sorted(breaks)):
        l_anchor = max(x for x in anchors if x <= left)
        r_anchor = min(x for x in anchors if x >= right)
        p4_lower = p_lo[3] + [
            support(raw["p", 3], l_anchor, anchors[l_anchor], True, V[3]),
            support(raw["p", 3], r_anchor, anchors[r_anchor], False, V[3]),
        ]

        def gap(upper, lower):
            return min(max(upper(t) - line(t) for t in (left, right))
                       for line in lower)

        defects = [gap(lambda t, i=i: 2 * p_hi[i](t), lines)
                   for i, lines in ((0, p_lo[1]), (1, p_lo[2]), (2, p4_lower))]
        weights = []
        for j, (i, axis) in enumerate(AXES):
            bit = 1 << axis
            worst = max(gap(z_hi[i][m], z_lo[i][m ^ bit])
                        for m in range(8) if not m & bit)
            ratio = exp_bounds(-worst)[0]
            direct = (1 - ratio) / (1 + ratio)
            charged = exp_bounds(gap(q_hi[j], p_lo[i]))[1]
            weights.append(min(Q(1), charged, max(Q(0), direct)))
        weights[4] = min(weights[4], points[b]["r_upper"][4])
        relative = sum(exp_bounds(-gap(z_hi[3][0], lines))[0]
                       for lines in z_lo[3][1:])
        structural = 3 * exp_bounds(min(
            gap(lambda t: 4 * odd_hi(t), p4_lower),
            gap(lambda t: 4 * (z_hi[1][0](t) + odd_shift), p4_lower)))[1]
        r2_direct = max(Q(0), min(
            8 / (1 + relative) - 1,
            exp_bounds(gap(z_hi[3][0], p4_lower))[1] - 1))
        r2 = min(structural, r2_direct)
        result[left, right] = ((*defects, *weights, r2), (r2_direct, structural))
    return result


# ------------------------------------------------------------------- main
def main():
    out_path = None
    if "--json" in sys.argv:
        out_path = Path(sys.argv[sys.argv.index("--json") + 1])

    base = read_jsonl("base-with-left.log")
    archive = read_jsonl("points-final.log")
    cells = {}
    for line in (DATA / "cells-final.log").read_text().splitlines():
        row = json.loads(line)
        cells[tuple(map(Q, row["cell"]))] = row
    rays, mixed = read_support()
    raw = raw_logs(base)
    grid = sorted(base)

    # 1. punti
    points = {}
    max_point_diff = Q(0)
    n_rebuilt = 0
    for beta, ref in archive.items():
        if not Q("1.60") <= beta <= Q("1.80"):
            assert ref == base[beta]
            points[beta] = base[beta]
            continue
        n_rebuilt += 1
        rec = build_point(beta, base, raw, grid, rays, mixed.get(beta, Q(0)))
        points[beta] = rec
        p, z = unpack(rec)
        pr, zr = unpack(ref)
        flat_new = [*p, *(x for g in z for x in g), rec["r_upper"],
                    [rec["odd_422_upper"], rec["mixed_lower"]]]
        flat_ref = [*pr, *(x for g in zr for x in g),
                    list(map(Q, ref["r_upper"])),
                    [Q(ref["odd_422_upper"]), Q(ref["mixed_lower"])]]
        max_point_diff = max(max_point_diff,
                             *(abs(x - y) for A, B in zip(flat_new, flat_ref, strict=True)
                               for x, y in zip(A, B, strict=True)))
    print(f"# punti ricostruiti={n_rebuilt} riusati={len(points)-n_rebuilt} "
          f"max|diff|={float(max_point_diff):.3e}")

    # 2. celle
    rawf = raw_logs(points)
    gridf = sorted(points)
    anchors = ray_anchors(rawf, gridf, rays)
    opus = runpy.run_path(str(ROOT / "review-opus/ff_map_check.py"))
    ff = opus["ff"]

    ordered = sorted(cells)
    assert ordered[0][0] == Q("1.60") and ordered[-1][1] == Q("1.80")
    assert all(b == c for (_a, b), (c, _d) in pairwise(ordered))
    print(f"# copertura: {len(ordered)} celle contigue da [1.60;1.80], "
          f"pezzi totali={sum(r['pieces'] for r in cells.values())}")

    ds = log_bounds(Q(98, 97))[0]
    report = {}
    n_disc = 0
    max_diff = Q(0)
    max_ff_err = Q(0)
    margin_max = Q(0)
    print(f"# delta_s = -log(97/98) >= {fmt(ds, 15, lower=True)}")
    print("# cella | pezzi | FF ricostruito / registrato | delta | pass ds/0.031/0.050")
    for (start, end), ref in cells.items():
        sub_ref = {tuple(map(Q, s["beta"])): tuple(map(Q, s["inputs"]))
                   for s in ref["subintervals"]}
        rebuilt = cell_inputs(start, end, rawf, gridf, points, anchors, 16)
        assert len(rebuilt) == ref["pieces"], (start, end, len(rebuilt))
        assert set(rebuilt) == set(sub_ref), (start, end)

        diff = Q(0)
        caps = {}
        for seg, (vals, _diag) in rebuilt.items():
            for x, y in zip(vals, sub_ref[seg], strict=True):
                diff = max(diff, abs(x - y))
            caps[seg] = ff(*vals)["total"]
        worst = max(caps, key=caps.get)
        top = caps[worst]
        ref_top = Q(ref["FF_upper"])
        ff_err = top - ref_top
        r2s = max(diag[0] for _v, diag in rebuilt.values())
        r2u = max(diag[1] for _v, diag in rebuilt.values())
        zmax = max(vals[2] for vals, _diag in rebuilt.values())
        diag_diff = max(abs(zmax - Q(ref["z_upper"])),
                        abs(r2s - Q(ref["R2_separate_upper"])),
                        abs(r2u - Q(ref["R2_used_upper"])))
        max_diff = max(max_diff, diff)
        max_ff_err = max(max_ff_err, abs(ff_err))
        passes = [top < ds, top < Q("0.031"), top < Q("0.050")]
        margins = [ds - top, Q("0.031") - top, Q("0.050") - top]

        disc = []
        if diff > Q("1e-12"):
            disc.append(f"input max|diff|={float(diff):.3e}")
        if abs(ff_err) > Q("1e-12"):
            disc.append(f"FF delta={float(ff_err):+.3e}")
        if diag_diff > Q("1e-12"):
            disc.append(f"diag max|diff|={float(diag_diff):.3e}")
        margin_diff = [m - Q(r) for m, r in zip(margins, ref["margins_lower"])]
        margin_max = max(margin_max, *(abs(x) for x in margin_diff))
        if passes != ref["passes"]:
            disc.append("ESITO DIVERSO")
        n_disc += bool(disc)
        report[f"{start},{end}"] = {
            "pieces": len(rebuilt), "FF_rebuilt": fmt(top, 15),
            "FF_logged": fmt(ref_top, 15), "ff_delta": float(ff_err),
            "input_max_diff": float(diff),
            "threshold_ds": fmt(ds, 15, lower=True),
            "passes": passes,
            "margins_lower": [fmt(m, 12, lower=True) for m in margins],
            "worst_piece": [str(worst[0]), str(worst[1])],
            "R2_separate_rebuilt": fmt(r2s, 12), "R2_separate_logged": ref["R2_separate_upper"],
            "R2_used_rebuilt": fmt(r2u, 12), "R2_used_logged": ref["R2_used_upper"],
            "z_rebuilt": fmt(zmax, 12), "z_logged": ref["z_upper"],
            "diag_max_diff": float(diag_diff),
            "discrepancies": disc,
        }
        mark = "OK  " if not disc else "DISC"
        label = f"[{float(start):.3f};{float(end):.3f}]"
        print(f"{label} {len(rebuilt):2d} {mark} "
              f"FF={fmt(top,12)} / {fmt(ref_top,12)} "
              f"d={float(ff_err):+.2e} inp={float(diff):.1e} "
              f"pass={'/'.join('Y' if x else 'n' for x in passes)}")
        if disc:
            print("    " + " | ".join(disc))

    # 3. replay FF dai soli ingressi registrati (indipendente dalla ricostruzione)
    rec_err = Q(0)
    for (start, end), ref in cells.items():
        top = max(ff(*map(Q, s["inputs"]))["total"] for s in ref["subintervals"])
        e = top - Q(ref["FF_upper"])
        rec_err = max(rec_err, abs(e))
    print(f"# replay dai 408 ingressi registrati: max|FF - registrato|={float(rec_err):.3e}")
    print(f"# margini pubblicati (12 decimali): max|ricostruito - registrato|={float(margin_max):.3e}")

    # 4. punti: ingressi FF puntuali ricostruiti e mappa FF
    pt_xyz = Q(0)
    pt_ff = Q(0)
    for beta, row in archive.items():
        p, _z = unpack(row)
        x = ceil_q(2 * log_bounds(p[0][1])[1] - log_bounds(p[1][0])[0], 15)
        y = ceil_q(2 * log_bounds(p[1][1])[1] - log_bounds(p[2][0])[0], 15)
        zz = ceil_q(2 * log_bounds(p[2][1])[1] - log_bounds(p[3][0])[0], 15)
        pub = list(map(Q, row["x_y_z_upper"]))
        pt_xyz = max(pt_xyz, abs(x - pub[0]), abs(y - pub[1]), abs(zz - pub[2]))
        cap = ff(x, y, zz, *map(Q, row["r_upper"]), Q(row["R2_upper"]))["total"]
        pt_ff = max(pt_ff, abs(cap - Q(row["FF_upper"])))
    print(f"# punti: max|x_y_z ricostruito-registrato|={float(pt_xyz):.3e}  "
          f"max|FF puntuale - registrato|={float(pt_ff):.3e}")

    print(f"# max|input diff|={float(max_diff):.3e}  "
          f"max|FF diff|={float(max_ff_err):.3e}  "
          f"celle con discrepanze FF/ingressi >1e-12: {n_disc}/{len(cells)}")
    print(f"# soglie passate: ds={sum(r['passes'][0] for r in report.values())} "
          f"0.031={sum(r['passes'][1] for r in report.values())} "
          f"0.050={sum(r['passes'][2] for r in report.values())}")

    if out_path:
        out_path.write_text(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()

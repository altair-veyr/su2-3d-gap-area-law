"""Check the printed cell coverage and the rational majorants used in note.tex."""
from fractions import Fraction as Q
import json
from pathlib import Path
import re
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "review-osare-astra-3"))
from ratbounds import exp_lo, exp_up, log_up, show_up

paper = (root / "paper/paper.tex").read_text()


def corrected(name, side, folder="full-band-corrected"):
    log = (root / f"{folder}/out/cells_{name}.log").read_text()
    return [
        tuple(map(Q, row))
        for row in re.findall(
            rf"^CELL [\[(]([\d.]+), ([\d.]+)\] (?:Delta\({side}\) <= )?([\d.]+)", log, re.M
        )
    ]


def band(rows, lo, hi, count):
    selected = sorted(row for row in rows if Q(lo) <= row[0] and row[1] <= Q(hi))
    assert len(selected) == count
    assert selected[0][0] == Q(lo) and selected[-1][1] == Q(hi)
    assert all(x[1] == y[0] for x, y in zip(selected, selected[1:]))
    worst = max(selected, key=lambda row: row[2])
    print(f"{lo} to {hi}: {count} cells, maximum at {worst[:2]}: {show_up(worst[2], 12)}")
    return worst[2]


n2 = corrected("n2", 2)
ff = corrected("ff", 4)
low_paper = {int(side): set() for side in (2, 4)}
for side, lo, hi, upper in re.findall(
    r"^\$n_0=([24])\$ & \$[\[(]([\d.]+)\s*,\s*([\d.]+)\]\$ & ([\d.]+)", paper, re.M
):
    low_paper[int(side)].add(tuple(map(Q, (lo, hi, upper))))
assert set(n2) == low_paper[2] and set(ff) == low_paper[4]
assert n2 == corrected("n2", 2, "full-band")
assert ff == corrected("ff", 4, "full-band")
print("58 corrected bounds agree with the original logs and Appendix C.")
assert band(n2, "0", "0.50", 10) == Q("0.024798784190")
assert band(n2, "0", "0.70", 18) == Q("0.049685635107")
assert band(ff, "0.50", "1.425", 37) == Q("0.009670890603")
assert band(ff, "1.425", "1.50", 3) == Q("0.016781039253")

upper_paper = {
    tuple(map(Q, row))
    for row in re.findall(r"^\$\[(1\.[\d]+),(1\.[\d]+)\]\$ & (0\.\d{12}) &", paper, re.M)
}
upper_log = set()
for folder in ("band-grid", "band-grid-2"):
    for line in (root / folder / "cells-final.log").read_text().splitlines():
        if line.startswith("{"):
            entry = json.loads(line)
            if "FF_upper" in entry:
                upper_log.add(tuple(map(Q, (*entry["cell"], entry["FF_upper"]))))
assert upper_paper <= upper_log
print("33 Appendix B bounds agree with the archived upper-band logs.")
assert band(upper_paper, "1.50", "1.76", 26) == Q("0.030952011481")
peak = band(upper_paper, "1.76", "1.80", 7)
assert peak == Q("0.044888407760")
print("Margin:", show_up(Q("0.0449") - peak, 12))

a, d, t, v, q, B = map(Q, ("0.001615", "0.01655", "0.58", "0.274", "0.00028", "0.0173"))
E, R = d * t**2, a * t**2
D = (Q("0.0449") + E) / 8
w = (exp_up(5 * D) - 1)**4
H = (17 * B + a**34 / 2)**4 * exp_up(136 * E)
base = 2 * (R**2 + 2*w / (1 - 2*w))
step = (a**13 + 2*H / (1 - 2*H*q**4)) / 4
for label, value, limit, digits in (
    ("u8", base, "0.000004808203", 18),
    ("induction coefficient", step, "0.007975988", 18),
    ("2Hq^4", 2*H*q**4, "0.000000000000000197", 23),
):
    print(label, "<=", show_up(value, digits))
    assert value < Q(limit)
w_lower = (exp_lo(5 * D) - 1)**4
assert 2 * (R**2 + 2*w_lower / (1 - 2*w_lower)) > Q("4.8082e-6")
assert Q("6.14e-15") < q**4 < Q("6.15e-15")
H_lower = (17 * B + a**34 / 2)**4 * exp_lo(136 * E)
assert 2 * H_lower * q**4 > Q("1.96e-16")
assert 2 * Q("0.015951976") * q**4 < Q("1.97e-16")


def tight(seed):
    def f(x):
        return log_up(1 / (1 - (exp_up(x) - 1)**2 / 2))
    first = f(seed)
    second = f(2 * seed + first)
    return 4 * first + 2 * second + f(4 * seed + 2 * first + second)


print("Tight map from the actual low-band ceiling:", show_up(tight(Q("0.024798784190")), 15))

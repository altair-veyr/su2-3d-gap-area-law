"""Directed scalar audit of the published formulas, with no project imports."""
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import re


class Interval:
    """Enclose each rounded Decimal operation by adjacent representable values."""

    def __init__(self, lo, hi=None):
        self.lo = D(lo)
        self.hi = self.lo if hi is None else D(hi)

    @staticmethod
    def cover(*values):
        return Interval(min(values).next_minus(), max(values).next_plus())

    def __add__(self, other):
        return self.cover(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return self.cover(*(a * b for a in (self.lo, self.hi)
                            for b in (other.lo, other.hi)))

    def __truediv__(self, other):
        assert other.lo > 0
        return self.cover(*(a / b for a in (self.lo, self.hi)
                            for b in (other.lo, other.hi)))

    def log(self):
        assert self.lo > 0
        return self.cover(self.lo.ln(), self.hi.ln())

    def exp(self):
        return self.cover(self.lo.exp(), self.hi.exp())

    def sqrt(self):
        assert self.lo >= 0
        return self.cover(self.lo.sqrt(), self.hi.sqrt())


I = Interval
ONE, TWO, CAP = I(1), I(2), I('0.25')


def defect(r):
    return TWO * (ONE + r).log() - (ONE + r * r).log()


def inverse_upper(x):
    assert x.hi <= defect(CAP).lo
    w = x.exp() - ONE
    r = w / (ONE + (ONE - w * w).sqrt())
    return I(r.hi)


def step(r, q):
    for _ in range(2):
        r = inverse_upper(TWO * q * (ONE + r).log()
                          - (ONE + (TWO * q * r.log()).exp()).log())
    return I((q * r.log()).exp().hi)


def b(r):
    return (ONE + r) / (ONE - r) * (
        (ONE + r * r) * (ONE + r).log() / r - r * r.log())


def gap(s, n_end, seed, printed):
    r = inverse_upper(I(seed))
    finite = []
    for n in range(s, n_end):
        finite.append((-r.log() / I(n)).lo)
        r = step(r, ONE + ONE / I(n))
    u = r * (b(r) / I(n_end)).exp()
    assert u.hi <= CAP.lo
    c = b(r) + b(I(u.hi))
    assert (r * (c / I(n_end)).exp()).hi <= CAP.lo
    tail = -r.log() / I(n_end) - c / I(n_end - 1)
    lower = min(finite + [tail.lo])
    assert lower > D(printed)
    finite_display = I(min(finite)).lo.quantize(D('1e-15'), rounding='ROUND_FLOOR') if finite else 'empty'
    display = lower.quantize(D('1e-15'), rounding='ROUND_FLOOR')
    print(f's={s}, N={n_end}, e(s)<={seed}: m>{display}, finite minimum >= {finite_display}')


def archive(root):
    paper = (root / 'paper-new-2026/paper.tex').read_text()
    summary = root / 'cells-to-2/out/SUMMARY_final2.txt'
    record = summary.read_text()
    assert record.splitlines()[-1] == 'COVERED'
    nodes = re.findall(r'^node (\d+) e3 <= (\d+)e-12$', record, re.M)
    rows = re.findall(r'^PASS (\d+) (\d+) edges <= (\d+)e-12 (\d+)e-12 margin >= (\d+)e-12$', record, re.M)
    table = re.findall(r'^\$\[(1\.\d{3}),(\d\.\d{3})\]\$ & \$(0\.\d{6})\$ & \$(0\.\d{6})\$ & \$(0\.\d{6})\$ & \$\\ge(0\.\d{6})\$', paper, re.M)
    opus = json.loads((root / 'review-cells-to-2/indep_cells.json').read_text())
    assert len(rows) == len(table) == len(opus) == 10
    assert rows[0][0] == '1800' and rows[-1][1] == '2000'
    assert all(prev[1] == curr[0] for prev, curr in zip(rows, rows[1:]))
    for (a, b_end, ea, eb, margin), printed, other in zip(rows, table, opus):
        assert tuple(D(v) / 1000 for v in (a, b_end)) == tuple(map(D, printed[:2]))
        assert [int(a), int(b_end)] == other[:2]
        fa, fb, fm = (D(v).scaleb(-12) for v in (ea, eb, margin))
        assert fm == D('0.067') - max(fa, fb)
        caps = [v.quantize(D('1e-6'), rounding='ROUND_CEILING') for v in (fa, fb)]
        assert (*caps, max(caps), fm.quantize(D('1e-6'), rounding='ROUND_FLOOR')) == tuple(map(D, printed[2:]))
        assert all(Fraction(v) <= Fraction(cap) for v, cap in zip(other[2:4], caps))
        assert Fraction(other[4]) >= Fraction(D(printed[-1]))
    caption = re.search(r'Pointwise node ceilings: (.*?)\. The drop', paper)[1]
    rounded_nodes = [
        D(value).scaleb(-12).quantize(D('1e-6'), rounding='ROUND_CEILING')
        for _, value in nodes
    ]
    assert list(map(D, re.findall(r'0\.\d{6}', caption))) == rounded_nodes
    assert len(rounded_nodes) == 11
    worst = max(D(v).scaleb(-12) for row in rows for v in row[2:4])
    print(f'Table: 10/10 cells, 20/20 endpoints; worst ceiling {worst}; printed 0.061199')
    print('Opus endpoint ceilings and margins fit all printed bounds; 11/11 node ceilings match')
    print(f'SUMMARY_final2 SHA-256 {sha256(summary.read_bytes()).hexdigest()}')
    manifest = (root / 'paper-new-2026/README.md').read_text()
    hashes = re.findall(r'^\s*([0-9a-f]{64})\s+\.\./(\S+)$', manifest, re.M)
    assert len(hashes) == 8
    for digest, path in hashes:
        assert sha256((root / path).read_bytes()).hexdigest() == digest, path
    print('Manuscript README: 8/8 recorded SHA-256 values match')
    return worst


def main():
    root = Path(__file__).resolve().parents[1]
    with localcontext() as ctx:
        ctx.prec = 70
        worst = archive(root)
        for s, n_end, seed, printed in [
            (3, 50, '0.061199', '0.385981'),
            (3, 50, str(worst), '0.385981'),
            (3, 50, '0.067', '0.348530'),
            (3, 50, '0.055112', '0.427936'),
            (4, 50, '0.044889', '0.391332'),
            (20000, 20000, '0.1301', '0.0000000042'),
        ]:
            gap(s, n_end, seed, printed)
        ratio = step(inverse_upper(I('0.055111183994')), I(5) / I(3))
        e5_upper = defect(ratio).hi.quantize(D('1e-12'), rounding='ROUND_CEILING')
        assert e5_upper <= D('0.033564243676')
        print(f'e(5;2) <= {e5_upper} from Section 3')
        bh_uniform = -(I('12.9') * I('0.0449')).log() / I(4)
        print(f'BH(f) uniform term >= {bh_uniform.lo.quantize(D("1e-12"), rounding="ROUND_FLOOR")}')
        for p, area in [('0.00028', 64), ('0.026', 16), ('0.026', 36)]:
            lower = (-I(p).log() / I(area)).lo
            print(f'p={p}, area={area}: exponent > {lower.quantize(D("1e-15"), rounding="ROUND_FLOOR")}')


if __name__ == '__main__':
    main()

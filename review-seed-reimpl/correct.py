"""Apply the referee's arithmetic corrections to a staged copy."""
from pathlib import Path
import sys


def replace(path, changes):
    source = path.read_text()
    for before, after in changes:
        if source.count(before) != 1:
            raise ValueError(f"{path}: expected exactly one occurrence of {before!r}")
        source = source.replace(before, after)
    path.write_text(source)


def main():
    directory = Path(sys.argv[1])
    replace(directory / "ivl.py", [
        ("isinstance(hi, Fraction) or isinstance(lo, int)", "isinstance(hi, (Fraction, int)) or isinstance(lo, int)"),
        ("and math.fsum returning the correctly rounded exact sum.", "math.sqrt correctly rounded, gradual underflow, and math.fsum correctly rounded."),
    ])
    replace(directory / "twobytwo.py", [
        ("up(math.fsum((k + 1) * a[k].hi for k in range(N + 1)))",
         "isum((k + 1) * a[k] for k in range(N + 1)).hi"),
        ("I(float(mult))", "I(mult)"),
        ("d[i] * (y[i] * y[i])", "d[i] * sq(I(y[i]))"),
        ("up(math.sqrt(nu2.hi))", "I(nu2.hi).sqrt().hi"),
        ("tail.hi / nrm.lo", "(tail / nrm).hi"),
        ("up((S2.hi * up2) ** 2 * (1 + 1e-15))", "sq(I(item['S2'][1])).hi"),
    ])
    replace(directory / "fourbyfour.py", [
        ("from ivl import I, isum, from_frac_pair, up",
         "from ivl import I, isum, from_frac_pair, frac_hi"),
        ("    r1 = r[1].hi\n    c02 = (c0i * c0i).hi",
         "    assert r_ratio(1, BETA)[0] >= BETA / 6\n"
         "    r1 = Fraction(r[1].hi)\n"
         "    c02 = c0(BETA)[1] ** 2"),
        ("    tail = 2 * bound ** T.F\n    assert bound < 0.5",
         "    assert 0 < r1 < 1 and r1 ** T.F <= Fraction(1, 2)\n"
         "    tail = frac_hi(2 * bound ** T.F)"),
        ("I(float(size))", "I(size)"),
    ])
    replace(directory / "bessel.py", [
        ("    # exp(-beta) >= 1/exp(beta); exp(beta) <= partial sum + tail",
         "    assert 0 < beta <= Fraction(61, 2)\n"
         "    # exp(-beta) >= 1/exp(beta); exp(beta) <= partial sum + tail"),
        ('    """Upper bound of max_U w(U) = exp(beta)/c0(beta)."""\n    beta = Fraction(beta)',
         '    """Upper bound of max_U w(U) = exp(beta)/c0(beta)."""\n    beta = Fraction(beta)\n'
         '    assert 0 < beta <= Fraction(61, 2)'),
    ])


if __name__ == "__main__":
    main()

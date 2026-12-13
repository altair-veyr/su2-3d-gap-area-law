"""Reevaluate the 4x4 quotient with the exact archived trial coefficients."""
from fractions import Fraction
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path.cwd()))
from fourbyfour import orbits, quotient


def main():
    source, destination = map(Path, sys.argv[1:])
    data = json.loads(source.read_text())
    assert Fraction(data["beta"]) == Fraction(3, 2)
    orbs, count = orbits(data["Ec"])
    print(f"{count} states, {len(orbs)} translation orbits")
    for m in (0, 1):
        trial = data[f"m{m}"]
        gamma = list(map(Fraction, trial["gamma"]))
        assert len(gamma) == data["K"] + 1
        q, num, den = quotient(gamma, orbs, m == 1)
        assert den.lo > 0
        for key, enclosure in (("mu", q), ("num", num), ("den", den)):
            trial[key] = [enclosure.lo, enclosure.hi]
        print(f"m={m} quotient {q.fmt(16)} numerator {num.fmt(16)} denominator {den.fmt(16)}")
    data.pop("time_s", None)
    destination.write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    main()

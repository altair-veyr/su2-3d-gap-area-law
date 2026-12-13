"""Compare archived and replayed JSON values as exact rationals."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
FILES = ("twobytwo_N10.json", "fourbyfour_K6_E12.json", "chain.json")


def numeric_fields(path):
    def flatten(obj, prefix=()):
        if isinstance(obj, dict):
            for key, value in obj.items():
                if key != "time_s":
                    yield from flatten(value, (*prefix, key))
        elif isinstance(obj, list):
            for i, value in enumerate(obj):
                yield from flatten(value, (*prefix, str(i)))
        else:
            yield ".".join(prefix), Q(obj)

    return dict(flatten(json.loads(path.read_text())))


def decimal_bound(q, digits, upper):
    scale = 10 ** digits
    n, d = (q * scale).as_integer_ratio()
    rounded = -(-n // d) if upper else n // d
    assert rounded >= 0
    return f"{rounded // scale}.{rounded % scale:0{digits}d}"


def main():
    directory = Path(sys.argv[1])
    for name in FILES:
        archived = numeric_fields(ROOT / "seed-reimpl" / name)
        replay = numeric_fields(directory / name)
        assert replay.keys() == archived.keys(), name
        differences = {k: v - archived[k] for k, v in replay.items() if v != archived[k]}
        print(f"{name}: {len(differences)}/{len(replay)} fields differ (excluding time_s)")
        if differences:
            key = max(differences, key=lambda k: abs(differences[k]))
            print(f"  max absolute difference at {key}: {abs(differences[key])}")
            for k, difference in differences.items():
                print(f"  {k}: {float(difference):+.12g}")
        if name == FILES[0]:
            print("  A4_hi >= square of S2_hi on saved binary64 endpoints:",
                  all(replay[f"sectors.{e},{m}.A4_hi"] >= replay[f"sectors.{e},{m}.S2.1"] ** 2
                      for e in (1, 2, 3) for m in (0, 1)))
        if name == FILES[-1]:
            print("  Delta(4) <=", decimal_bound(replay["total"], 12, True))
            print("  margin >=", decimal_bound(replay["margin"], 12, False))
            assert replay["total"] <= Q("0.007767879")
            assert replay["margin"] >= Q("0.002488621")


if __name__ == "__main__":
    main()

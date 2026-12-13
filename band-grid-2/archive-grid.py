"""Reassemble archived CFB/E10 endpoints for interpolation."""
from fractions import Fraction
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
CF = HERE.parent / "certify-ff"
grid = runpy.run_path(str(HERE / "assemble-grid.py"))
archive = runpy.run_path(str(CF / "assemble-e10.py"))


def point(name, stages, cfb, enlarged):
    beta = Fraction(name)
    traces, ray, direct, added, correction = archive["setup"](name)
    bracket, upper_min, lower_max, I = (
        grid[key] for key in ("bracket", "upper_min", "lower_max", "I")
    )
    for m in (0, 1):
        block = traces[(2, 2), m, 4]
        key = beta, m
        caps = [group[key] for group in (*stages.values(), *cfb) if key in group]
        block[0] = bracket(block[0], upper_min(block[0], *caps))
    direct = lower_max(direct, enlarged.get(beta, direct))
    mixed = archive["records"](CF / f"purity-parallel-{name}-e10.log", "mixed ")
    if mixed:
        assert {(Fraction(row[1]), row[2]) for row in mixed} == {(beta, "0"), (beta, "1")}
        assert len(mixed) == 2
        correction = lower_max(correction, sum(I(row[-1]) for row in mixed) / 2)
    result = grid["calculate"](beta, traces, ray, direct, added, correction)
    result["projection_mixed_lower"] = correction.fmt(15)[0]
    result["source"] = "archived CFB/E10"
    return result


if __name__ == "__main__":
    stages = archive["caps_by_stage"]()
    cfb = [archive["CFF4"]["read_caps"](path)
           for path in sorted(CF.glob("temple-*-cfb.log"))]
    enlarged = archive["read_rayleigh"](CF / "rayleigh-e10.log", 2)
    for name in sys.argv[1:]:
        print(json.dumps(point(name, stages, cfb, enlarged)), flush=True)

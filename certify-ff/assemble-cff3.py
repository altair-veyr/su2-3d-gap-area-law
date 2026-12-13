"""Reassemble CFF2 with CFF3 endpoint improvements and sensitivity checks."""
import ast
from fractions import Fraction
from pathlib import Path
import re

from assemble import I, combine, read_rayleigh, z_budget
from check_ff import exp_upper, ff


HERE = Path(__file__).resolve().parent
BETA = Fraction(7,4)


def read_terms(name, prefix):
    return [I(line.split()[-1]) for line in (HERE/name).read_text().splitlines()
            if line.startswith(prefix)]


def update(data, lengths):
    records = {}
    for line in (HERE/"temple-cff3.log").read_text().splitlines():
        match = re.fullmatch(r"(?:section \(2, 2\) )?magnetic (\d).*upper fourth (\S+)",line)
        if match:
            records[int(match[1])] = I(match[2])
    assert set(records) == {0,1}
    for magnetic, cap in records.items():
        sector = data[lengths,magnetic,4]
        old = sector[0]
        hi = min(old.hi,cap.hi)
        assert old.lo <= hi
        sector[0] = type(old)(old.lo,hi)


def aggregate(data, rayleigh_logs, direct_log, added_z, correction):
    source = (HERE/"assemble.py").read_text().split('if __name__ == "__main__":')[0]
    for before, after in (
        ("    for normalized_log in rayleigh_logs[beta]:",
         "    zlo[3] = lower_max(zlo[3],I(1)/exp_upper(-direct_log)+added_z)\n"
         "    for normalized_log in rayleigh_logs[beta]:"),
        ("phi[index]**2*(1+rho[index][index]**2))",
         "phi[index]**2*(1+rho[index][index]**2)-(correction if index==1 else I(0)))"),
        ("(plo[index+1]/(1+rho[index][index]**2)).lower()",
         "((plo[index+1]+(correction if index==1 else I(0)))/(1+rho[index][index]**2)).lower()"),
    ):
        assert source.count(before) == 1
        source = source.replace(before,after)
    namespace = {"__file__":str(HERE/"assemble.py"),"added_z":added_z,"correction":correction,
                 "direct_log":direct_log}
    exec(compile(source,str(HERE/"assemble.py"),"exec"),namespace)
    namespace["calculate"](BETA,data,HERE/"ordinary44-sectors.log",rayleigh_logs)


def sensitivity():
    import contextlib
    from io import StringIO

    base_traces = [HERE/f"cff2-{name}.log" for name in ("refined","columns","q11")]
    base_ray = {BETA: [read_rayleigh(HERE/name,divisor)[BETA]
                        for name,divisor in (("rayleigh4.log",2),("rayleigh8.log",8))]}
    stages = ("CFF2","Q=12","K=7","Orbite e settori","Purezza E4",
              "Purezza rettangoli E6","Purezza grafi E6","Purezza grafi E8","Temple 222")
    purity_logs = dict(enumerate(("purity-e4-checked-cff3.log","purity-checked-cff3.log",
                                  "purity-parity6-cff3.log","purity-parity8-translations-cff3.log",
                                  "purity-parity8-translations-cff3.log"),4))
    for step, stage in enumerate(stages):
        traces = base_traces+[HERE/"q12-cff3.log"] if step else base_traces
        data = combine(traces)[BETA]
        if stage == "Temple 222":
            update(data,(2,2))
        ray = {BETA:base_ray[BETA].copy()}
        direct_log = base_ray[BETA][0]
        if step >= 2:
            name = "rayleigh4-k7-cff3.log" if step == 2 else "orbits-final-cff3.log"
            direct_log = read_rayleigh(HERE/name,2)[BETA]
        added = sum(read_terms("sectors-cff3.log",label)[0]
                    for label in ("momentum","charged")) if step >= 3 else I(0)
        correction = I(0)
        if step >= 4:
            terms = read_terms(purity_logs[step],"mixed ")
            assert len(terms) == 2 and all(term.lo > 0 for term in terms)
            correction = (sum(terms)/2).lower()

        out = StringIO()
        with contextlib.redirect_stdout(out):
            aggregate(data,ray,direct_log,added,correction)
        print(f"\n--- {stage}")
        if correction.lo > 0:
            print("Projected mixed subtraction",correction.fmt(15)[0])
        for line in out.getvalue().splitlines():
            if line.startswith(("(4, 2, 2) Z","(4, 4, 2) Z","(4, 4, 4) Z","FF inputs upper","FF upper","zh target")):
                print(line)
            if line.startswith("(4, 4, 2) Z"):
                projected_442 = ast.literal_eval(line.split(" P ")[1].split(" elementary")[0])
            if line.startswith("(4, 4, 4) Z"):
                projected_444 = ast.literal_eval(line.split(" P ")[1].split(" elementary")[0])
            if line.startswith("FF inputs upper"):
                vals = ast.literal_eval(line.removeprefix("FF inputs upper "))
    for threshold in ("0.031","0.050"):
        target = z_budget([I(value) for value in vals.values()],I(threshold))
        assert target is not None
        # These are sufficient endpoints for the bridge alone.
        exp_lo = (I(1)/exp_upper(-I(target))).lower()
        cap_442 = (I(projected_444[0])*exp_lo).sqrt().lower()
        lo_444 = (I(projected_442[1])**2*exp_upper(-I(target))).upper()
        cap_422 = ((cap_442+correction)/(1+I(vals["r1"])**2)).sqrt().lower()
        print("Threshold",threshold,"zh ceiling",target,"P442 sufficient upper",cap_442.fmt(9)[0],
              "P444 sufficient lower",lo_444.fmt(9)[1],"P422 sufficient upper",cap_422.fmt(9)[0])
    print("\nSensitivity with one upper input set to zero (counterfactual)")
    print("none",ff(*(I(value) for value in vals.values())).fmt(9)[1])
    for name in vals:
        inputs = {**vals,name:"0"}
        print(name,ff(*(I(value) for value in inputs.values())).fmt(9)[1])


if __name__ == "__main__":
    sensitivity()

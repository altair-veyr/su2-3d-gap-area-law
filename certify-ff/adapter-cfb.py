"""Feed the new beta-indexed records into the existing CFF4 kernels."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
import re
from pathlib import Path
import runpy
import sys

import assemble
from check_ff import G, L, capped, exp_upper

HERE = Path(__file__).resolve().parent
TRACES = [HERE / f"{tag}-cfb.log" for tag in ("refined", "columns", "q11", "q12")]


def extras(betas):
    parts = runpy.run_path(str(HERE / "sectors-cff3.py"))["lower_parts"]
    purity = runpy.run_path(str(HERE / "purity-cff3.py"))
    purity["geometry"]((2, 4)).TINY = 1e-7
    for beta in betas:
        for label, term in zip(("momentum", "charged"), parts(beta)):
            print(label, beta, term.fmt(15)[0])
        for magnetic in (0, 1):
            term = purity["mixed_pairs"](beta, magnetic, True, 8, True)
            print("mixed", beta, magnetic, term.fmt(15)[0])


def temple():
    combine = assemble.combine
    assemble.combine = lambda _paths: combine(TRACES)
    runpy.run_path(str(HERE / "temple-cff4.py"), run_name="__main__")


def diagnostic(ceilings):
    x, y, z, r0, r1, r2, r3, r4, remainder = map(assemble.I, ceilings.values())
    try:
        a = G(z, r2, "a")
        gy = G(y, r1, "gy")
        bridge = 2*z + a + 2*L(r3)
        rb = capped(2*r2**2*exp_upper(gy))
        b = G(bridge, rb, "b")
        argument = 2*bridge + b + 2*L(capped(2*r3**2*exp_upper(gy)))
        gx = G(x, r0, "gx")
        d = G(2*y + gy + 2*L(r4), capped(2*r1**2*exp_upper(gx)), "d2_42")
        rc = capped(2*rb**2*exp_upper(d))
        print("v_c al tetto decimale", ((1 + rc**2)*exp_upper(argument) - 1).fmt(9))
    except ValueError as exc:
        print("v_c non calcolabile, prima quadratura fuori dominio:", exc)
    print("budget zhat per delta_s", assemble.z_budget(
        (x, y, z, r0, r1, r2, r3, r4, remainder), assemble.I("0.0102565")
    ))

def aggregate(betas):
    cff4 = runpy.run_path(str(HERE / "assemble-cff4.py"))
    original = cff4["aggregate"]
    namespace = original.__globals__
    combine = namespace["combine"]
    namespace["combine"] = lambda _paths: combine(TRACES)
    read_rayleigh = namespace["read_rayleigh"]
    all_caps = {}
    for path in sorted(HERE.glob("temple-*-cfb.log")):
        for key, cap in cff4["read_caps"](path).items():
            if key not in all_caps or cap.hi < all_caps[key].hi:
                all_caps[key] = cap
    namespace["read_rayleigh"] = lambda path, divisor: read_rayleigh(
        path.with_name(path.stem + "-cfb.log"), divisor
    )
    cff3 = cff4["CFF3"]["aggregate"]
    direct = read_rayleigh(HERE / "orbits-cfb.log", 2)
    I = assemble.I

    for point in betas:
        beta = Fraction(point)
        extras = {}
        path = HERE / f"extras-{point}-cfb.log"
        for line in path.read_text().splitlines() if path.exists() else ():
            fields = line.split()
            if fields and fields[0] in ("momentum", "charged", "mixed"):
                label, recorded_beta, *values = fields
                assert Fraction(recorded_beta) == beta
                extras[label, *values[:-1]] = I(values[-1])

        def with_extras(traces, rayleigh, lower, addition, correction):
            cff3.__globals__["BETA"] = beta
            charged = extras["charged",]
            momentum = extras["momentum",]
            mixed = (extras["mixed", "0"], extras["mixed", "1"])
            assert min(charged.lo, momentum.lo, *(term.lo for term in mixed)) > 0
            return cff3(traces, rayleigh, direct[beta], charged + momentum,
                        (sum(mixed) / 2).lower())

        have_caps = all((beta, m) in all_caps for m in (0, 1))
        variants = [("CFF2/CFF4 generico", cff3)]
        if len(extras) == 4:
            variants.append(("CFF4+CFF3", with_extras))
        for label, fn in variants:
            print("\nCFB", beta, label, "estremi ereditati")
            cff4["CFF3"]["aggregate"] = fn
            inherited, _ = original(beta, {})
            if have_caps:
                print("\nCFB", beta, label, "Temple")
                output = StringIO()
                with redirect_stdout(output):
                    improved, ceilings = original(beta, all_caps)
                for torus in inherited:
                    for old, new in zip(inherited[torus], improved[torus]):
                        assert Fraction(old[0]) <= Fraction(new[0]) <= Fraction(new[1]) <= Fraction(old[1])
                report = output.getvalue()
                print(report, end="")
                cff4["sensitivity"](ceilings)
                diagnostic(ceilings)
                match = re.search(r"^FF upper (\S+) margins", report, re.M)
                if match:
                    print("CFB tabella", point, match[1], *(
                        (I(d) - I(match[1])).fmt(9)[0]
                        for d in ("0.0102565", "0.031", "0.050")
                    ))
            else:
                print("CFB", beta, label, "senza Temple")


if __name__ == "__main__":
    action = sys.argv.pop(1)
    if action == "extras":
        extras(map(Fraction, sys.argv[1:]))
    elif action == "temple":
        temple()
    elif action == "aggregate":
        aggregate(sys.argv[1:])

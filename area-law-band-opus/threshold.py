"""Largest Delta(2) seed (on a 1e-4 grid) for which one tight-map step certifies e(4) <= 0.069 and Delta(4) <= 0.069."""
import os, sys; sys.path.insert(0, '.')
from fractions import Fraction as Q
import importlib.util, io, contextlib
spec = importlib.util.spec_from_file_location("bh", os.path.join(os.path.dirname(os.path.abspath(__file__)), "bh_chain.py")); bh = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(bh)
for target in ("c", "D4"):
    k = 100
    while True:
        a, b, c, D4 = bh.tight(Q(k + 1, 10000))
        if (c if target == "c" else D4) > Q(69, 1000): break
        k += 1
    print(f"{target}: Delta(2) <= {k/10000:.4f} suffices for {target} <= 0.069")
import math
F = lambda u: -math.log(1 - (math.exp(u) - 1)**2 / 2)
z = 0.05; a = F(z); b = F(2*z + a); c = F(4*z + 2*a + b)
print("float check at 0.05:", a, b, c, 4*a + 2*b + c)

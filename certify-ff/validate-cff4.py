"""Compare the tensor network and the inherited character basis at E <= 8."""
from fractions import Fraction
from math import prod
from pathlib import Path
import runpy

from cff2 import ratio
from certify import N
from shell4 import ShellRectangle, shell_states, vacuum_shell6

module = runpy.run_path(str(Path(__file__).with_name('temple-cff4.py')))
I, basis, kernel = (module[k] for k in ('I','basis','kernel'))


def overlaps():
    rows = [row for row in basis(8) if module["already_in_trial"](row)]
    states = [s for s in shell_states((2,2),2) if s[-1] == 0]
    states += [(terms,0,i,0,0,0) for i,terms in enumerate(vacuum_shell6())]
    space = ShellRectangle((2,2),Fraction(3,2),0)
    assert len(rows) == len(states) == 39
    matrix = [[I(prod(n+1 for n in row[1])).sqrt()
               *sum(a*kernel(row,loops) for a,loops in space.terms(state))
               for state in states] for row in rows]
    error = Fraction(0)
    for i, u in enumerate(matrix):
        for j, v in enumerate(matrix):
            val = sum(a*b for a,b in zip(u,v)) - I(i == j)
            assert val.lo <= 0 <= val.hi
            error = max(error,Fraction(val.abs_upper().hi,module['S']))
    print('39 × 39 overlap orthogonality error upper',I(error).fmt(14)[1])


def magnetic_entries():
    faces = module['FACES']
    beta = Fraction(3,2)
    cut = 6
    coefficients = [(a+1)*ratio(a,beta) for a in range(N+1)]
    suprema = [(a+1)*c for a,c in enumerate(coefficients)]
    tail = (4*sum(suprema[cut+1:])*sum(suprema)**3).upper()
    rows = list(basis(8))
    count = 0
    for p, face in enumerate(faces):
        support = {e for e,_ in face}
        for n in (1,2):
            spins = tuple(n if e in support else 0 for e in range(8))
            row, = (row for row in rows if row[1] == spins)
            norm = I(prod(a+1 for a in spins)).sqrt()
            sign_probe = norm*kernel(row,((n,face),))
            sign = 1 if sign_probe.lo > 0 else -1
            cmp = sign*sign_probe
            assert cmp.lo <= I(1).lo <= cmp.hi
            values = module['multiply_magnetic'](
                row,(),[(c,c) for c in coefficients[:cut+1]],(tail,tail))
            for m,iv in enumerate(values):
                direct = ShellRectangle((2,2),beta,m).pair(
                    ('plaq',0,p,n,4,0),('plaq',0,0,0,0,0))
                delta = sign*iv-direct
                assert delta.lo <= 0 <= delta.hi
                count += 1
    print('independent beta=3/2 magnetic overlap checks',count)


if __name__ == '__main__':
    overlaps()
    magnetic_entries()

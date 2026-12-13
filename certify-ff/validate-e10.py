"""Independent integer count and replay using the archived Temple caps."""
from collections import Counter
from itertools import combinations_with_replacement
from math import prod
from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASIS = runpy.run_path(str(HERE/'basis-e10.py'))


def pair_range(a, b):
    return set(range(abs(a-b),a+b+1,2))


def count_reference():
    lat = BASIS['LAT']
    ends = [lat.link_ends(e) for e in range(8)]
    incidence = [tuple(e for e, pair in enumerate(ends) if vertex in pair)
                 for vertex in range(4)]
    cuts = ((2,6),(5,7))
    states, configs = Counter(), Counter()
    for energy in range(0,11,2):
        for units in combinations_with_replacement(range(8),energy):
            frequency = Counter(units)
            multiplicity = []
            for edges in incidence:
                a,b,c,d = [frequency[e] for e in edges]
                multiplicity.append(len(pair_range(a,b) & pair_range(c,d)))
            count = prod(multiplicity)
            if count:
                charge = sum((sum(frequency[e] for e in cut)%2)<<j
                             for j,cut in enumerate(cuts))
                configs[energy,charge] += 1
                states[energy,charge] += count
    original_states, original_configs = Counter(), Counter()
    for energy, charge, _, dimensions in BASIS['configurations'](10):
        original_states[energy,charge] += prod(dimensions)
        original_configs[energy,charge] += 1
    assert (states,configs) == (original_states,original_configs)
    print('Independent pairing count verified:', configs[10,0], states[10,0],
          sum(states[e,0] for e in range(0,11,2)))


def magnetic_reconstruction():
    """Compare a finite spin-network expansion against direct character integration."""
    from cff2 import I, ratio
    from certify import N
    from shell4 import ShellRectangle, state_loops, vacuum_shell6

    e10 = runpy.run_path(str(HERE/'temple-e10.py'))
    beta = Fraction(7,4)
    winding = state_loops(('wind',0,0,2,2,0),(2,2))
    terms = [(a, winding + loops) for a, loops in vacuum_shell6()[0]]
    multipliers = [(n+1)*ratio(n,beta) for n in range(N+1)]
    suprema = [(n+1)*c for n,c in enumerate(multipliers)]
    cut = 7
    tail = (4*sum(suprema[cut+1:])*sum(suprema)**3).upper()
    coefficients = [(c,c) for c in multipliers[:cut+1]]
    expansion = []
    for row in e10['basis'](10):
        compatible = []
        for amp, loops in terms:
            labels = [[spin] if spin else [] for spin in row[1]]
            for spin, cycle in loops:
                for edge, _ in cycle:
                    labels[edge].append(spin)
            if all(e10['LAT'].invariants(tuple(edge)).shape[-1]
                   for edge in labels if edge):
                compatible.append((amp,loops))
        if compatible:
            norm = I(prod(spin+1 for spin in row[1])).sqrt()
            coefficient = norm*sum(a*e10['kernel'](row,loops) for a,loops in compatible)
            expansion.append((row,coefficient))
    assert any(row[0] == 10 and (c.lo > 0 or c.hi < 0) for row,c in expansion)
    projected = [I(0),I(0)]
    for row, coefficient in expansion:
        projected = [old + coefficient*entry for old,entry in zip(
            projected, e10['multiply_magnetic'](row,(),coefficients,(tail,tail)))]
    for magnetic in (0,1):
        space = ShellRectangle((2,2),beta,magnetic)
        direct = sum(amp*space.evaluate(tuple(sorted(loops))) for amp,loops in terms)
        difference = projected[magnetic]-direct
        assert difference.lo <= 0 <= difference.hi, (magnetic, difference.fmt())
        print('Magnetic reconstruction',magnetic,'states',len(expansion),
              'difference',difference.fmt(12),flush=True)


def archived_replay():
    e10 = runpy.run_path(str(HERE/'assemble-e10.py'))
    read_caps = e10['CFF4']['read_caps']
    for point, expected in zip(e10['POINTS'], e10['EXPECTED']):
        beta = Fraction(point)
        if beta in (Fraction(7,4),Fraction(2)):
            path = HERE/'refined-temple-cff4.log'
        else:
            paths = [p for p in sorted(HERE.glob('temple-*-cfb.log'))
                     if any(token in p.name for token in ('1.8','1.9'))]
        inputs = e10['setup'](point)
        if beta in (Fraction(7,4),Fraction(2)):
            caps = read_caps(path)
        else:
            caps = {}
            for candidate in paths:
                for key, cap in read_caps(candidate).items():
                    caps[key] = min(caps.get(key,cap),cap,key=lambda x:x.hi)
        _, _, bound = e10['aggregate'](beta,inputs,caps,inputs[2],inputs[4])
        assert bound == expected, (point,bound,expected)
        print('Archive replay verified:', point, bound)


if __name__ == '__main__':
    count_reference()
    archived_replay()
    magnetic_reconstruction()

"""Reproduce E8 and compare E10, enlarged Rayleigh and purity bounds."""
import ast
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
import json
from pathlib import Path
import runpy

from assemble import I, combine, read_rayleigh

HERE = Path(__file__).resolve().parent
POINTS = ('1.75', '1.8', '1.85', '1.9', '2.0')
EXPECTED = ('0.028139595', '0.054205322', '0.111570508', '0.258012748', None)
CFF4 = runpy.run_path(str(HERE/'assemble-cff4.py'))


def records(path, prefix):
    if path.exists():
        return [line.split() for line in path.read_text().splitlines()
                if line.startswith(prefix)]
    return []


def caps_by_stage():
    result = {}
    for name in ('temple-e10.log', 'refined-temple-e10.log'):
        for _, beta, _, magnetic, stage, *rest in records(HERE/name, 'beta '):
            caps = result.setdefault(stage, {})
            key = Fraction(beta), int(magnetic)
            cap = I(rest[-1])
            assert caps.get(key,cap) == cap, (stage,key)
            caps[key] = cap
    return result


def setup(point):
    beta = Fraction(point)
    if beta in (Fraction(7,4), Fraction(2)):
        trace_paths = [HERE/f'cff2-{tag}.log' for tag in ('refined','columns','q11')]
        if beta == Fraction(7,4):
            trace_paths.append(HERE/'q12-cff3.log')
        ray = [r[beta] for name, divisor in (('rayleigh4.log',2), ('rayleigh8.log',8))
               if beta in (r := read_rayleigh(HERE/name, divisor))]
        direct = ray[0]
        added = correction = I(0)
        if beta == Fraction(7,4):
            direct = read_rayleigh(HERE/'orbits-final-cff3.log',2)[beta]
            added = sum(I(row[-1]) for prefix in ('momentum ', 'charged ')
                        for row in records(HERE/'sectors-cff3.log', prefix))
            correction = (sum(I(row[-1]) for row in
                              records(HERE/'purity-parity8-translations-cff3.log','mixed '))/2).lower()
    else:
        trace_paths = [HERE/f'{tag}-cfb.log' for tag in ('refined','columns','q11','q12')]
        ray = [read_rayleigh(HERE/f'{name}-cfb.log', divisor)[beta]
               for name, divisor in (('rayleigh4',2), ('rayleigh8',8))]
        direct = read_rayleigh(HERE/'orbits-cfb.log',2)[beta]
        path = HERE/f'extras-{point}-cfb.log'
        added_terms = [row for prefix in ('momentum ', 'charged ') for row in records(path,prefix)]
        mixed = records(path,'mixed ')
        assert len(added_terms) == len(mixed) == 2
        assert all(Fraction(row[1]) == beta for row in added_terms + mixed)
        added = sum(I(row[-1]) for row in added_terms)
        correction = (sum(I(row[-1]) for row in mixed)/2).lower()
    return combine(trace_paths)[beta], ray, direct, added, correction


def aggregate(beta, inputs, caps, direct, correction):
    old, ray, _, added, _ = inputs
    traces = {key: list(values) for key, values in old.items()}
    cff3 = CFF4['CFF3']
    if beta == Fraction(7,4):
        cff3['update'](traces,(2,2))
    for magnetic in (0,1):
        sector = traces[(2,2),magnetic,4]
        value = sector[0]
        cap = caps[beta, magnetic]
        assert value.lo <= cap.hi
        sector[0] = type(value)(value.lo,min(value.hi,cap.hi))
    run = cff3['aggregate']
    run.__globals__['BETA'] = beta
    output = StringIO()
    with redirect_stdout(output):
        run(traces,{beta:ray},direct,added,correction)
    text = output.getvalue()
    print(text, end='')
    intervals = {}
    bound = None
    for line in text.splitlines():
        if line.startswith(('(2, 2, 2) Z','(4, 2, 2) Z','(4, 4, 2) Z','(4, 4, 4) Z')):
            torus, values = line.split(' Z ')
            z, p = values.split(' P ')
            intervals[torus] = (ast.literal_eval(z), ast.literal_eval(p.split(' elementary')[0]))
        if line.startswith('FF inputs upper '):
            ceilings = ast.literal_eval(line.removeprefix('FF inputs upper '))
        if line.startswith('FF upper '):
            bound = line.split()[2]
    return intervals, ceilings, bound


def validate_containment(old, new):
    assert old.keys() == new.keys()
    for torus in old:
        for before, after in zip(old[torus], new[torus]):
            l0, h0 = map(Fraction,before)
            l1, h1 = map(Fraction,after)
            assert l0 <= l1 <= h1 <= h0, (torus,before,after)


def main():
    parser = ArgumentParser()
    parser.add_argument('--partial', action='store_true',
                        help='report only completed Temple points')
    args = parser.parse_args()
    mc = json.loads((HERE.parent/'fluxfree-L4'/'analysis_out.json').read_text())
    thresholds = (-I(Fraction(97,98)).log(), I('0.031'), I('0.050'))
    stages = caps_by_stage()
    ray_path = HERE/'rayleigh-e10.log'
    enlarged = read_rayleigh(ray_path,2) if ray_path.exists() else {}
    for point, expected in zip(POINTS, EXPECTED):
        beta = Fraction(point)
        if not all((beta,m) in stages.get('e10-r12',{}) for m in (0,1)):
            if args.partial:
                continue
            raise ValueError(f'Temple E10 incomplete at beta={point}')
        inputs = setup(point)
        _, _, direct, _, correction = inputs
        print('\nPOINT',point,'MC central',mc.get(str(float(beta)),{}).get('central',{}).get('ffT'))
        old_caps = stages['e8-refined']
        old, _, bound = aggregate(beta, inputs, old_caps, direct, correction)
        assert bound == expected, (point,bound,expected)
        e10_caps = {}
        for magnetic in (0,1):
            key = beta, magnetic
            e10_caps[key] = min(old_caps[key],stages['e10-r12'][key],key=lambda x:x.hi)
            print('sector upper E8/E10/selected', magnetic, old_caps[key].fmt(12)[1],
                  stages['e10-r12'][key].fmt(12)[1], e10_caps[key].fmt(12)[1])

        stronger = correction
        for tag in ('purity', 'purity-parallel'):
            mixed = records(HERE/f'{tag}-{point}-e10.log','mixed ')
            if len(mixed) == 2:
                assert {row[2] for row in mixed} == {'0','1'}
                assert all(Fraction(row[1]) == beta for row in mixed)
                lower = (sum(I(row[-1]) for row in mixed)/2).lower()
                stronger = max(stronger,lower,key=lambda x:x.lo)
        better_ray = max(direct,enlarged.get(beta,direct),key=lambda x:x.lo)
        print('Rayleigh log and mixed-pair lower old/new',
              direct.fmt(15)[0],better_ray.fmt(15)[0],
              correction.fmt(15)[0],stronger.fmt(15)[0])
        variants = [('Temple',direct,correction)]
        if better_ray.lo > direct.lo:
            variants.append(('Rayleigh',better_ray,correction))
        if stronger.lo > correction.lo:
            variants.append(('Purezza',direct,stronger))
        if better_ray.lo > direct.lo and stronger.lo > correction.lo:
            variants.append(('Entrambe',better_ray,stronger))
        refined = stages.get('e10-refined', {})
        if all((beta,m) in refined for m in (0,1)):
            refined_caps = {key: min(cap,refined[key],key=lambda x:x.hi)
                            for key,cap in e10_caps.items()}
        else:
            refined_caps = None
        variants = [(label,ray,purity,e10_caps) for label,ray,purity in variants]
        if refined_caps:
            variants.extend((('Coda E12',direct,correction,refined_caps),
                             ('Coda E12 e leve',better_ray,stronger,refined_caps)))
        for label, ray, purity, caps in variants:
            print('\nVARIANT',label)
            new, ceilings, upper = aggregate(beta,inputs,caps,ray,purity)
            validate_containment(old,new)
            print('Containment verified')
            CFF4['sensitivity'](ceilings)
            print('TABLE',point,label,upper,*((
                (threshold-I(upper)).fmt(9)[0] for threshold in thresholds
            ) if upper is not None else ()))
            print('ENDPOINTS',point,label,new['(4, 2, 2)'][1],new['(4, 4, 2)'][1],
                  new['(4, 4, 4)'][1],ceilings['zh'],ceilings['R2'])


if __name__ == '__main__':
    main()

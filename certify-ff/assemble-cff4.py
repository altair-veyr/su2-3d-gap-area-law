"""Reassemble CFF3 with complete-shell Temple caps, retaining earlier bounds."""
from argparse import ArgumentParser
import ast
import json
from fractions import Fraction
from pathlib import Path
import re
import runpy

from assemble import I, combine, read_rayleigh
from check_ff import G, L, capped, exp_upper, ff, log_upper

HERE = Path(__file__).resolve().parent
CFF3 = runpy.run_path(str(HERE/'assemble-cff3.py'))


def read_caps(log):
    records = {}
    pattern = r'beta (\S+) magnetic ([01]) .* upper fourth (\S+)'
    for line in log.read_text().splitlines():
        match = re.fullmatch(pattern,line)
        if match:
            beta,m,cap = match.groups()
            key = Fraction(beta),int(m)
            records[key] = min(records.get(key,I(cap)),I(cap),key=lambda iv:iv.hi)
    return records


def aggregate(beta,data):
    base = [HERE/f'cff2-{tag}.log' for tag in ('refined','columns','q11')]
    addons = [HERE/'q12-cff3.log'] if beta == Fraction(7,4) else []
    traces = combine(base+addons)[beta]
    rayleigh = [read_rayleigh(HERE/name,divisor).get(beta)
                for name,divisor in (('rayleigh4.log',2),('rayleigh8.log',8))]
    rayleigh = [r for r in rayleigh if r is not None]
    if beta == Fraction(3,2):
        rayleigh.insert(0,(I('3.49672417384940')/8).lower())
    added, correction = I(0), I(0)
    direct = rayleigh[0]
    if beta == Fraction(7,4):
        CFF3['update'](traces,(2,2))
        direct = read_rayleigh(HERE/'orbits-final-cff3.log',2)[beta]
        terms = CFF3['read_terms']
        added = sum(terms('sectors-cff3.log',prefix)[0] for prefix in ('momentum','charged'))
        mixed = terms('purity-parity8-translations-cff3.log','mixed ')
        assert len(mixed) == 2 and all(x.lo > 0 for x in mixed)
        correction = (sum(mixed)/2).lower()
    if data:
        for m in (0,1):
            sector = traces[(2,2),m,4]
            old = sector[0]
            cap = data[beta,m]
            assert old.lo <= cap.hi
            sector[0] = type(old)(old.lo,min(old.hi,cap.hi))
            print('input containment',beta,m,old.fmt(12),sector[0].fmt(12),flush=True)
    import contextlib
    from io import StringIO

    run = CFF3['aggregate']
    run.__globals__['BETA'] = beta
    out = StringIO()
    with contextlib.redirect_stdout(out):
        run(traces,{beta:rayleigh},direct,added,correction)
    values = {}
    for line in out.getvalue().splitlines():
        print(line)
        if line.startswith(('(2, 2, 2) Z','(4, 2, 2) Z','(4, 4, 2) Z','(4, 4, 4) Z')):
            z,p = line.split(' Z ')[1].split(' P ')
            values[line.split(' Z ')[0]] = (ast.literal_eval(z),
                                           ast.literal_eval(p.split(' elementary')[0]))
        if line.startswith('FF inputs upper '):
            ceilings = ast.literal_eval(line.removeprefix('FF inputs upper '))
    return values,ceilings


def sensitivity(ceilings):
    print('Sensitivity with counterfactual zero ceilings')
    for zero in ((),('zh',),('R2',),('zh','R2'),('yh','zh','R2')):
        values = {k:I(0 if k in zero else v) for k,v in ceilings.items()}
        remainder = (8*log_upper(1+values['R2'])).fmt(9)[1]
        z, r2 = values['zh'], values['r2']
        a = G(z,r2,'a')
        gy = G(values['yh'],values['r1'],'gy')
        rb = capped(2*r2**2*exp_upper(gy))
        vb = ((1+rb**2)*exp_upper(2*z+a+2*L(values['r3']))-1).fmt(9)[1]
        try:
            upper = ff(*values.values()).fmt(9)[1]
        except ValueError as exc:
            upper = f'outside domain ({exc})'
        print(zero,'FF upper',upper,'v_b upper',vb,'R2 contribution upper',remainder)


def main():
    parser = ArgumentParser()
    parser.add_argument('--caps',nargs='*',type=Path,default=[HERE/'temple-cff4.log',HERE/'refined-temple-cff4.log'])
    parser.add_argument('--beta',nargs='+',type=Fraction,default=[Fraction(7,4),Fraction(3,2),Fraction(2)])
    args = parser.parse_args()
    caps = {}
    for path in args.caps:
        for key,cap in read_caps(path).items():
            caps[key] = min(caps.get(key,cap),cap,key=lambda iv:iv.hi)
    mc = json.loads((HERE.parent/'fluxfree-L4'/'analysis_out.json').read_text())
    for beta in args.beta:
        reference = mc[str(float(beta))]['central']
        print('\nMonte Carlo central (numerical)',{key:reference[key] for key in ('zh','r2','R2','ffT')})
        print('\nInherited endpoints')
        old,baseline = aggregate(beta,{})
        if (beta,0) in caps and (beta,1) in caps:
            print('\nCFF4 endpoints')
            new,ceilings = aggregate(beta,caps)
            for torus in old:
                for before,after in zip(old[torus],new[torus]):
                    assert Fraction(before[0]) <= Fraction(after[0]) <= Fraction(after[1]) <= Fraction(before[1]), (
                        torus,before,after)
            print('Containment verified for all ordinary and projected intervals')
            sensitivity(ceilings)
        elif beta == 2:
            ceilings = baseline
            sensitivity(ceilings)
        else:
            raise ValueError(f'missing CFF4 Temple caps at beta={beta}')


if __name__ == '__main__':
    main()

"""Combine independent time readings and propagate certified FF inputs."""
from argparse import ArgumentParser
import ast
from fractions import Fraction
import json
from pathlib import Path
import re

from check_ff import capped, exp_upper, ff, log_upper
from cff2 import I, Interval, Rectangle, eta, ratio, sandwich
import numpy as np


HERE = Path(__file__).resolve().parent
TORI = ((2,2,2),(4,2,2),(4,4,2),(4,4,4))
READINGS = (
    ((0,(1,2),(2,2),2),),
    ((0,(1,2),(2,2),4),(1,(2,0),(2,4),2)),
    ((1,(2,0),(2,4),4),),
    (),
)


def upper_min(*values):
    return min((v.upper() for v in values),key=lambda v:v.hi)


def lower_max(*values):
    return max((v.lower() for v in values),key=lambda v:v.lo)


def bracket(lo,hi):
    assert lo.lo <= hi.hi
    return Interval(lo.lo,hi.hi)


def load_traces(path):
    data = {}
    for line in path.read_text().splitlines():
        if line.startswith("beta "):
            beta = Fraction(line.split()[-1])
            data[beta] = {}
        if not line.startswith("("):
            continue
        lead, values = line.split("[",1)
        shape,m,t = re.fullmatch(r"(\(\d, \d\)) (\d) (\d) ",lead).groups()
        sectors = ast.literal_eval("["+values.split(" total")[0])
        data[beta][ast.literal_eval(shape),int(m),int(t)] = [
            bracket(I(a),I(b)) for a,b in sectors]
    return data


def charge44(beta, path):
    # The published sector lines use round-trippable repr of already
    # inflated binary64 values. The relative spatial correction is common.
    assert beta == Fraction(3,2)
    raw = {}
    for line in path.read_text().splitlines():
        if line.startswith("sector "):
            _, c, payload = line.split(" ",2)
            payload = re.sub(r"np\.float64\(([^()]*)\)",r"\1",payload)
            raw[int(c)] = sum(I(Fraction(float(x))) for x in ast.literal_eval(payload))
    assert set(raw) == set(range(4))
    return ((upper_min(raw[1],raw[2])+raw[3])/(1-eta(beta))**64).upper()


def rayleigh44(beta,m):
    # The vacuum plus fundamental plaquettes is a variational subspace.
    rect = Rectangle((4,4),beta,m)
    states = [("plaq",0,0,0,0,0)]+[("plaq",0,p,1,4,0) for p in range(16)]
    r = np.array([I(1)]+[(ratio(1,beta)**4).sqrt()]*16,dtype=object)
    H = sandwich(rect.matrix(states),r)
    v = np.array([I(1)]+[I(Fraction(a.lo+a.hi,2*10**48)) for a in H[0,1:]],dtype=object)
    return (((v@H@v)/(v@v)/(1+eta(beta))**16)**4).lower()


def purity_deficit(z0,zd):
    p = (2*zd/z0**2-1).lower()
    return capped(1-p.sqrt()) if p.lo > 0 else I(1)


def odd_mass(data, index, time, axis, magnetic):
    """Enclose (Z[m e_time] - Z[m e_time+e_axis])/2 from either time reading."""
    values = []
    first = magnetic << time
    second = first | (1 << axis)
    for clock,(j,k),shape,t in READINGS[index]:
        total = I(0)
        for bg in (0,1):
            sectors = data[shape,bg,t]
            for c,sector in enumerate(sectors):
                def sign(bits):
                    if (bits>>clock)&1 != bg:
                        return 0
                    return (-1)**(((bits>>j)&1)*(c>>1)+((bits>>k)&1)*(c&1))
                total += (sign(first)-sign(second))*sector/2
        values.append(total)
    return upper_min(*values)


def z_budget(vals, threshold):
    """Sufficient ceiling on zhat with the other upper endpoints fixed."""
    def passes(z):
        try:
            return ff(vals[0],vals[1],z,*vals[3:]).hi <= threshold.lo
        except ValueError:
            return False

    if not passes(I(0)):
        return None
    low, high = 0, 1_000_000
    while low+1 < high:
        n = (high+low)//2
        if passes(I(Fraction(n,1_000_000))):
            low = n
        else:
            high = n
    return I(Fraction(low,1_000_000)).fmt(6)[0]


def calculate(beta,data,control,rayleigh_logs):
    zlo,zhi,plo,phi = [],[],[],[]
    rho, rho_lower = [],[]
    for readings in READINGS[:-1]:
        zero, projected, weights = [],[],[]
        for time,(j,k),shape,t in readings:
            a,b = (data[shape,m,t] for m in (0,1))
            p = (a[0]+b[0])/2
            projected.append(p)
            zero.append(sum(a))
            num = [None]*3
            # A temporal electric insertion indexed by k measures f_j.
            num[time],num[j],num[k] = (a[0]-b[0])/2,(a[2]+b[2])/2,(a[1]+b[1])/2
            weights.append([x/p for x in num])
        zlo.append(lower_max(*zero))
        zhi.append(upper_min(*zero))
        plo.append(lower_max(*projected))
        phi.append(upper_min(*projected))
        rho.append([upper_min(*(capped(read[i]) for read in weights)) for i in range(3)])
        rho_lower.append([lower_max(I(0),*(read[i] for read in weights)) for i in range(3)])
    zlo.append(rayleigh44(beta,0))
    plo.append(((zlo[-1]+rayleigh44(beta,1))/2).lower())
    zhi.append((zhi[-1]**2).upper())
    phi.append(zhi[-1])
    for i in (1,2,3):
        zhi[i] = upper_min(zhi[i],zhi[i-1]**2)
    for normalized_log in rayleigh_logs[beta]:
        zlo[3] = lower_max(zlo[3], I(1)/exp_upper(-normalized_log))
    if beta == Fraction(3,2):
        zhi[3] = upper_min(zhi[3], exp_upper(I("0.441969999048109439")))
    # Each twist has an elementary deficit bounded either using a transverse
    # time charge trace or the purity of that same transverse transfer.
    delta = [[I(1)]*3 for _ in TORI]
    for i,readings in enumerate(READINGS[:-1]):
        for time,(j,k),shape,t in readings:
            a,b = (data[shape,m,t] for m in (0,1))
            for axis,mask in ((j,2),(k,1)):
                delta[i][axis] = upper_min(delta[i][axis],capped(2*(a[mask]+a[3])/zlo[i]))
            delta[i][time] = upper_min(delta[i][time],capped(1-sum(b)/zhi[i]))
    delta[0] = [upper_min(*delta[0],purity_deficit(zhi[0],zlo[1]))]*3
    transverse = purity_deficit(zhi[1],zlo[2])
    delta[1][0] = upper_min(delta[1][0],transverse)
    delta[1][2] = delta[1][1] = upper_min(delta[1][1],delta[1][2],transverse)
    transverse = purity_deficit(zhi[2],zlo[3])
    delta[2][0] = delta[2][1] = upper_min(delta[2][0],delta[2][1],transverse)
    delta[2][2] = upper_min(delta[2][2],capped(delta[1][2]**2*zhi[1]**2/(2*zlo[2])))
    # Same transfer on 422 and 442, time along axis 1. Each charged
    # projector at fixed magnetic bit is a positive subspace.
    for axis in (0,2):
        a,b = [odd_mass(data,1,1,axis,m) for m in (0,1)]
        assert a.hi >= 0 and b.hi >= 0
        delta[2][axis] = upper_min(delta[2][axis],capped(2*a*a/zlo[2]))
        rho[2][axis] = upper_min(rho[2][axis],capped((a*a+b*b)/(2*plo[2])))
    delta[2][0] = delta[2][1] = upper_min(delta[2][0],delta[2][1])
    odd_422 = odd_mass(data,1,1,0,0)
    # The unnormalized odd traces square, once per transverse time
    # direction. This cancels the intermediate Z(442) exactly.
    upper444 = upper_min(capped(delta[2][0]**2*zhi[2]**2/(2*zlo[3])),
                         capped(2*odd_422**4/zlo[3]))
    delta[3] = [upper444]*3
    if beta == Fraction(3,2):
        delta[3] = [upper_min(delta[3][0],capped(2*charge44(beta,control)/zlo[3]))]*3

    for i in range(4):
        plo[i] = lower_max(plo[i],zlo[i]*(1-sum(delta[i])/2))
        phi[i] = upper_min(phi[i],zhi[i])
        if i < 3:
            rho[i] = [upper_min(r,capped(zhi[i]/plo[i]-1)) for r in rho[i]]
    # Doubling the time i gives P' <= ((A_0)^2+(A_1)^2)/2.
    # Since A_{0,1}=P(1±rho_i), the bound uses the projected purity.
    for index in range(3):
        phi[index+1] = upper_min(phi[index+1],
                                 phi[index]**2*(1+rho[index][index]**2))
    for index in reversed(range(3)):
        projected_mass = (plo[index+1]/(1+rho[index][index]**2)).lower()
        plo[index] = lower_max(plo[index],projected_mass.sqrt())
    R = (zhi[3]/plo[3]-1).upper()
    if sum(delta[3]).hi < I(2).lo:
        R = upper_min(R,I(1)/(1-sum(delta[3])/2)-1)
    defects = [log_upper(phi[i]**2/plo[i+1]) for i in range(3)]
    weights = [rho[0][0],rho[1][1],rho[2][2],rho[2][0],rho[1][0]]
    print("beta",beta)
    for i in range(4):
        print(TORI[i],"Z",bracket(zlo[i],zhi[i]).fmt(9),"P",bracket(plo[i],phi[i]).fmt(9),
              "elementary deficit upper",[d.fmt(9)[1] for d in delta[i]])
        print("twist ratios lower", {
            mask:lower_max(I(0),1-sum(delta[i][axis] for axis in range(3) if mask>>axis&1)).fmt(9)[0]
            for mask in range(1,8)})
    vals = (*defects,*weights,R)
    weights_lower = [rho_lower[0][0],rho_lower[1][1],rho_lower[2][2],
                     rho_lower[2][0],rho_lower[1][0]]
    defects_lower = [lower_max(-log_upper(phi[i+1]/plo[i]**2),
                              -log_upper(1+rho[i][i]**2)) for i in range(3)]
    lower = (*defects_lower,*weights_lower,lower_max(I(0),zlo[3]/phi[3]-1))
    inputs = ("xh","yh","zh","r0","r1","r2","r3","r4","R2")
    print("FF inputs lower",dict(zip(inputs,(v.fmt(9)[0] for v in lower))))
    print("FF inputs upper",dict(zip(inputs,(v.fmt(9)[1] for v in vals))))
    r_term = (8*log_upper(1+R)).upper()
    print("R term upper",r_term.fmt(9)[1])
    v = ((1+weights[2]**2)*exp_upper(defects[2])-1).upper()
    print("first v upper",v.fmt(9)[1])
    print("zh target with other ceilings fixed",[z_budget(vals,I(d)) for d in ("0.031","0.050")])
    try:
        bound = ff(*vals)
    except ValueError as exc:
        print("Outside certified FF domain",exc)
    else:
        print("FF upper",bound.fmt(9)[1],"margins",
              [(I(d)-bound).fmt(9)[0] for d in ("0.031","0.050")])


def read_rayleigh(path, divisor):
    records = {}
    for line in path.read_text().splitlines():
        if line.startswith("beta="):
            fields = line.split()
            assert fields[-3] == "large_lo"
            records[Fraction(fields[0].split("=")[1])] = (I(fields[-2])/divisor).lower()
    return records


def combine(logs):
    merged = {}
    for path in logs:
        for beta, data in load_traces(path).items():
            known = merged.setdefault(beta,{})
            for key, result in data.items():
                if key in known:
                    known[key] = [bracket(lower_max(a,b),upper_min(a,b))
                                  for a,b in zip(known[key],result)]
                else:
                    known[key] = result
    return merged


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("control", type=Path)
    parser.add_argument("mc", type=Path)
    parser.add_argument("rayleigh8", type=Path)
    parser.add_argument("rayleigh4", type=Path)
    parser.add_argument("traces", type=Path, nargs="+")
    args = parser.parse_args()
    rayleigh_logs = {Fraction(3,2):[(I("3.49672417384940")/8).lower()]}
    for path, divisor in ((args.rayleigh8,8),(args.rayleigh4,2)):
        for beta, value in read_rayleigh(path,divisor).items():
            rayleigh_logs.setdefault(beta,[]).append(value)
    mc_data = json.loads(args.mc.read_text())
    for beta,data in sorted(combine(args.traces).items()):
        if len(data) != 8:
            continue
        calculate(beta,data,args.control,rayleigh_logs)
        record = mc_data[str(float(beta))]
        for key in ("xh","yh","zh","r0","r1","r2","r3","r4","R2","ffT"):
            print(key,record["central"][key],end="  ")
        print()

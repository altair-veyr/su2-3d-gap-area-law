"""CFF2/CFF3/CFF4 aggregation with E10 caps and all normalized twist traces."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import re

from assemble import (I, READINGS, TORI, bracket, charge44, combine, lower_max,
                      odd_mass, purity_deficit, rayleigh44, read_rayleigh, upper_min)
from check_ff import capped, exp_upper, ff, log_upper

HERE = Path(__file__).resolve().parent
CF = HERE.parent / "certify-ff"
RUNS = HERE / "runs"


def signed_traces(data, index, zlo, zhi, delta):
    """Intersect all time readings with the ordinary and deficit bounds."""
    result = [bracket(zlo, zhi).fmt(15)]
    for mask in range(1, 8):
        lows = [I(0), zlo*(1-sum(delta[k] for k in range(3) if mask >> k & 1))]
        highs = [zhi]
        for clock, (j, k), shape, t in READINGS[index]:
            sectors = data[shape, (mask >> clock) & 1, t]
            signed = sum((-1)**(((mask >> j & 1)*(charge >> 1))
                                + ((mask >> k & 1)*(charge & 1)))*sector
                         for charge, sector in enumerate(sectors))
            lows.append(signed)
            highs.append(signed)
        result.append(bracket(lower_max(*lows), upper_min(*highs)).fmt(15))
    return result


def calculate(beta, data, rayleigh_logs, direct_log, added_z, correction):
    zlo,zhi,plo,phi = [],[],[],[]
    rho = []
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
    zlo.append(rayleigh44(beta,0))
    plo.append(((zlo[-1]+rayleigh44(beta,1))/2).lower())
    zhi.append((zhi[-1]**2).upper())
    phi.append(zhi[-1])
    for i in (1,2,3):
        zhi[i] = upper_min(zhi[i],zhi[i-1]**2)
    zlo[3] = lower_max(zlo[3], I(1)/exp_upper(-direct_log)+added_z)
    for normalized_log in rayleigh_logs:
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
        delta[3] = [upper_min(delta[3][0],capped(2*charge44(beta,CF / "ordinary44-sectors.log")/zlo[3]))]*3

    for i in range(4):
        plo[i] = lower_max(plo[i],zlo[i]*(1-sum(delta[i])/2))
        phi[i] = upper_min(phi[i],zhi[i])
        if i < 3:
            rho[i] = [upper_min(r,capped(zhi[i]/plo[i]-1)) for r in rho[i]]
    # Doubling the time i gives P' <= ((A_0)^2+(A_1)^2)/2.
    # Since A_{0,1}=P(1±rho_i), the bound uses the projected purity.
    for index in range(3):
        phi[index+1] = upper_min(phi[index+1],
                                 phi[index]**2*(1+rho[index][index]**2)-(correction if index==1 else I(0)))
    for index in reversed(range(3)):
        projected_mass = ((plo[index+1]+(correction if index==1 else I(0)))/(1+rho[index][index]**2)).lower()
        plo[index] = lower_max(plo[index],projected_mass.sqrt())
    R = (zhi[3]/plo[3]-1).upper()
    if sum(delta[3]).hi < I(2).lo:
        R = upper_min(R,I(1)/(1-sum(delta[3])/2)-1)
    defects = [log_upper(phi[i]**2/plo[i+1]) for i in range(3)]
    weights = [rho[0][0],rho[1][1],rho[2][2],rho[2][0],rho[1][0]]
    # The average of all eight twists improves the ordinary upper endpoint.
    for i in range(4):
        remaining = (1-sum(delta[i])/2).lower()
        if remaining.lo > 0:
            zhi[i] = upper_min(zhi[i], phi[i]/remaining)
    signed = [signed_traces(data, i, zlo[i], zhi[i], delta[i]) for i in range(4)]
    result = {
        "beta": str(beta),
        "traces": [
            {"P": bracket(plo[i], phi[i]).fmt(15), "Z": signed[i]}
            for i in range(4)
        ],
        "r_upper": [v.fmt(15)[1] for v in weights],
        "odd_422_upper": odd_422.fmt(15)[1],
        "R2_upper": R.fmt(15)[1],
        "x_y_z_upper": [v.fmt(15)[1] for v in defects],
    }
    try:
        result["FF_upper"] = ff(*defects, *weights, R).fmt(12)[1]
    except ValueError as exc:
        result["FF_domain"] = str(exc)
    return result


def caps():
    pattern = re.compile(r"beta (\S+) magnetic ([01]) (\S+) .* upper fourth (\S+)")
    records = {}
    for marker in sorted(RUNS.glob("temple-*-e10.log.ok")):
        for line in marker.with_suffix("").read_text().splitlines():
            match = pattern.fullmatch(line)
            if match:
                beta, m, stage, value = match.groups()
                key = Fraction(beta), int(m), stage
                records[key] = upper_min(records.get(key, I(value)), I(value))
    return records


def lower_terms(path, beta):
    if not path.with_suffix(".log.ok").is_file():
        raise FileNotFoundError(f"Incomplete input {path}")
    values = {}
    for line in path.read_text().splitlines():
        label, *fields = line.split()
        if label in ("momentum", "charged", "mixed"):
            assert Fraction(fields[0]) == beta
            key = (label, *fields[1:-1])
            assert key not in values
            values[key] = I(fields[-1])
    return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("point", nargs="+")
    args = parser.parse_args()
    temple = caps()
    for point in args.point:
        beta = Fraction(point)
        run = RUNS / point
        files = [run / f"{tag}.log" for tag in ("refined", "columns", "q11", "q12")]
        if not all(path.with_suffix(".log.ok").is_file() for path in files):
            raise FileNotFoundError(f"Incomplete traces at beta={point}")
        data = combine(files)[beta]
        for magnetic in (0, 1):
            sector = data[(2, 2), magnetic, 4]
            stages = ("e8-refined", "e10-r12", "e10-refined")
            improved = upper_min(sector[0], *(temple[beta, magnetic, stage] for stage in stages))
            sector[0] = bracket(sector[0].lower(), improved)
        ray = [read_rayleigh(run / f"{name}.log", divisor)[beta]
               for name, divisor in (("rayleigh4", 2), ("rayleigh8", 8))]
        if beta == Fraction(3, 2):
            ray.append((I("3.49672417384940")/8).lower())
        direct = read_rayleigh(run / "rayleigh-e10.log", 2)[beta]
        extras = lower_terms(run / "sectors.log", beta)
        mixed = lower_terms(run / "purity-e10.log", beta)
        assert set(extras) == {("momentum",), ("charged",)}
        assert set(mixed) == {("mixed", "0"), ("mixed", "1")}
        result = calculate(beta, data, ray, direct, sum(extras.values()), sum(mixed.values())/2)
        result["temple_refined_upper"] = [
            temple[beta, m, "e10-refined"].fmt(15)[1] for m in (0, 1)
        ]
        result["mixed_lower"] = [mixed["mixed", str(m)].fmt(15)[0] for m in (0, 1)]
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()

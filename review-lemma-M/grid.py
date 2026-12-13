"""Audit all binary endpoints with rational Bessel series and directed decimal log."""
from fractions import Fraction as Q
from decimal import Decimal as D, getcontext
from pathlib import Path
import math
import json
import sys
root = Path(__file__).resolve().parents[1]/'lemma-M'
sys.path.insert(0,str(root/'lib'))
from bessel import r_ratio
from ivl import from_frac_pair
getcontext().prec = 55
raw = {}
points = {}
scale = 10**45


def log_bound(x, lower):
    v = D(x.numerator)/D(x.denominator)
    return Q(v.next_minus().ln().next_minus() if lower else v.next_plus().ln().next_plus())


for k in range(290,371):
    beta = Q(k,200)
    data = json.loads((root/f'out/cert2_{k}_200.json').read_text())
    assert Q(data['beta']) == beta
    c = t = Q(1)
    for j in range(1,32):
        t *= (beta/2)**2/(j*(j+1))
        c += t
    lo = Q(int(c*scale),scale)
    hi = Q(int((c+t)*scale)+1,scale)  # remaining sum < last included term
    points[k] = (lo,hi,data)
    for key in ('F','G','Y4_0','Y4_1'):
        raw[k,key] = [log_bound(Q(v)*u**48,i==0) for i,(v,u) in
                      enumerate(zip(data[key],(lo,hi)))]
    # Check the possibly rounded pre-fsum products against exact upper coefficients.
    weights = [(n+1)*from_frac_pair(r_ratio(n,beta)) for n in range(11)]
    sup = math.nextafter(math.fsum((n+1)*w.hi for n,w in enumerate(weights)),math.inf)
    assert Q(sup) >= sum((n+1)**2*r_ratio(n,beta)[1] for n in range(11))

for f,g in [('F','G'),('Y4_0','Y4_1')]:
    good = []
    margins = []
    for a in range(291,369):
        b = a+1
        left = max(200*(raw[a,f][0]-raw[z,f][1])/(a-z) for z in range(max(290,a-8),a))
        right = min(200*(raw[c,g][1]-raw[b,g][0])/(c-b) for c in range(b+1,min(370,b+8)+1))
        if left > right:
            good.append(a)
        if 300 <= a < 360:
            margins.append(left-right)
    assert good == list(range(291,368 if f=='F' else 369))
    print(f,g,'cells',len(good),'endpoints /200',good[0],good[-1]+1,
          'band margin >=',int(min(margins)*10**6)/10**6)

for a in range(300,360):
    lo,_,da = points[a]
    _,hi,db = points[a+1]
    F = Q(db['F'][1])
    deficit = 1-Q(db['G'][0])/F
    cap = max(Q(da['F'][1]),F*(hi/lo)**48)*deficit/2
    print(a,'/200 Q0 <=',math.ceil(cap*10**9)/10**9,'1-rho <=',math.ceil(deficit*10**9)/10**9)

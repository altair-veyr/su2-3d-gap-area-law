import setup3,json,sys
from fractions import Fraction as Q
from chain import log_up
from ivl import I
def finish(a,b):
    s=json.load(open(a))
    r=json.load(open(b))
    assert s['beta']==r['beta'] and r['L']==6
    U,T=[Q(s[i]['Z_hi']) for i in '01']
    mu=Q(r['mu_lo'])
    H=(U**2+T**2)/2
    loss=2*log_up(H/mu**3)
    print(a,b,'H',I(H).fmt(12),'e3',I(loss).fmt(12),
          'passes',loss<=Q(67,1000),'e3_floor_for_this_mu',I(-2*log_up(mu**3/((Q(s['0']['Z_lo'])**2+Q(s['1']['Z_lo'])**2)/2))).fmt(12))
if __name__=='__main__': finish(*sys.argv[1:])

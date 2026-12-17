"""Directed bounds. Run from repository root with -B and no -O."""
from run import HERE,S,Q,sys,json,Path
import setup3, fourbyfour as fb
from lattice import Torus
from bessel import c0
from chain import log_up,log_dn,up,dn
from math import ceil,floor
nodes=[1800,1810,1827,1855,1882,1907,1930,1951,1970,1986,2000]
limit=Q('0.067')
def read(path,b):
    s=json.loads(path.read_text())
    assert Q(s['beta'])==b
    return s

def H(out,i):
    b=Q(i,1000)
    if i in (1800,1810,2000):
        p,r={1800:('plus18.json','ray18.json'),1810:('plus181.json','ray181.json'),2000:('out_beta2/ref.json','ray6.json')}[i]
        s=read(S/p,b)
        ray=read(S/r,b)
    else:
        folder=out/str(i)
        assert (folder/'complete').is_file()
        s=read(folder/'ref.json',b)
        ray=read(folder/'ray6.json',b)
        assert (s['P'],s['R'],s['N'],s['states'],ray['degree'])==(8,16,11,142177,6)
    assert ray['L']==6 and ray['mu_lo']>0
    z=[Q(s[m]['Z_hi']) for m in '01']
    assert min(z)>0
    h=sum(x*x for x in z)/2
    return h,2*log_up(h)-6*log_dn(Q(ray['mu_lo']))

def edge(h,b,c,mid):
    fb.T=Torus(6,6)
    fb.BETA=b
    den=Q(fb.denominator(list(map(Q,mid['gamma'])),False).hi)
    assert den>0 and mid['num_lo']>0
    slope=Q(mid['slope'][int(b<c)])
    assert 0<Q(mid['slope'][0])<=Q(mid['slope'][1])
    rawN=log_dn(Q(mid['num_lo']))+72*log_dn(dn(c0(c)[0]))+c*slope*log_dn(b/c)
    # 2 log Hraw + 6 log Draw - 6 log Nraw
    return 2*log_up(h)+432*log_up(up(c0(b)[1]))+6*log_up(den)-6*rawN

def show(x,rounding=ceil):
    return str(rounding(x*10**12))+'e-12'

def collect(out):
    data={}
    for i in nodes:
        try:
            data[i]=H(out,i)
            print('node',i,'e3 <=',show(data[i][1]))
        except (FileNotFoundError,AssertionError) as err:
            print('missing/invalid',i,err)
    good=True
    for i,j in zip(nodes,nodes[1:]):
        if not {i,j}<=data.keys():
            print('OPEN',i,j)
            good=False
            continue
        c=Q(i+j,2000)
        mid=read(HERE/'mid1805.json' if i==1800 else out/str(i)/'mid.json',c)
        assert mid['L']==6 and mid['degree']==(5 if i==1800 else 6)
        a,b=[edge(data[k][0],Q(k,1000),c,mid) for k in (i,j)]
        e=max(a,b)
        ok=e<=limit
        print('PASS' if ok else 'OPEN',i,j,'edges <=',show(a),show(b),'margin >=',show(limit-e,floor))
        good &= ok
    print('COVERED' if good else 'INCOMPLETE')
    return good
if __name__=='__main__':
    if sys.argv[1]=='jobs':
        for i,j in zip(nodes[1:],nodes[2:]):
            print(f'osa11_{i}|../cells-to-2/run.py OUT {i} {j}')
    else:
        sys.exit(int(not collect(Path(sys.argv[1]))))

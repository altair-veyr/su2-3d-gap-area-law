"""Collect shell moments concurrently with the R=10 run. No bound until merge."""
from slice3 import *
def merge(oldpath,collpath,output):
    old=json.load(open(oldpath))
    data=json.load(open(collpath))
    assert all(data[k]==old[k] for k in ('P','R','beta','N'))
    b=Q(data['beta'])
    rho=I(data['rho_hi'])
    alpha=from_frac_pair(r_ratio(1,b))**12
    for m in '01':
        prev=old[m]
        assert prev['mu']==data[m]['mu']
        mass=I(data[m]['mass_hi'])
        tail=rho*I(prev['tail_hi'])+(1-rho)*alpha*mass
        var=I(prev['var_hi'])-I(prev['tail_hi'])+tail
        prev.update(var_hi=var.hi,tail_hi=tail.hi)
        for k in ['lambdaN_hi','Z_hi','excitedN_hi','nu_hi']: prev.pop(k)
    old.update(extra_E12=data['extra_E12'],rho_hi=rho.hi,source=oldpath,collection=collpath)
    with open(output,'w') as f: json.dump(old,f,indent=2)
if __name__=='__main__':
    if sys.argv[1]=='collect':
        result=run(Q(sys.argv[2]),8,10,extra='collect')
        with open(sys.argv[3],'w') as f: json.dump(result,f,indent=2)
    else: merge(*sys.argv[1:])

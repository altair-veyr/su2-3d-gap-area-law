"""Independent scalar cross-check and planning scenario."""
from collect import *
from decimal import Decimal as D, localcontext
def dec(x):
    x=Q(x)
    return D(x.numerator)/D(x.denominator)
def check():
    mid=read(HERE/'mid1805.json',Q('1.805'))
    with localcontext() as ctx:
        ctx.prec=60
        c=Q('1.805')
        for i in [1800,1810]:
            h,e=H(None,i)
            b=Q(i,1000)
            z=edge(h,b,c,mid)
            # Directly exponentiate the raw tangent and renormalise
            n=dec(mid['num_lo'])*dec(dn(c0(c)[0]))**72
            n*=dec(b/c)**(dec(c)*dec(mid['slope'][int(b<c)]))
            den=dec(fb.denominator(list(map(Q,mid['gamma'])),False).hi)
            mu=n/dec(up(c0(b)[1]))**72/den
            v=2*(dec(h)/mu**3).ln()
            assert 0<=dec(z)-v<D('1e-25')
            print(i,'edge decimal',v)
    print('scenario only: endpoints, width, assumed worst e, affordable width rounded down (1/1000)')
    def forecast(i):
        if i<=1810 or i==2000: return H(None,i)[1]
        return Q('0.055112')*Q(i,2000)**16
    for i,j in zip(nodes,nodes[1:]):
        x=max(forecast(i),forecast(j))
        w=max(k for k in range(50) if x+42*Q(k,1000)**2<=limit)
        assert j-i<=w
        print(i,j,j-i,show(x),w)
if __name__=='__main__': check()

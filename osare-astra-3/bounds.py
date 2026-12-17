"""Exact rational inequalities for propagation and flux."""
from fractions import Fraction as Q
from math import factorial
from runpy import run_path
r=run_path("band-grid-2/ff-referee-grid.py")
up,show,exp,lo,hi=[r[k] for k in ('_ceil_q','ceil9','exp_up','log_lo','log_up')]
def test(label,v,s):
    print(label,show(v),'<',s)
    assert v<Q(s)
def F(x):
    v=up((exp(x)-1)**2/2)
    assert v<1
    return hi(1/(1-v))
def step(x):
    a=F(x)
    b=F(2*x+a)
    c=F(4*x+2*a+b)
    return c,4*a+2*b+c

test("Delta4 from Delta2",step(Q('.05'))[1],'.0449')
z=Q('.075')
d=z
for i in range(12):
    print("n,z,Delta <=",4*2**i,show(z),show(d))
    assert exp(d)-1<Q(".13")
    if d<Q('.05'):
        break
    z,d=step(z)
assert d<Q('.05')
print('gap >',r['_floor_q'](lo(Q(500,147))/(16*2**i)*1000000)//1,'/ 1000000')
test('theta4',Q('12.9')*Q('.0449'),'.58')
test('theta8',Q('12.9')*step(Q('.0449'))[0],'.274')
A=Q('.001615')
D=Q('.01655')
t=Q('.58')
u=Q('.274')
R=A*t**2
E=D*t**2
d4=(Q('.0449')+E)/8
q=Q('.00028')
B=Q('.0173')
w=(exp(5*d4)-1)**4
test('delta4',d4,'.00631')
test('z20',w,'.00000106')
test('base',2*(R**2+2*w/(1-2*w)),'.000004844')
assert B*q==Q('.000004844')
assert 2*t**2<1 and t**68<q and u**26<q**4
C=17*B+A**34/2
H=C**4*exp(136*E)
test('C',C,'.295')
test('H',H,'.017')
test('step',Q(1,4)*(A**13+2*H/(1-2*H*q**4)),'.00865')
assert B/2==Q('.00865')
assert t**32<q and R**2<q
test('large columns',(32*B+Q(1,2)*A**16)*exp(64*E),'1')
test('short columns',(8*B+R**2/(2*q))*exp(16*E),'1')
assert (exp(4*d4)-1)**4<q
print('sigma >',lo(1/q)*10**6//64,'/ 1000000')
# Independent base and induction with only geometric tails, no imported functions
def e(x):
    assert 0<x<1
    return sum(x**k/factorial(k) for k in range(10))+2*x**10/factorial(10)
w=(e(5*d4)-1)**4
assert 2*(R**2+2*w/(1-2*w))<B*q
h=C**4*e(136*E)
assert A**13+2*h/(1-2*h*q**4)<2*B
assert e(Q('.125')*8-Q('.001'))**8*e(Q('.1277')*64-Q('.999')*8)<1/q
print('independent inequalities OK')

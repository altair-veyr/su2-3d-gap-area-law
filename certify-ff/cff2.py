"""Centre-sector trace bounds for rectangular slices of width two."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache

from trace22 import I, Interval, SpatialInterval, c0, eta, exp, nonnegative_upper, ratio
from certify import N, S, fuse, geometric, sandwich, trace
import numpy as np


@cache
def character(n):
    if n == 0:
        return (1,)
    if n == 1:
        return (0, 2)
    a, b = character(n-1), character(n-2)
    return tuple((2*a[k-1] if k else 0) - (b[k] if k < len(b) else 0)
                 for k in range(n+1))


@cache
def crossed(a, b):
    # Haar class coordinate x: E[x^(2l)(1-x²)^k] from Beta(1/2,3/2).
    def moment(p, k):
        value = Fraction(1)
        for j in range(k):
            value *= Fraction(2*j+3, 2*j+4)
        result = 0
        for l in range(0, p+1, 2):
            result += character(p)[l]*value
            value *= Fraction(l+1, 2*k+l+4)
        return result

    # chi_j(1-2u), with u=(1-x²)(1-y²)(1-v²), v uniform on [-1,1].
    moments = []
    uniform = Fraction(1)
    for k in range(N+1):
        moments.append(moment(a,k)*moment(b,k)*uniform)
        uniform *= Fraction(2*k+2, 2*k+3)
    prev, curr = [], [1]
    result = []
    for _ in range(N+1):
        result.append(I(sum(c*m for c, m in zip(curr, moments))))
        nxt = [0]*(len(curr)+1)
        for k, coeff in enumerate(curr):
            nxt[k] += 2*coeff
            nxt[k+1] -= 4*coeff
        for k, coeff in enumerate(prev):
            nxt[k] -= coeff
        prev, curr = curr, nxt
    return result


class Rectangle(SpatialInterval):
    def __init__(self, lengths, beta, magnetic):
        super().__init__(lengths[0]*lengths[1], beta)
        self.lengths = lengths
        self.magnetic = magnetic

    @cache
    def absolute_entry(self, kind, a, b, region=0, seam_inside=False):
        n = self.size
        m = self.magnetic
        A = self.area
        if kind == "strip":
            u, v = self.powers(region), self.powers(A-region)
            return sum((-1)**(m*(i if seam_inside else j))*u[i]*v[j]
                       for i in range(n) for j in fuse(i,a,n) if j in fuse(i,b,n))
        if kind == "crossed":
            return sum((-1)**(m*j)*(j+1)*p*val for j,(p,val) in
                       enumerate(zip(self.powers(A), crossed(a,b))))

        def insert(i, label):
            return sum(self.c[j] for j in fuse(i,label,n))/(i+1)

        if kind == "mixed":
            return sum((-1)**(m*i)*p*insert(i,a)
                       for i,p in enumerate(self.powers(A-1)) if i in fuse(i,b,n))
        if kind == "plaq":
            return sum((-1)**(m*i)*p*insert(i,a)*insert(i,b)
                       for i,p in enumerate(self.powers(A-2)))
        assert kind == "same"
        return sum((-1)**(m*i)*p*sum(self.c[k] for j in fuse(i,a,n) for k in fuse(j,b,n))/(i+1)
                   for i,p in enumerate(self.powers(A-1)))

    def pair(self, row, col):
        ki, di, pi, a, _, _ = row
        kj, dj, pj, b, _, _ = col
        if ki == kj == "wind":
            if di != dj:
                return self.absolute_entry("crossed", a, b)
            count = self.lengths[1-di]
            distance = (pj-pi) % count
            return self.absolute_entry("strip", a, b, distance*self.lengths[di],
                                       (-pi) % count < distance)
        if ki == "wind":
            return self.pair(col, row)
        sign = (-1)**(self.magnetic*((a if pi == 0 else 0)
                                     + (b if kj != "wind" and pj == 0 else 0)))
        kind = "mixed" if kj == "wind" else ("same" if pi == pj else "plaq")
        return sign*self.absolute_entry(kind, a, b)

    def matrix(self, block):
        return np.array([[self.pair(row, col) for col in block] for row in block], dtype=object)


def states(lengths, cutoff):
    result = [("plaq", 0, 0, 0, 0, 0)]
    for n in range(1, cutoff+1):
        result.extend(("plaq", 0, p, n, 4, 0) for p in range(lengths[0]*lengths[1]))
        for axis in range(2):
            result.extend(("wind", axis, p, n, lengths[axis], (n % 2) << axis)
                          for p in range(lengths[1-axis]))
    return result


@cache
def electric_moments(lengths, beta, t, cutoff, tilt=1):
    """Exact interval row contraction; row entries retain winding parity."""
    width, height = lengths
    assert width == 2 and height in (2,4)
    q = cutoff+1
    weights = [(n+1)*ratio(n,beta)**t for n in range(q)]
    tilted = [w*tilt**n for n,w in enumerate(weights)]
    rows = [np.full((q*q,q*q), I(0), dtype=object) for _ in range(2)]

    @cache
    def singlets(u,v,a,b):
        lower = max(abs(u-v),abs(a-b))
        upper = min(u+v,a+b)
        return 0 if (u+v+a+b)%2 or upper < lower else 1+(upper-lower)//2

    for i in range(q*q):
        u,v = divmod(i,q)
        for j in range(i,q*q):
            x,y = divmod(j,q)
            if (u+v+x+y)%2:
                continue
            sums = [I(0),I(0)]
            for a in range(q):
                for b in range(q):
                    count = singlets(u,x,a,b)*singlets(v,y,a,b)
                    if count:
                        sums[a%2] += count*tilted[a]*tilted[b]
            for p in range(2):
                rows[p][i,j] = sums[p]*tilted[x]*tilted[y]
                rows[p][j,i] = sums[p]*tilted[u]*tilted[v]
    even, odd = rows
    if height == 4:
        even, odd = even@even + odd@odd, even@odd + odd@even
    edge_tail = geometric(beta,q,3,t)
    links = 2*width*height
    tail = (links*edge_tail*(sum((n+1)**2*w for n,w in enumerate(weights))+edge_tail)**(links-1)).upper()
    out = []
    for c in range(4):
        parity = c >> 1
        a,b = (odd,even) if c&1 else (even,odd)
        selected = [(i//q+i%q)%2 == parity for i in range(q*q)]
        terms = sum((a[i,j]*a[j,i]+b[i,j]*b[j,i]
                     for i in range(q*q) if selected[i] for j in range(q*q)))
        if c&1:
            terms = sum((2*a[i,j]*b[j,i]
                         for i in range(q*q) if selected[i] for j in range(q*q)))
        out.append(terms)
    # A shared remainder for sectors, which can be assigned to any sector.
    return out, tail


def block_bounds(lengths, beta, m, cap, q, shell=False, refine=False, columns=False, energy_cutoff=10):
    A = lengths[0]*lengths[1]
    chosen = states(lengths,cap)
    spatial = Rectangle
    if shell:
        from shell4 import ShellRectangle, shell_states
        chosen = shell_states(lengths,cap)
        spatial = ShellRectangle
    eps = eta(beta)
    space = spatial(lengths,beta,m)
    second = spatial(lengths,2*beta,m)
    scale = (c0(2*beta)/c0(beta)**2*(1+eps)**2/(1-eta(2*beta)))**A
    r = ratio(1,beta)
    assert r.lo >= I(beta/6).hi
    assert 2*ratio(2,beta).hi <= r.lo  # r_n <= (r_2/r_1)^(n-1) r_1 by Turán.
    alt = {}
    for t in (2,3,4):
        full, tail = electric_moments(lengths,beta,t,q)
        moment = Rectangle(lengths,t*beta,m)
        mag = sum((-1)**(m*n)*a for n,a in enumerate(moment.powers(A)))
        mag *= ((1+eps)**t*c0(t*beta)/c0(beta)**t/(1-eta(t*beta)))**A
        alt[t] = full, tail, mag
    results = {2:[],4:[]}
    if shell:
        from magnetic_tail import tail_data
        magnetic = {t:tail_data(lengths,beta,t,q,energy_cutoff) for t in alt}
    for c in range(4):
        block = [s for s in chosen if s[-1] == c]
        prefix = {t:sum(((n+1)*ratio(n,beta)**t)**le for _,_,_,n,le,_ in block)
                  for t in alt}
        tails = [(mag*(full[c]+tail-prefix[t])).upper()
                 for t,(full,tail,mag) in alt.items()]
        # A magnetic marginal upper bound on the full moment would need an
        # exact lower subtraction for compressed rows. Use its refined tail
        # only if the physical prefix is supplied.
        if shell:
            tails = [min(u,magnetic[t][c],key=lambda value:value.hi)
                     for t,u in zip(alt,tails)]
        c2,c3,c4 = tails
        c4 = min(c4,(c2*c2).upper(),key=lambda value:value.hi)
        # Minimum omitted sum of doubled spins per sector. Even lattice implies even E.
        e_min = (4,4,6,6)[c] if lengths[1] == 4 else 4
        if shell:
            e_min = 6
        # c3^(1/3) with integer bisection on the interval grid.
        left, right = 0, max(S,c3.hi)
        while left < right:
            trial = (left+right)//2
            if trial**3 >= c3.hi*S*S:
                right = trial
            else:
                left = trial+1
        cube_root = Interval(left,left)
        c4 = min(c4,(cube_root*c3).upper(),key=lambda value:value.hi)
        cmax = min(cube_root,c4.sqrt().sqrt().upper(),
                   ((exp(beta)/c0(beta)*(1+eps))**A*r**e_min).upper(),
                   key=lambda a:a.hi)
        if block:
            roots = np.array([(ratio(n,beta)**le).sqrt() for _,_,_,n,le,_ in block], dtype=object)
            W = space.matrix(block)
            H = sandwich(W,roots)
            H2 = H@H
            V = sandwich(second.matrix(block)*scale-W@W,roots)
            d = r**e_min
            y = nonnegative_upper(d*trace(V))
            hy = nonnegative_upper(d*sum((H*V.T).flat))
            h2y = nonnegative_upper(d*sum((H2*V.T).flat))
            known_fourth = I(0)
            if columns and shell and lengths == (2,2) and c == 0:
                from shell4 import vacuum_shell6
                columns6 = np.array([
                    [root*sum(a*b*space.evaluate(tuple(sorted(u+v)))
                              for a,u in space.terms(state) for b,v in expr)
                     for expr in vacuum_shell6()]
                    for state,root in zip(block,roots)
                ],dtype=object)
                gram = columns6@columns6.T
                weight = r**4*ratio(2,beta)
                Y6 = gram*weight
                Vres = V-gram
                # On E>=8, Yres <= r^8 Vres in Loewner order.
                y = min(y,nonnegative_upper(trace(Y6)+r**8*trace(Vres)),
                        key=lambda v:v.hi)
                hy = min(hy,nonnegative_upper(sum((H*(Y6+Vres*r**8).T).flat)),
                         key=lambda v:v.hi)
                h2y = min(h2y,nonnegative_upper(sum((H2*(Y6+Vres*r**8).T).flat)),
                          key=lambda v:v.hi)
                known_fourth = (4*sum((H2*Y6.T).flat)+2*sum((Y6*Y6.T).flat)).lower()
            if refine and shell and lengths == (2,2) and c == 0:
                from shell4 import vacuum_shell6
                def square(val):
                    return val*val if val.lo*val.hi >= 0 else Interval(0,(val*val).hi)
                coeffs = [sum(factor*space.evaluate(tuple(sorted(strands)))
                              for factor,strands in expr) for expr in vacuum_shell6()]
                b0 = nonnegative_upper(r**8*V[0,0]+(r**4*ratio(2,beta)-r**8)*sum(map(square,coeffs)))
                diagonal = [nonnegative_upper(d*V[i,i]) for i in range(1,len(block))]
                def projected_bound(K):
                    return nonnegative_upper(K[0,0]*b0 +
                        2*sum(K[0,i].abs_upper()*(b0*v).sqrt()
                              for i,v in enumerate(diagonal,1)) +
                        d*sum((K[1:,1:]*V[1:,1:].T).flat))
                y = min(y,(b0+sum(diagonal)).upper(),key=lambda value:value.hi)
                hy = min(hy,projected_bound(H),key=lambda value:value.hi)
                h2y = min(h2y,projected_bound(H2),key=lambda value:value.hi)
            f2 = sum(v**2 if v.lo*v.hi >= 0 else Interval(0,(v*v).hi) for v in H.flat)
            f4 = sum(v**2 if v.lo*v.hi >= 0 else Interval(0,(v*v).hi) for v in H2.flat)
        else:
            y = hy = h2y = f2 = f4 = known_fourth = I(0)
        for t, finite, extra in ((2,f2,2*y+c2),
                                  (4,f4,4*h2y+2*y*y+4*cmax*hy+4*cmax*cmax*y+c4)):
            lo = ((finite+(known_fourth if t==4 else I(0)))/(1+eps)**(t*A)).lower()
            hi = ((finite+extra)/(1-eps)**(t*A)).upper()
            results[t].append(Interval(lo.lo,hi.hi))
    return results


def main():
    parser = ArgumentParser()
    parser.add_argument("beta", nargs="+", type=Fraction)
    parser.add_argument("--shell", action="store_true")
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--columns", action="store_true")
    parser.add_argument("--electric-cutoff", type=int, default=8, choices=range(6,13))
    parser.add_argument("--energy-cutoff", type=int, default=10, choices=(8,10,12))
    args = parser.parse_args()
    for beta in args.beta:
        print("beta", beta, flush=True)
        for lengths in ((2,2),(2,4)):
            for m in (0,1):
                blocks = block_bounds(lengths,beta,m,2 if args.shell else 6,
                                      args.electric_cutoff,args.shell,args.refine,
                                      args.columns,args.energy_cutoff)
                for t, sectors in blocks.items():
                    print(lengths,m,t,[s.fmt(12) for s in sectors],
                          "total",sum(sectors).fmt(12),flush=True)


if __name__ == "__main__":
    main()

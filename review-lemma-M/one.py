"""One-site spatial slice, physical transfer on conjugation invariants."""
import numpy as np
from scipy.special import eval_gegenbauer, eval_legendre, iv, roots_chebyu, roots_legendre
from scipy.spatial.transform import Rotation


def continuous(cut, order):
    x, w = roots_chebyu(order)
    w *= 2/np.pi
    t, wt = roots_legendre(order)
    s = np.sqrt(1-x*x)
    measure = w[:,None,None]*w[None,:,None]*wt[None,None,:]/2
    action = 1-2*(s[:,None,None]*s[None,:,None])**2*(1-t*t)
    weight = (measure*np.exp(2*action)).ravel()
    sectors = []
    for ex, ey in [(0,0),(1,0),(0,1),(1,1)]:
        basis = []
        for n in range(ex,cut+1,2):
            for m in range(ey,cut+1-n,2):
                for l in range(min(n,m)+1):
                    def radial(k):
                        r = s**l*eval_gegenbauer(k-l,l+1,x)
                        return r/np.sqrt(w @ (r*r))
                    v = radial(n)[:,None,None]*radial(m)[None,:,None]
                    v = v*np.sqrt(2*l+1)*eval_legendre(l,t)
                    basis.append(v.ravel()*np.sqrt(iv(n+1,2)*iv(m+1,2))/iv(1,2))
        v = np.array(basis)
        matrix = (v*weight) @ v.T
        sectors.append(np.sum((matrix@matrix)**2))
    a,b,c,d = sectors
    return 4*(a*d-b*c)/sum(sectors)**2


def discrete():
    rot = Rotation.create_group('I')
    q = rot.as_quat()
    g = np.concatenate((q,-q))
    conjugates = np.concatenate((
        np.einsum('rij,gj->rgi',rot.as_matrix(),g[:,:3]),
        np.broadcast_to(g[:,3:],(60,120,1))),axis=2)
    perm = np.argmax(conjugates @ g.T,axis=-1)
    orbit = np.full((120,120),-1)
    reps = []
    for a,b in np.ndindex(120,120):
        if orbit[a,b] < 0:
            orbit[perm[:,a],perm[:,b]] = len(reps)
            reps.append((a,b))
    a,b = np.array(reps).T
    spatial = np.exp(2*(1-2*np.sum(np.cross(g[a,:3],g[b,:3])**2,axis=1)))
    kernel = np.exp(2*(g@g.T))/120
    mat = np.array([np.bincount(orbit.ravel(),weights=(kernel[i,:,None]*kernel[j]).ravel())
                    for i,j in reps])*spatial[:,None]
    square = mat@mat
    fourth = square@square
    anti = (np.arange(120)+60)%120
    def trace(i,j):
        return fourth[np.arange(len(reps)),orbit[i,j]].sum()
    z = trace(a,b)
    bits = np.array([trace(a,b),trace(anti[a],b),trace(a,anti[b]),trace(anti[a],anti[b])])
    sectors = np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]) @ bits / 4
    alt = 4*(sectors[0]*sectors[3]-sectors[1]*sectors[2])/z**2
    print("2I flux comparison",alt)
    return trace(anti[a],anti[b])/z-trace(anti[a],b)*trace(a,anti[b])/z**2


for cut, order in [(8,16),(10,18),(12,20)]:
    print('SU2',cut,order,continuous(cut,order))
print('2I',discrete())

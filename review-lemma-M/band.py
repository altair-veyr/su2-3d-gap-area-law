"""Expanded-ensemble SU(2) Metropolis. Independent chains, alternating twist heat bath."""
import numpy as np
from scipy.special import expit

rng = np.random.default_rng(88214)
shape = (2, 2, 4)
sites = np.arange(16).reshape(shape)
forward = [np.roll(sites, -1, axis=d).ravel() for d in range(3)]
back = [np.argsort(f) for f in forward]
xyz = np.indices(shape).reshape(3, -1)
parity = xyz.sum(axis=0) % 2
nc = 64
beta = np.repeat([1.5, 1.8], nc)[:, None]
u = np.zeros((3, 16, len(beta), 4))
u[..., 0] = 1
conj = np.array([1, -1, -1, -1])
sign = np.ones((3, 3, 16, len(beta)))
stack = np.flatnonzero((xyz[0] == 0) & (xyz[1] == 0))


def mul(a, b):
    w,x,y,z = a.transpose(2,0,1)
    v,i,j,k = b.transpose(2,0,1)
    return np.stack((w*v-x*i-y*j-z*k,w*i+x*v+y*k-z*j,
                     w*j+y*v+z*i-x*k,w*k+z*v+x*j-y*i),axis=-1)


samples = []
for sweep in range(1800):
    for d in range(3):
        for p in (0, 1):
            s = np.flatnonzero(parity == p)
            h = np.zeros_like(u[d,s])
            for j in range(3):
                if j == d:
                    continue
                t = back[j][s]
                a = mul(mul(u[j,s],u[d,forward[j][s]]),u[j,forward[d][s]]*conj)
                b = mul(mul(u[j,t]*conj,u[d,t]),u[j,forward[d][t]])
                h += a*sign[d,j,s,:,None] + b*sign[d,j,t,:,None]
            old = u[d,s]
            step = rng.normal(size=old.shape)
            step[...,0] += 2
            step /= np.linalg.norm(step,axis=-1,keepdims=True)
            new = mul(step,old)
            accept = np.log(rng.random(old.shape[:-1])) < ((new-old)*h).sum(-1)*beta.T
            u[d,s] = np.where(accept[...,None],new,old)
    s = stack
    left = mul(u[0,s],u[1,forward[0][s]])
    right = mul(u[1,s],u[0,forward[1][s]])
    prob = expit(-2*beta.ravel()*(left*right).sum(axis=(0,2)))
    twist = np.where(rng.random(len(beta)) < prob,-1,1)
    sign[0,1,s] = twist
    sign[1,0,s] = twist
    if sweep >= 300:
        samples.append(prob)
p = np.mean(samples,axis=0).reshape(2,nc)
for b, row in zip((1.5,1.8),p):
    mean = row.mean()
    print(b,'rho',mean/(1-mean),'chain SE',row.std(ddof=1)/np.sqrt(nc)/(1-mean)**2)

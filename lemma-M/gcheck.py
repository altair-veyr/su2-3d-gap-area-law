"""G-check: A0*A3 - A1*A2 (equivalent to Z[110]Z[000]-Z[100]Z[010] up to factor 4) for m=0,1, with truncation comparison. [N]"""
import sys, pickle, numpy as np
def load(f): return pickle.load(open(f,'rb'))
D=load(sys.argv[1]); D2=load(sys.argv[2]) if len(sys.argv)>2 else None
be=D['betas']
for t in [int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else (2,4,8):
  for m in (0,1):
    A=D['A'][:,:,m,t]
    g=np.log(A[:,0]*A[:,3])-np.log(A[:,1]*A[:,2])
    s=f"t={t} m={m}: log(A0A3/(A1A2)) at beta "
    for b in (1.0,1.5,2.0,2.5,3.0,3.5,4.0):
        i=np.argmin(abs(be-b));
        s+=f"{b}:{g[i]:+.4f} "
        if D2 is not None:
            A2=D2['A'][:,:,m,t]; g2=np.log(A2[i,0]*A2[i,3])-np.log(A2[i,1]*A2[i,2]); s+=f"({g2-g[i]:+.0e}) "
    neg=be[g<0]
    print(s, ' first beta with G<0:', neg[0] if len(neg) else None)

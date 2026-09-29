# 113: ||K^m|| for larger m and a wider diagonal-weight family (u1 AND u2 weights), float IND.
# python wknp_pow.py R1 k ref mlist  e.g. 30 1 B 4,5,6
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
from wknp_ops import *
R1=float(sys.argv[1]); k=int(sys.argv[2]); ref=sys.argv[3]; ms=[int(a) for a in sys.argv[4].split(',')]
th=1j*(np.sqrt(1+4j*nu*k*Om)-1)/(2*nu); ell=1/th.imag; lam=2*np.pi/(k*Om)
L=min(300., max(3*ell, 25*lam, 20.)); hx=max(L/320, min(lam/14, 1.0))
Y=max(15., 4*np.sqrt(4*nu*(R1+L))); hy0=min(0.25, max(0.1, 0.1*np.sqrt(8/k)))
t0=time.time(); g=Grid(R1,L,hx,Y,44,hy0); Ko=Kop(g,k,ref); out=dict(R1=R1,k=k,ref=ref)
for m in ms: out[f'K{m}']=Ko.norm(m,tol=1e-3)
x1=g.X1.ravel()/R1; x2=g.X2.ravel()/R1; best=(9e9,)
for al in (-0.5,0.0,0.5):
    for be in (-0.5,0.0,0.5):
        for t in (1.,3.,9.):
            Ko.set_w(x1**al,t*x2**be); v=Ko.norm(1,tol=1e-3)
            if v<best[0]: best=(v,al,be,t)
out['DKD_wide']=best; out['sec']=round(time.time()-t0,1); print(json.dumps(out))

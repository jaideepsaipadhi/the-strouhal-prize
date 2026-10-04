# 113: where does the top singular vector of K live?  x-profile of |u|^2 (input) and |Ku|^2 (output); float IND
import sys, numpy as np, json
sys.path.insert(0, __file__.rsplit('/',1)[0])
from wknp_ops import *
R1=float(sys.argv[1]); k=int(sys.argv[2])
lam=2*np.pi/(k*Om); L=300.; g=Grid(R1,L,max(L/320,min(lam/14,1.0)),max(15.,4*np.sqrt(4*nu*(R1+L))),44,0.25)
Ko=Kop(g,k,'B'); op=Ko.op(1); n=Ko.n
AhA=sla.LinearOperator((n,n),matvec=lambda x: op.rmatvec(op.matvec(x)),dtype=complex)
w,v=sla.eigsh(AhA,k=1,which='LA',tol=1e-4,ncv=12); v=v[:,0]; Kv=op.matvec(v)
def prof(z):
    a=np.abs(z[:g.n1]).reshape(g.nx-1,g.ny)**2; b=np.abs(z[g.n1:]).reshape(g.nx,g.ny-1)**2
    return a.sum(1),b.sum(1)
for nm,z in (('in',v),('out',Kv)):
    a,b=prof(z); ca=np.cumsum(a)/a.sum() if a.sum()>0 else a; cb=np.cumsum(b)/b.sum()
    tot=a.sum()+b.sum()
    print(nm,'u1 share %.2f'%(a.sum()/tot),'x50/x90 u1: %.1f %.1f'%(g.xf[np.searchsorted(ca,.5)]-R1,g.xf[np.searchsorted(ca,.9)]-R1),
          'u2: %.1f %.1f'%(g.xc[np.searchsorted(cb,.5)]-R1,g.xc[np.searchsorted(cb,.9)]-R1))
print('norm',np.sqrt(w[0]))

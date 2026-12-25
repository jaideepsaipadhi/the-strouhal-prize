"""908: k=0 residual of an outer solution for test fields supported in 48<r<RT (several RT), spaces refined in r or in angle"""
import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
from outres2 import refine,lowmats,ETA
from scipy.linalg import cholesky_banded,cho_solve_banded
G,c=load2(sys.argv[1])
for w in sys.argv[2]:
    H,cf=(G,c) if w=='s' else refine(G,c,w,log=lambda *a:0);r=H.residual(cf,[np.zeros(H.nx)]*(H.K+1),[np.zeros(H.ns)]*(H.K+1));H.U=H.V=H.W=None;kl,K_,M_=lowmats(H,0,[0]);del M_;gr=np.exp(np.array([H.tk[0][i+PD+1] for i in range(H.NRk[0])]));o=[];r=r[:H.off[1]].real;a=2*H.nx
    for RT in (100,300,1e3,3e3,1e4,3e4,1e5,1e6):
        n=int(np.searchsorted(gr,RT))*H.nx;ab=(ETA*K_[:,a:n]).copy()
        for d in range(1,kl+1): ab[d,max(0,n-a-d):]=0
        x=cho_solve_banded((cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False),True),r[a:n],check_finite=False);o.append('%g:%.1e'%(RT,(2*(x*r[a:n]).sum())**.5));del ab
    print('k=0 residual (%s) for test fields in r<RT: '%{'s':'same space','r':'refined in r','x':'refined in angle'}[w]+'  '.join(o),flush=True)

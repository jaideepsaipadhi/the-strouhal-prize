"""908: remove grid-scale vorticity ripples of the mean flow outside the wake: keep om_0 for eta = th sqrt(r) < E0, cut it off smoothly by E1, and recompute psi_0 from it (min |om(psi) - zeta om_0|, psi and psi_r at r=48 kept).  usage: clean0.py TAGin TAGout"""
import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
from outres2 import lowmats
from scipy.linalg import cholesky_banded,cho_solve_banded
E0,E1=[float(v) for v in os.environ.get('CUT','3.6,5').split(',')]
def clean(G,c):
    k=0;a=G.get(c,0).ravel().copy();u,v,o=G.ev(0,G.get(c,0));eta=G.th*np.sqrt(G.r);z=np.clip((eta-E0)/(E1-E0),0,1);ze=1-z**4*(35-84*z+70*z**2-20*z**3);RA,RB=[float(v) for v in os.environ.get('CUTR','600,1200').split(',')];q=np.clip((np.log(G.r)-np.log(RA))/np.log(RB/RA),0,1);sr=q**4*(35-84*q+70*q**2-20*q**3);ze=1-(1-ze)*sr;kl,K_,M_=lowmats(G,0,[0]);del M_
    n0=G.nr[0]*G.nx;nx=G.nx;L=G.nr[0]-1;D=K_[:,:n0].copy();p=G.inflow()*float(D[0,-40*nx:].max());q=np.arange(nx)      # pin psi_rho = psi_rhorho = 0 outside the wake on the last circle
    for l,m,v in ((L,L,p),(L-1,L-1,p),(L-2,L-2,2*p),(L,L-2,-p),(L-1,L-2,-p)): D[(l-m)*nx,m*nx+q]+=v
    mu=np.zeros(n0);mu[-6*nx:]=.1*D[0,-6*nx:].max();D[0]+=mu                                                   # hold the last lines near the computed solution (harmonic functions living at the far end are otherwise free)
    f=G.adj(0,0*u,0*u,nu*(ze*o)*G.dA[:len(u)]).real.ravel();b=2*nx;ab=D[:,b:].copy()
    for d in range(1,kl+1): ab[d,n0-b-d:]=0
    # move known lines 0,1 to the right-hand side
    f=f+mu*a.real;r=f[b:].copy()
    for j in range(b): i=np.arange(b,min(n0,j+kl+1));r[i-b]-=D[i-j,j]*a[j].real
    x=cho_solve_banded((cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False),True),r,check_finite=False);c=c.copy();c[b:n0]=x;return c
if __name__=='__main__':
    G,c=load2(sys.argv[1]);c1=clean(G,c);print('change in psi_0 %.1e'%abs(c1-c).max());z=dict(np.load('/tmp/w908/base_%s.npz'%sys.argv[1]));z['c']=c1;np.savez('/tmp/w908/base_%s.npz'%sys.argv[2],**z)

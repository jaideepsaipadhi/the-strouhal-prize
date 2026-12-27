"""908: the residual F(ubar) of the glued orbit itself (interior g6 orbit, outer solution, blended on [44.2,47.8]) in the dual norm, on one spline test space over 1<r<RM that passes freely through the interface, net swirl included.
 Complements orbres_loc.py (all |m|<=272 for r<48) and blend.py.    env g6 + ORB BASE RMAX ; KT NXI HS HMAX HR RM"""
import os,sys;_src=open('certres4.py').read();sys.path.insert(0,'../a894');sys.path.insert(0,'.');os.environ['PD']='5';os.environ['NQ']=os.environ.get('NQQ','6')
from common import *
import osg2
from osg2 import *
from outres2 import lowmats
from gmode import Modes
from scipy.linalg import cholesky_banded,cho_solve_banded
exec(_src[_src.index("CT=np.complex128"):_src.index("nc=CL['nend'];")].replace("KX=8;KB=8;","KX=8;KB=int(os.environ.get('KBR','11'));"));exec(_src[_src.index("from scipy.linalg.blas import dsbmv"):_src.index("CO=[np.load")]);exec(_src[_src.index("CO=[np.load"):_src.index("g=lambda f,k:(f[k]")])
KX=KB;U,dw_=orbit_total(U);Om=Om+dw_                                            # corrections of the orbit (gsolve.py with ORBIT=1), explicit steady wake
g=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]));rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(2,G.NR-2)]));ED=[1,3,10,30,44,52,60,100,150,200,300,400,500]+[v for v in (600,850,950,1300,1900,3000,1e4,3e4,1e5,3e5,1e6,3e6) if v<RM]+[RM];tot=[];pr=0;sw=0
for k in range(KT+1):
    fr=np.zeros((nq,ns),complex);ft=fr.copy()
    for l in range(-KB,KB+1):
        h=k-l
        if abs(h)<=KB: fr-=g(U[2],l)*g(U[1],h);ft+=g(U[2],l)*g(U[0],h)
    if k: fr+=1j*k*Om*U[0,k];ft+=1j*k*Om*U[1,k]
    q=G.adj(k,fr*G.dA*2,ft*G.dA*2,nu*U[2,k]*G.dA*2).ravel();r_=q[2*G.nx:(G.NRk[k]-2)*G.nx];s=cho_solve_banded((fac[k],True),r_,check_finite=False);e=(r_.conj()*s).real*(2 if k else 1);tot.append(e.sum());pr=pr+e.reshape(-1,G.nx).sum(1)
    if k%2: sw+=2*abs((q[:2*G.nx].sum()-BO[k][0]@r_)/BO[k][1]**.5)**2
print('|F(ubar)|_Z\' on the whole exterior: %.2e ; by harmonic '%(sum(tot)+sw)**.5+' '.join('%.1e'%v**.5 for v in tot)+' ; swirl %.1e ; by r '%sw**.5+' '.join('%g:%.1e'%(p,max(pr[(rl>=p)&(rl<q)].sum(),0)**.5) for p,q in zip(ED,ED[1:])))

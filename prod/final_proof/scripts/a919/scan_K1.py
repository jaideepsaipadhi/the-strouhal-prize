# smallest K1 such that the block of the harmonics K1 < k <= KM is positive at all points (scaled by its diagonal), and the maximal strain
import sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a919')
import numpy as np,flow2,point2
from form2 import harmonic
F=flow2.orbit()
def KM(r): return 30 if r<1.1 else 28 if r<1.3 else 25 if r<1.5 else 21 if r<2.3 else 18 if r<3.4 else 16 if r<5.5 else 15 if r<9.5 else 13 if r<400 else 8
for r0 in (1.0,1.1,1.2,1.35,1.5,1.7,2,2.5,3,4,5,7,10,14,20,30,48,70,100,119,125,180,260,400,700,1100,3000):
    K=KM(r0);w=8/r0**.5 if r0>30 else 0;edges=np.linspace(0,np.pi,9) if r0<30 else np.r_[0,.3,.6,1.,2.,4.,8.]*2/r0**.5;edges=edges[edges<=np.pi+1e-9];res=[];smax=0
    Cs=[]
    for a,b in zip(edges[:-1],edges[1:]):
        c=point2.Cell(F,np.log(r0),np.log(r0)+.02,a,b,nq=3,ns=14);C,_=point2.matrix(c,K);Cs.append(C[:,:5,:,:5])
        q=c.r**-2.;S=c.S;import form2
        T=form2.timefunctions(17,40);hrr=(q[:,None]*(S[2,0]-S[1,0]))@T;hrq=(q[:,None]*(S[1,1]-S[0,1]))@T;hqq=(q[:,None]*(S[0,2]+S[1,0]))@T;smax=max(smax,np.sqrt(hrq**2+((hqq-hrr)/2)**2).max())
    C=np.concatenate(Cs);out=[]
    for K1 in range(0,min(K,24)):
        h=np.arange(2*K1+1,2*K+1);B=C[:,:,h][:,:,:,:,h].reshape(len(C),5*len(h),-1);d=np.sqrt(abs(np.einsum('qii->qi',B)));w=np.linalg.eigvalsh(B/d[:,:,None]/d[:,None]);out.append(w[:,0].min())
    k0=next((k for k,v in enumerate(out) if v>0),None);print('r %6g KM %d  max|S| %.3g  smallest K1 with positive block: %s   min eig for K1=%s: %s'%(r0,K,smax,k0,k0,' '.join('%.3f'%v for v in out[k0:k0+5]) if k0 is not None else ''))

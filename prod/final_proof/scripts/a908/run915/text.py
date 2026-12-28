import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
import cell3
R=float(sys.argv[1]);n0=int(sys.argv[2]);rk,thg,A=setup(3,E_('RA',1),E_('RB',1));j=int(np.argmin(abs(np.log(rk/R))));th=thg[j][n0:n0+2];o=cell3.schur
def sch(F,n,CE=None): A.lastF=F.copy();return o(F,n,CE)
cell3.schur=sch;t=time.time();c=A.strip(rk[j],rk[j+1],th,K1F(rk[j+1]))[0];nF=A.nfun;q=slice(-A.nf,-A.nf+nF);D=1/np.sqrt(2*A.fun.beta)
F=A.lastF;Nf=-F[q,q];S=c[q,q];b=A.fun.beta**.5;print('r=%.4g th %.4g-%.4g H=%d'%(rk[j],*th,A.H),'%.1fs'%(time.time()-t),'price',A.price);o_=np.argsort(-np.diag(Nf)*b*b)[:6];print('   largest i',o_,' beta (f C^-1 f - G^T G^-1 G) before the interior is eliminated',(b*b*np.diag(Nf))[o_],' after',(b*b*np.diag(-S))[o_]);np.save('/tmp/w915/text_%d.npy'%A.H,b[:,None]*Nf*b)

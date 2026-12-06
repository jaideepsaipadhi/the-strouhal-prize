# 786: left phase vector of the Schur map: power iteration on Psi'^T (psi_adj) from E's left 0.9574 vector (Y part)
import numpy as np, sys
sys.argv=['x']; import cpladj as A, floqc as F
mu=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy'); k=np.argmin(abs(mu-0.9574))
w=F.unpackY(W[:2*F.nY,k].real); w/=np.linalg.norm(w)
Yd=np.load('/tmp/ydot1.npy')
for it in range(int(sys.argv[1]) if len(sys.argv)>1 else 4):
  u=A.psi_adj(w,NP=16,tol=1e-8,verbose=False); lam=np.real(np.vdot(w,u)); r=np.linalg.norm(u-lam*w)
  w=u/np.linalg.norm(u); c=abs(np.vdot(w,Yd))/np.linalg.norm(Yd)
  print('it %d  Rayleigh %.5f  |Psi^T w - lam w| %.3e  cos(w,ydot)=%.3e'%(it,lam,r,c),flush=True); np.save('/tmp/wphase.npy',w)

# 761: does the Picard-closed Schur map Psi keep the time shift?  Psi(ydot) vs ydot (m>=1 blocks), and vs a random control.
import numpy as np, sys; sys.argv=['x']
import cpladj as A
Yd=np.load(''+__import__('os').environ.get('YD','/tmp/ydot0.npy')+''); Yfull=Yd.copy(); import os
if os.environ.get('KEEP0')!='1': Yd[:,0]=0
y=A.psi_fwd(Yfull if os.environ.get('KEEP0')=='1' else Yd,NP=16,tol=1e-8,verbose=True); y[:,0]=0; Yd=Yd.copy(); Yd[:,0]=0
d=y-Yd; c=abs(np.vdot(y.ravel(),Yd.ravel()))/np.linalg.norm(y)/np.linalg.norm(Yd)
print('|Psi ydot|/|ydot| %.4f  |Psi ydot - ydot|/|ydot| %.4f  cos %.4f'%(np.linalg.norm(y)/np.linalg.norm(Yd),np.linalg.norm(d)/np.linalg.norm(Yd),c))
for m in (1,2,3,4,6,10): print('  m=%d ratio %.4f  rel diff %.4f'%(m,np.linalg.norm(y[:,m])/np.linalg.norm(Yd[:,m]),np.linalg.norm(d[:,m])/np.linalg.norm(Yd[:,m])))
np.save('/tmp/psi_ydot.npy',y)

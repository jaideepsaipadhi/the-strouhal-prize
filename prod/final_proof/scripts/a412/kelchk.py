# 777b: Kelvin edge swirl from the coupled exterior (GK) vs the orbit's exact u_theta(R) along the phase mode
import numpy as np, sys, os
exec(open('m0chk.py').read().split("Fs=[")[0])
os.environ['INLINE']='1'; os.environ['M0BLK']='1'; import floqc as F
F.DC.tables(F.NT,F.NT); Y0=Ys[0]
c=dict(z0=np.zeros(F.N),emg=np.zeros(2*F.NST),GK=np.zeros(F.NT),F=np.zeros((F.NST,len(F.M.r))),Qtab=np.zeros((F.NT,F.NM),complex))
for p in range(int(os.environ.get('NP','12'))):
  F.DIAG.clear(); y,c=F.Efwd(Y0,c)
  uK=c['GK']/(2*np.pi*48.0); uT=np.array([ut0(Ys[n])[-1] for n in range(F.NT)])
  print('period %d: |uK-uT|/|uT| = %.4f   mean uK %.3e mean uT %.3e  corr %.4f'%(p,np.linalg.norm(uK-uT)/np.linalg.norm(uT),uK.mean(),uT.mean(),np.corrcoef(uK,uT)[0,1]),flush=True)

D=np.array(F.DIAG); np.savez('/tmp/kelchk.npz',D=D,uK=uK,uT=uT)
c1=np.vdot(uT,uK)/np.vdot(uT,uT); print('best scale uK = %.4f uT ; residual after scaling %.4f'%(c1,np.linalg.norm(uK-c1*uT)/np.linalg.norm(uT)))

# 598: ||Psi^k x||_G / ||x||_G, k=1..4, x = G-weakest direction of I-Psi from the k=16 Krylov space (phase projected)
import numpy as np, runpy, sys
sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
x=g['x']; ip=g['ip']; un=g['un']; ph=g['ph']
sys.argv=['arn_psi.py','0']; a=runpy.run_path('arn_psi.py')   # NK=0: only defines apply
y=un(x) if x.ndim==1 else x; y=y-ip(y,ph)/ip(ph,ph)*ph; n0=np.sqrt(ip(y,y))
Y=[y]
for k in range(1,8):
  y=a["apply"](y); y=y-ip(y,ph)/ip(ph,ph)*ph; Y.append(y); np.save("/tmp/psipow_Y.npy",np.array(Y)); print('k=%d ||Psi^k x||/||x|| = %.3f'%(k,np.sqrt(ip(y,y))/n0),flush=True)

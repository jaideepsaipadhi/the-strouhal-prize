# 738: per-m boundary/viscous generator of the disc stepper and its Lyapunov energy.
# R_m(d) = implicit map with zero data (disc_filt), d = 1.0 (in dv). Generator K_m = R^{-1} - I  (implicit Euler: R = (I+K)^{-1}).
import numpy as np, sys, os, ctypes as C
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); __file__=os.path.join(os.path.dirname(os.path.abspath(__file__)),'mT.py'); sys.argv=['mT.py','0','1']
exec(open(__file__).read().split("cnt=[0]")[0])
from scipy.linalg import solve_continuous_lyapunov, eigh
L.disc_filt.argtypes=[P,P,C.c_double,P]
dd=float(os.environ.get('DD','1.0'))
R=np.zeros((NM,nb,nb),complex); out=np.zeros(2*ny)
for j in range(nb):
  xr=np.zeros((nb,NM)); xr[j,:]=1; xi=np.zeros((nb,NM))
  L.disc_filt(np.ascontiguousarray(xr.ravel()).ctypes.data_as(P),np.ascontiguousarray(xi.ravel()).ctypes.data_as(P),dd,out.ctypes.data_as(P))
  R[:,:,j]=(out[:ny]+1j*out[ny:]).reshape(nb,NM).T
res=[]
for m in [0,1,2,3,5,10,20,40,64]:
  Pm_=Pm[m]; idx=np.r_[0:PIV[m],PIV[m]+1:nb]
  Rr=R[m][idx][:,:]@Pm_                     # filled coords
  Rr=Rr.real if abs(Rr.imag).max()<1e-12 else Rr
  K=np.linalg.inv(Rr)-np.eye(nb-1); ev=np.linalg.eigvals(-K)
  Gm_=Pm_.T@Ms[m]@Pm_
  # one-step gain of R in Ms-energy
  w=eigh(Rr.T@Gm_@Rr,Gm_,eigvals_only=True); g1=np.sqrt(w[-1])
  # sym part of K in Ms: K^T G + G K >= 0 ?
  sp=eigh(K.T@Gm_+Gm_@K,Gm_,eigvals_only=True)
  try:
    GL=solve_continuous_lyapunov((-K).T,-Gm_)  # (-K)^T GL + GL (-K) = -G
    GL=(GL+GL.T)/2; c=eigh(GL,Gm_,eigvals_only=True); cond=(c[0],c[-1])
  except Exception as e: cond=(np.nan,np.nan)
  print('m=%2d  max Re eig(L) %.3e   R-gain in E %.3f   min sym(K) in E %.3e   Lyapunov G_L/E in [%.3e, %.3e]'%(m,ev.real.max(),g1,sp[0],*cond),flush=True)

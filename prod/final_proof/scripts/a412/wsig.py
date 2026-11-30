# 612 step 2: sigma_min(I-Psi) on the saved block Krylov space in weighted velocity norms e^{-2 eta x}
import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
B0,B1,rq,wq,mv,ip,ph=g['B0'],g['B1'],g['rq'],g['wq'],g['mv'],g['ip'],g['ph']
d=np.load('/tmp/blk_VW.npy',allow_pickle=True).item(); V=d['V']; W=d['W']; k=len(W)
NT=256; th=2*np.pi*np.arange(NT)/NT; E=np.exp(1j*np.outer(mv,th)); cm=np.where(mv==0,1.0,2.0)
def vel(y):
  ur=(1j*mv*(B0@y))/rq[:,None]; ut=-(B1@y)
  f=lambda c: (c*np.where(mv==0,1,1)[None,:])@E
  # real field: y0 + 2 Re sum_{m>0}
  def syn(c): c=c.copy(); c[:,1:]*=2; return (c@E).real
  return syn(ur),syn(ut)
X=np.outer(rq,np.cos(th))
F=[vel(v) for v in V]; FW=[vel(w) for w in W]
def gram(A,Bs,eta):
  wt=np.exp(-2*eta*X)*wq[:,None]*(2*np.pi/NT)
  return np.array([[np.sum(wt*(a[0]*b[0]+a[1]*b[1])) for b in Bs] for a in A])
for eta in (0.0,0.01,0.02,0.03):
  Gv=gram(F,F,eta); Gvw=gram(F,FW,eta); Gw=gram(FW,FW,eta)
  # sigma_min of (V_k - W) c over c in R^k: ||(V_k-W)c||^2 = c^T (Gkk - Gkw - Gwk + Gww) c ; normalize by c^T Gkk c
  Gkk=Gv[:k,:k]; Gkw=Gvw[:k,:]; M=Gkk-Gkw-Gkw.T+Gw
  import scipy.linalg as sl
  ev=sl.eigh(M,Gkk,eigvals_only=True); s=np.sqrt(max(ev[0],0))
  print('eta %.2f  sigma_min %.4f  1/s %.2f   (check unweighted ratio Gv00/ip: %.3f)'%(eta,s,1/s,Gv[0,0]/ip(V[0],V[0]).real),flush=True)

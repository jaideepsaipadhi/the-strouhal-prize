# 766: phase-mode test of Psi with ydot fitted WITHOUT the pivot constraint (row-A affine part kept), compare vorticity
import numpy as np, sys, os
exec(open('ydot.py').read().split("ks=np.arange")[0])
ks=np.arange(-KG,KG+1)
def yfree(t):
  Y=np.zeros((nb,NM),complex)
  for m in range(NM):
    j=np.flatnonzero(mv==m)[0]; tgt=((1j*ks*Om*np.exp(1j*ks*Om*t))[:,None]*ps[:,j,:]).sum(0); Y[:,m]=np.linalg.lstsq(Bd[0],tgt,rcond=None)[0]
  return Y
def vort(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; return -(P2+P1*ri[:,None]-(np.arange(NM)**2)[None,:]*P0*ri[:,None]**2)
sys.argv=['x']; import cpladj as A
y0=yfree(0.0); yT=yfree(A.NST*A.H) if hasattr(A,'H') else yfree(16.4)
q=np.array([y0[PIV[m],m]-SV[m]@np.r_[y0[:PIV[m],m],0,y0[PIV[m]+1:,m]] for m in range(1,NM)]); print('row-A affine part |q|/|pivot|',np.linalg.norm(q)/np.linalg.norm(y0[PIV[1:],np.arange(1,NM)]),flush=True)
y=A.psi_fwd(y0,NP=16,tol=1e-8,verbose=False)
W=vort(y); Wt=vort(yT)
for R1 in (10,20,30,47): s=rq<R1; print('r<%d vort defect %.4f   Rayleigh %.5f'%(R1,np.linalg.norm(W[s]-Wt[s])/np.linalg.norm(Wt[s]),np.real(np.vdot(Wt[s],W[s]))/np.vdot(Wt[s],Wt[s]).real),flush=True)
s=rq<47; print('per-m defect r<47 (0..5):',[float('%.3f'%(np.linalg.norm(W[s,m]-Wt[s,m])/np.linalg.norm(Wt[s,m]))) for m in range(6)])

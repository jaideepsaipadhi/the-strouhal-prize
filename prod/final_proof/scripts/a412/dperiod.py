# 764b: disc over one full period with boundary tables set to the TRUE shift data (Q_m = 2 dA_m/dt, G from ydot pivot) vs Psi's tables
import numpy as np, sys, os
exec(open('dstep.py').read().split("sys.argv=['x']")[0])
sys.argv=['x']; import cplstep as CP
DC=CP.DC; H=CP.H; NST=CP.NST; NT=NST+1
iR=np.argmax(rq); R=rq[iR]; t=np.arange(NT)*H
Qtrue=np.zeros((NT,NM),complex)
for m in range(1,NM):
  j=np.flatnonzero(mv==m)[0]; Ak=0.5*(ps[:,j,iR]+(R/m)*o['ps'][1][:,j,iR]); Qtrue[:,m]=2*((1j*ks*Om*Ak)[None,:]*np.exp(1j*np.outer(t,ks*Om))).sum(1)
Qpsi=np.load('/tmp/qcmp_Q.npy')
y0=ydot_at(0.0); yT=ydot_at(NST*H); W0=None
def vort(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; return -(P2+P1*ri[:,None]-(np.arange(NM)**2)[None,:]*P0*ri[:,None]**2)
for tag,Qt in (('true',Qtrue),('psi',Qpsi),('zero',0*Qtrue)):
  DC.tables(NT,NT)
  for j in range(NT): DC.setg(j,ydot_at(j*H)[PIV[0],0]); DC.setq(j,Qt[j])
  DC.begin(y0); DC.set(y0)
  for n in range(NST): DC.step(n)
  y=DC.get(); W=vort(y); Wt=vort(yT)
  out=[np.linalg.norm(W[rq<R1]-Wt[rq<R1])/np.linalg.norm(Wt[rq<R1]) for R1 in (10,30,47)]
  print('%-5s tables: vort err after one period r<10 %.3f  r<30 %.3f  r<47 %.3f'%(tag,*out),flush=True)

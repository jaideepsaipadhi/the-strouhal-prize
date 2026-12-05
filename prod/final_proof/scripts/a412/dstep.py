# 763: one/several disc steps on ydot(0) vs ydot(nH) from the orbit; compare psi in the interior r<R1 (boundary data zero)
import numpy as np, sys, os
exec(open('ydot.py').read().split("ks=np.arange")[0])
ks=np.arange(-KG,KG+1)
def ydot_at(t):
  Y=np.zeros((nb,NM),complex)
  for m in range(NM):
    j=np.flatnonzero(mv==m)[0]; tgt=((1j*ks*Om*np.exp(1j*ks*Om*t))[:,None]*ps[:,j,:]).sum(0)
    if m==0: c,*_=np.linalg.lstsq(Bd[0],tgt,rcond=None); Y[:,0]=c
    else:
      p=PIV[m]; idx=np.r_[0:p,p+1:nb]; Pm=np.zeros((nb,nb-1)); Pm[idx,np.arange(nb-1)]=1; Pm[p,:]=SV[m][idx]
      c,*_=np.linalg.lstsq(Bd[0]@Pm,tgt,rcond=None); Y[:,m]=Pm@c
  return Y
sys.argv=['x']; import cplstep as CP
DC=CP.DC; H=CP.H; NS=int(os.environ.get('NS','1'))
y0=ydot_at(0.0)
for j in range(NS+1): DC.setg(j,ydot_at(j*H)[PIV[0],0]); DC.setq(j,np.zeros(NM,complex))
DC.begin(y0); DC.set(y0)
for n in range(NS): DC.step(n)
y=DC.get(); yt=ydot_at(NS*H)
P=Bd[0]@y; Pt=Bd[0]@yt
for R1 in (20,35,44,48):
  s=rq<R1; print('r<%d: |psi_model - psi_orbit|/|psi_orbit| = %.3e   (|change over step| %.3e)'%(R1,np.linalg.norm(P[s,1:]-Pt[s,1:])/np.linalg.norm(Pt[s,1:]),np.linalg.norm((Bd[0]@y0)[s,1:]-Pt[s,1:])/np.linalg.norm(Pt[s,1:])))
def vort(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; return -(P2+P1*ri[:,None]-(np.arange(NM)**2)[None,:]*P0*ri[:,None]**2)
W=vort(y); Wt=vort(yt); W0=vort(y0)
for R1 in (10,20,35,44):
  s=rq<R1; print('VORT r<%d: model err %.3e   change over steps %.3e'%(R1,np.linalg.norm(W[s]-Wt[s])/np.linalg.norm(Wt[s]),np.linalg.norm(W0[s]-Wt[s])/np.linalg.norm(Wt[s])))
for R1 in (10,44):
  s=rq<R1; print('r<%d model change %.3e ; per-m err (m=0,1,2,3,5):'%(R1,np.linalg.norm(W[s]-W0[s])/np.linalg.norm(W0[s])),[float('%.2e'%(np.linalg.norm(W[s,m]-Wt[s,m])/max(np.linalg.norm(Wt[s,m]),1e-30))) for m in (0,1,2,3,5)], 'per-m |Wt|',[float('%.2e'%np.linalg.norm(Wt[s,m])) for m in (0,1,2,3,5)])

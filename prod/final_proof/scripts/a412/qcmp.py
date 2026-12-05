# 764: Q table produced by Psi (Picard-closed exterior) on ydot  vs  d/dt of the orbit's exterior-induced harmonic at R:
#   A_m(t) = (psi_m(R) + (R/m) psi_m'(R))/2  (exact r^m coefficient at R: interior vorticity only gives r^-m there)
import numpy as np, sys; sys.argv=['x']
import floqc as F
F.DC.tables(F.NT,F.NT)
Yd=np.load('/tmp/ydot1.npy')
c=dict(z0=np.zeros(F.N),emg=np.zeros(2*F.NST),GK=np.zeros(F.NT),F=np.zeros((F.NST,len(F.M.r))),Qtab=np.zeros((F.NT,F.NM),complex))
for p in range(16):
  y,c=F.Efwd(Yd,c); print('period',p,'|Q|',np.linalg.norm(c['Qtab']),flush=True)
Qm=c['Qtab']; np.save('/tmp/qcmp_Q.npy',Qm)
o=np.load('/tmp/orbps.npz'); ps=o['ps']; rq=o['rq']; mv=o['mv']; KG=int(o['KG']); Om=float(o['Om']); ks=np.arange(-KG,KG+1)
iR=np.argmax(rq); R=rq[iR]; H=F.M.H if hasattr(F.M,'H') else 0.1; t=np.arange(F.NT)*0.1
for m in (1,2,3,5):
  j=np.flatnonzero(mv==m)[0]; Ak=0.5*(ps[0][:,j,iR]+(R/m)*ps[1][:,j,iR])   # per time harmonic
  Ad=((1j*ks*Om)[None,:]*Ak[None,:]*np.exp(1j*ks[None,:]*Om*t[:,None])).sum(1)
  q=Qm[:,m]; cc=np.vdot(Ad,q)/np.vdot(Ad,Ad); res=np.linalg.norm(q-cc*Ad)/np.linalg.norm(q)
  print('m=%d best factor %.4e arg %.3f  misfit %.3f   |q| %.3e |Adot| %.3e'%(m,abs(cc),np.angle(cc),res,np.linalg.norm(q),np.linalg.norm(Ad)),flush=True)

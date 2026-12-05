import numpy as np, sys, os
exec(open('dstep.py').read().split("sys.argv=['x']")[0])
sys.argv=['x']; import cplstep as CP
DC=CP.DC; H=CP.H; iR=np.argmax(rq); R=rq[iR]
def Qtrue_at(t):
  q=np.zeros(NM,complex)
  for m in range(1,NM):
    j=np.flatnonzero(mv==m)[0]; Ak=0.5*(ps[:,j,iR]+(R/m)*o['ps'][1][:,j,iR]); q[m]=2*((1j*ks*Om*Ak)*np.exp(1j*ks*Om*t)).sum()
  return q
def vort(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; return -(P2+P1*ri[:,None]-(np.arange(NM)**2)[None,:]*P0*ri[:,None]**2)
NS=int(os.environ.get('NS','1')); y0=ydot_at(0.0); yt=ydot_at(NS*H); g=[ydot_at(j*H)[PIV[0],0] for j in range(NS+1)]
for tag in ('true','zero'):
  DC.tables(NS+1,NS+1)
  for j in range(NS+1): DC.setg(j,g[j]); DC.setq(j,Qtrue_at(j*H) if tag=='true' else np.zeros(NM,complex))
  DC.begin(y0); DC.set(y0)
  for n in range(NS): DC.step(n)
  y=DC.get(); W=vort(y); Wt=vort(yt); W0=vort(y0); s=rq<10
  print(tag,'r<10 per-m err (0,1,2,3):',[float('%.3e'%(np.linalg.norm(W[s,m]-Wt[s,m])/np.linalg.norm(Wt[s,m]))) for m in (0,1,2,3)],' true change m=1 %.3e'%(np.linalg.norm(W0[s,1]-Wt[s,1])/np.linalg.norm(Wt[s,1])),flush=True)

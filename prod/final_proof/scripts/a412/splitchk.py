# 779: one-step splitting error of the M0BLK overwrite, with exact boundary data from the phase mode
import numpy as np, sys, os
exec(open('m0chk.py').read().split("Fs=[")[0])
DC=A.DC; NS=int(os.environ.get('NS','4'))
def qrow(Y): return np.array([0]+[Y[PIV[m],m]-SV[m]@np.r_[Y[:PIV[m],m],0,Y[PIV[m]+1:,m]] for m in range(1,NM)])
def vort(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; return -(P2+P1*ri[:,None]-(np.arange(NM)**2)[None,:]*P0*ri[:,None]**2)
PB=np.linalg.pinv(Bd[0]); Aex=np.asarray(A.Aexj); LU=np.asarray(A.LUj)
for mode in ('plain','m0blk'):
  DC.tables(NS+1,NS+1)
  for j in range(NS+1): DC.setg(j,Ys[j][PIV[0],0]); DC.setq(j,qrow(Ys[j]))
  y=Ys[0].copy(); DC.begin(y); DC.set(y); u=ut0(Ys[0]); u[0]=0
  for n in range(NS):
    F0=np.asarray(A.forcing_j(n*H,y)); DC.step(n); y=DC.get()
    if mode=='m0blk':
      F1=np.asarray(A.forcing_j((n+1)*H,y)); uR0=ut0(Ys[n])[-1]; uR1=ut0(Ys[n+1])[-1]
      for k in range(M.sub):
        a=(k+0.5)/M.sub; rhs=Aex@u-M.dt*((1-a)*F0+a*F1); rhs[0]=0; rhs[-1]=(1-(k+1)/M.sub)*uR0+((k+1)/M.sub)*uR1; u=LU@rhs
      ps=-np.concatenate([[0.0],np.cumsum(0.5*(u[1:]+u[:-1])*np.diff(rMa))]); y[:,0]=PB@np.interp(np.asarray(M.rs),rMa,ps); DC.set(y)
  W=vort(y); Wt=vort(Ys[NS]); s=rq<44
  print(mode,'after %d steps, per-m vort err r<44 (m=0..4):'%NS,[float('%.2e'%(np.linalg.norm(W[s,m]-Wt[s,m])/np.linalg.norm(Wt[s,m]))) for m in range(5)],flush=True)

# 777: is the 1-D m=0 swirl model (forcing_j) consistent with the orbit?  Drive it with the exact phase mode ydot(t).
import numpy as np, sys, time
exec(open('psishift2.py').read().split("sys.argv=['x']")[0])
PB=np.linalg.pinv(Bd[0])
sys.argv=['x']; import cpladj as A
M=A.M; rMa=np.asarray(A.rM); NST=A.NST; H=M.H
def ut0(Y): return np.interp(rMa,np.asarray(M.rs),np.real(-(Bd[1]@Y[:,0])))   # u_theta m=0 on 1-D grid (rs == quad radii)
Ys=[yfree(n*H) for n in range(NST+1)]; print('fits done',flush=True)
Fs=[np.asarray(A.forcing_j(n*H,Ys[n])) for n in range(NST+1)]
u=ut0(Ys[0]); u[0]=0; Aex=np.asarray(A.Aexj); LU=np.asarray(A.LUj)
for n in range(NST):
  uR0=ut0(Ys[n])[-1]; uR1=ut0(Ys[n+1])[-1]
  for k in range(M.sub):
    a=(k+0.5)/M.sub; rhs=Aex@u-M.dt*((1-a)*Fs[n]+a*Fs[n+1]); rhs[0]=0; rhs[-1]=(1-(k+1)/M.sub)*uR0+((k+1)/M.sub)*uR1; u=LU@rhs
  if (n+1)%41==0 or n==NST-1:
    tru=ut0(Ys[n+1]); tru[0]=0; s=rMa<46
    print('t=%.1f  |u_1D - u_true|/|u_true| (r<46) = %.4f'%((n+1)*H,np.linalg.norm(u[s]-tru[s])/np.linalg.norm(tru[s])),flush=True)

"""Sup norms of the orbit's harmonic velocities/gradients: A = sum_{j!=0} ||u_j||_inf, B = sum ||grad u_j||_inf, U_inf."""
import numpy as np
from dns2 import DNS
z=np.load('spin_200_128_40.npz'); F=np.load('spin_200_128_40_F.npy'); cl=F[:,2]; t=F[:,0]
zc=np.where((cl[:-1]<0)&(cl[1:]>=0))[0]; tz=t[zc]-cl[zc]*(t[zc+1]-t[zc])/(cl[zc+1]-cl[zc]); T=(tz[-1]-tz[-11])/10
n=int(round(T/0.01)); d=DNS(200,128,40.,60.,T/n); ph,wh=z['ph'],z['wh']; N=None; S=32; U=[];V=[]
for k in range(n):
    ph,wh,N=d.step(ph,wh,N)
    if k%(n//S)==0 and len(U)<S:
        pr=d.phys(ph); ps=d.phys(d.D1@ph); pt=d.phys(1j*d.m[None,:]*ph); r=d.r[:,None]; th=d.th[None,:]
        ur=pt/r; ut=-ps/r
        ux=ur*np.cos(th)-ut*np.sin(th); uy=ur*np.sin(th)+ut*np.cos(th); U.append(ux); V.append(uy)
U=np.array(U); V=np.array(V); mask=d.r<=15
cu=np.fft.fft(U,axis=0)/S; cv=np.fft.fft(V,axis=0)/S
sp=np.sqrt(np.abs(cu)**2+np.abs(cv)**2)
def grad(c):   # |grad| via finite differences in (s,θ) -> cartesian magnitude bound
    cs=np.gradient(c,d.s,axis=0); ct=np.gradient(c,d.th,axis=1); return np.sqrt(np.abs(cs)**2+np.abs(ct)**2)/d.r[:,None]
Aj=[sp[j].max() for j in range(1,8)]; Bj=[np.sqrt(grad(cu[j])**2+grad(cv[j])**2).max() for j in range(1,8)]
print('T',T,'Omega',2*np.pi/T); print('||u_j||inf j=1..7',np.round(Aj,4)); print('||grad u_j||inf',np.round(Bj,3))
print('U_inf (mean)',np.sqrt(np.abs(cu[0])**2+np.abs(cv[0])**2).max())
A=2*sum(Aj); B=2*sum(Bj); nu=d.nu; Om=2*np.pi/T; U0=np.sqrt(np.abs(cu[0])**2+np.abs(cv[0])**2).max()
for K in [5,10,15,20,25,30,40,60]:
    k=K; e=U0/np.sqrt(nu*k*Om); s=(e+np.sqrt(e*e+4))/2
    print(K, 'theta_K =', round(A*s/np.sqrt(nu*k*Om)+B*s*s/(k*Om),3))

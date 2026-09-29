"""from spun-up state: integrate one+ period, sample, measure spectral content in theta (m), time (k) within r<=Rn."""
import numpy as np, sys
from dns2 import DNS
Nr,Nt,R,Rn=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4])
z=np.load(f'spin_{Nr}_{Nt}_{int(R)}.npz'); F=np.load(f'spin_{Nr}_{Nt}_{int(R)}_F.npy')
cl=F[:,2]; t=F[:,0]; zc=np.where((cl[:-1]<0)&(cl[1:]>=0))[0]; tz=t[zc]-cl[zc]*(t[zc+1]-t[zc])/(cl[zc+1]-cl[zc]); T=(tz[-1]-tz[-11])/10
K=64; n=int(round(T/0.01)); dt=T/n; d=DNS(Nr,Nt,R,60.,dt); ph,wh=z['ph'],z['wh']; N=None
S=[]
for k in range(n):
    ph,wh,N=d.step(ph,wh,N)
    if k%(n//K)==0 and len(S)<K: S.append(wh.copy())
S=np.array(S)                      # (K, Nr, nm)
mask=d.r<=Rn; S=S[:,mask,:]
Ck=np.fft.fft(S,axis=0)/len(S)     # time harmonics
ek=np.sqrt((np.abs(Ck)**2).sum(axis=(1,2)))[:K//2]; em=np.sqrt((np.abs(S)**2).sum(axis=(0,1)))
print('T',T); print('time-harmonic norms (k=0..):',np.array2string(ek[:16]/ek[0],precision=2))
print('theta-mode norms (m=0..,step 4):',np.array2string((em/em.max())[::4],precision=2))

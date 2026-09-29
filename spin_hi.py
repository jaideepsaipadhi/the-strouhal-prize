import numpy as np, sys, time
from dns2 import DNS
Nt=int(sys.argv[1]); Tspin=float(sys.argv[2])
z=np.load('spin_200_128_40.npz'); d=DNS(200,Nt,40.,60.,0.005)
nm=len(d.m); ph=np.zeros((200,nm),complex); wh=np.zeros_like(ph)
ph[:,:65]=z['ph']; wh[:,:65]=z['wh']; N=None; t0=time.time()
for k in range(int(Tspin/0.005)):
    ph,wh,N=d.step(ph,wh,N)
    if k%20000==0: print(k*0.005,d.forces(ph,wh),f'{time.time()-t0:.0f}s',flush=True)
np.savez(f'spin_200_{Nt}_40.npz',ph=ph,wh=wh)
for lo,hi in [(1,3),(3,6),(6,10),(10,15)]:
  mk=(d.r>=lo)&(d.r<=hi); C=np.abs(wh[mk]).max(0); C=C/C.max()
  print(lo,hi,' '.join(f'{C[j]:.1e}' for j in [10,20,40,60,80,100,120,127]),flush=True)

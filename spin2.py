import numpy as np, time, sys
from dns2 import DNS
Nr,Nt,R=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); dt=0.01
d=DNS(Nr,Nt,R,60.,dt); ph,wh=d.init_potential(); N=None
F=[]; t0=time.time()
for k in range(int(1200/dt)):
    if k==100: wh[:,1]+=0.05*np.exp(-(d.r-3)**2)            # antisymmetric kick (m=1 real part ~ cos th)
    ph,wh,N=d.step(ph,wh,N)
    if k%10==0: F.append((k*dt,)+d.forces(ph,wh))
    if k%20000==0: print(k*dt, F[-1], f'{time.time()-t0:.0f}s', flush=True)
F=np.array(F); np.save(f'spin_{Nr}_{Nt}_{int(R)}_F.npy',F); np.savez(f'spin_{Nr}_{Nt}_{int(R)}.npz',ph=ph,wh=wh)
cl=F[:,2]; t=F[:,0]; z=np.where((cl[:-1]<0)&(cl[1:]>=0))[0]; tz=t[z]-cl[z]*(t[z+1]-t[z])/(cl[z+1]-cl[z])
T=(tz[-1]-tz[-11])/10; last=F[t>t[-1]-T]
print('T',T,'St',2/T,'CL amp',(last[:,2].max()-last[:,2].min())/2,'CD mean',last[:,1].mean())

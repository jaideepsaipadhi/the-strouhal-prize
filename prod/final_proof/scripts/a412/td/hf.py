# 635: effect of high-frequency part of the physical (Brownian) delay on the Y-averaged kernel
import numpy as np
nu=0.04; Om=2*np.pi/16.398; rng=np.random.default_rng(7)
def G(x,x0,t,delta,k):
  dt=t[1]-t[0]; D=np.cumsum(delta)*dt; m=x0+t-D; v=2*nu*np.maximum(t,dt)
  return np.sum(np.exp(-1j*k*Om*t)*np.exp(-(x-m)**2/(2*v))/np.sqrt(2*np.pi*v))*dt
for x0 in (500.,2600.):
 for k in (1,2):
  for L in (50.,170.,300.):
    x=x0+L; dt=0.05; t=np.arange(0,2.5*L+50,dt); Gf=G(x,x0,t,0*t,k)
    raw=[];slow=[]
    nw=int(200/dt)
    for p in range(300):
      Y=np.cumsum(np.sqrt(2*nu*dt)*rng.standard_normal(len(t)))+rng.uniform(-8,8)
      X=x0+t; b=2*np.sqrt(nu*(X+20)); d=1.4/(np.sqrt(np.pi)*b); dl=d*np.exp(-(Y/b)**2)
      ker=np.exp(-0.5*((np.arange(-3*nw,3*nw+1))/nw)**2); ker/=ker.sum()
      dls=np.convolve(np.r_[np.full(3*nw,dl[0]),dl,np.full(3*nw,dl[-1])],ker,'valid')
      raw.append(G(x,x0,t,dl,k)); slow.append(G(x,x0,t,dls,k))
    raw=np.mean(raw); slow=np.mean(slow)
    print('x0=%5.0f k=%d L=%4.0f  |E G_raw|/|Gf|=%.4f  |E G_slow|/|Gf|=%.4f  HF effect |raw-slow|/|Gf|=%.2e'%(x0,k,L,abs(raw)/abs(Gf),abs(slow)/abs(Gf),abs(raw-slow)/abs(Gf)),flush=True)

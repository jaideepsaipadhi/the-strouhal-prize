import numpy as np
nu=0.04; Om=2*np.pi/16.398; rng=np.random.default_rng(1)
def G(x,x0,t,delta,k):
  dt=t[1]-t[0]; D=np.cumsum(delta)*dt; m=x0+t-D; v=2*nu*np.maximum(t,dt)
  return np.sum(np.exp(-1j*k*Om*t)*np.exp(-(x-m)**2/(2*v))/np.sqrt(2*np.pi*v))*dt
x0=2600.; d=1.4/(np.sqrt(np.pi)*2*np.sqrt(nu*(x0+20)))
print('d=%.4f  1/(1-d)=%.4f'%(d,1/(1-d)))
for k in (1,2):
 for L in (50.,100.,170.,300.):
  x=x0+L; t=np.arange(0,2.5*L+50,0.05); Gf=abs(G(x,x0,t,0*t,k)); worst={}
  for tau in (1000.,200.,50.,20.):
    r=[]
    for p in range(150):
      # smooth random delay in [0,d] with correlation time tau
      fr=rng.uniform(0,1/tau,12); ph=rng.uniform(0,2*np.pi,12); a=rng.standard_normal(12)
      z=(a[:,None]*np.cos(2*np.pi*fr[:,None]*t[None,:]+ph[:,None])).sum(0)/np.sqrt(6)
      delta=d*(0.5+0.5*np.tanh(2*z+rng.normal()))
      r.append(abs(G(x,x0,t,delta,k))/Gf)
    worst[tau]=max(r)
  bb=[]
  for p in range(100):   # bang-bang with random switching (period ~ 2pi/(k Om) aligned or random)
    per=rng.uniform(5,60); ph=rng.uniform(0,2*np.pi); delta=d*(np.sin(2*np.pi*t/per+ph)>0)
    bb.append(abs(G(x,x0,t,delta,k))/Gf)
  print('k=%d L=%4.0f |Gfree|=%.2e  max ratio by tau: %s   bang-bang max %.3f'%(k,L,Gf,{a:round(b,3) for a,b in worst.items()},max(bb)),flush=True)

# 633: exact conditional occupation kernel G(x|Y)=int e^{-ikOm t} N(x; t-D(t), 2 nu t) dt vs leading order e^{-ikOm D~(x)} * G_free(x) * (1+D~')
import numpy as np
nu=0.04; Om=2*np.pi/16.398; rng=np.random.default_rng(0)
for k in (1,2):
 for x0 in (500.,2600.):
  for L in (100.,170.,400.):
   x=x0+L; dt=0.05; t=np.arange(0,3*L,dt); errs=[]; gains=[]
   for p in range(200):
    Y=np.cumsum(np.sqrt(2*nu*dt)*rng.standard_normal(len(t)))+rng.uniform(-5,5)
    X=x0+t; b=2*np.sqrt(nu*(X+20)); d=1.4/(np.sqrt(np.pi)*b); delta=d*np.exp(-(Y/b)**2)
    D=np.cumsum(delta)*dt; m=x0+t-D; v=2*nu*np.maximum(t,dt)
    G=np.sum(np.exp(-1j*k*Om*t)*np.exp(-(x-m)**2/(2*v))/np.sqrt(2*np.pi*v))*dt
    Gf=np.sum(np.exp(-1j*k*Om*t)*np.exp(-(x-(x0+t))**2/(2*v))/np.sqrt(2*np.pi*v))*dt
    i=np.argmin(abs(m-x)); lead=np.exp(-1j*k*Om*D[i])*Gf*(1+delta[i]/(1-delta[i]))
    errs.append(abs(G-lead)/abs(Gf)); gains.append(abs(G)/abs(Gf))
   print('k=%d x0=%5.0f L=%4.0f  |G|/|Gfree| median %.3f max %.3f   stationary-phase rel. error median %.3f max %.3f'%(k,x0,L,np.median(gains),max(gains),np.median(errs),max(errs)),flush=True)

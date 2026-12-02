import numpy as np, sys, subprocess, time
sys.path.insert(0,'/home/claude/work'); from stripbase import make
S=make(x0=36.,x1=60.,Y=6.,h=0.25,K=2); nx,ny=S.nx,S.ny; K=2
rng=np.random.default_rng(0); z0=rng.standard_normal((nx,ny))*np.exp(-((S.X-45)**2+S.Yg**2)/8)
dt=0.05; NS=10; t0=0.3
z=z0.copy(); t=t0; tt=time.time()
for s in range(NS): z=S.step(z,t,dt); t+=dt
tp=time.time()-tt
hd=np.array([nx,ny,K,1,NS],np.int64); pr=np.array([S.h,S.Om,0.04,t0,dt])
arrs=[]
for k in range(K+1):
  wx,wy=S.grad(S.wb[k].real); wxi,wyi=S.grad(S.wb[k].imag) if k>0 else (0*wx,0*wy)
  Uk=S.Uk[k]; Vk=S.Vk[k]
  for a in (Uk,Vk): arrs+= [np.real(a),np.imag(a) if np.iscomplexobj(a) else 0*np.real(a)]
  arrs+=[wx,wxi,wy,wyi]
with open('in.bin','wb') as f:
  hd.tofile(f); pr.tofile(f)
  for a in arrs: np.ascontiguousarray(a,dtype=np.float64).tofile(f)
  np.zeros(nx*ny).tofile(f); z0.astype(np.float64).tofile(f)
tt=time.time(); subprocess.run(['./stripc','in.bin','out.bin'],check=True); tc=time.time()-tt
zc=np.fromfile('out.bin').reshape(nx,ny)
print('rel diff C vs python: %.2e   time py %.2fs  C %.2fs'%(np.linalg.norm(zc-z)/np.linalg.norm(z),tp,tc))

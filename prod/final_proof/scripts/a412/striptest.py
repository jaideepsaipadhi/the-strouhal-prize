import numpy as np, time
from stripbase import make
S=make(x1=200.,Y=12.,h=0.25)
z=np.exp(-((S.X-50)**2+(S.Yg-1)**2)/1.0); n0=np.linalg.norm(z); t=0; dt=0.05; t0=time.time(); out=[]
for it in range(int(16.4/dt)):
  z=S.step(z,t,dt); t+=dt
  if it%41==40: out.append((round(t,1),np.linalg.norm(z)/n0, (S.x[np.argmax(np.abs(z).max(1))])))
print('grid',S.nx,'x',S.ny,' %.0fs per period'%(time.time()-t0)); print(out)

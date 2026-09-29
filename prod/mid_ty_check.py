# mid_ty_check.py: few-second evaluation of closed-form weight ratios (no model data)
import numpy as np
for R in (25.,100.):
  r=np.exp(np.linspace(0,np.log(R),4001))[:,None]; phi=np.linspace(-np.pi,np.pi,8001)[None,:]
  d=0.25*r**-0.5; a=1-d; Th=1-a*np.cos(phi); th=phi-a*np.sin(phi)
  sig=r**2*Th**3; W2=(1+r)*(1+np.minimum(r-r*np.cos(th),1.)); W=np.sqrt(W2)
  for name,wt in (("W^3",W**3),("W^2",W2),("W",W)):
    q=wt/sig; i=np.unravel_index(q.argmax(),q.shape)
    print(R,name,"sup wt/sigma=%.4g at r=%.3g phi=%.3g"%(q.max(),r[i[0],0],phi[0,i[1]]),"inf=%.4g"%q.min())
  print(R,"sigma min %.5g max %.5g"%(sig.min(),sig.max()), "closed:",1/64,R**2*(2-0.25/np.sqrt(R))**3)

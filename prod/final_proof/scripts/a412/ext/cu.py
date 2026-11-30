import numpy as np
def W2(x,y): r=np.hypot(x,y); return (1+r)*(1+r-x)
rho=1.0
best=0
for px in [200,300,600,1000]:
  for py in [0,6,12,30]:
    # polar grid around p for |p-q|>rho, q restricted to x>=200
    s=np.exp(np.linspace(np.log(rho),np.log(2e5),4000)); t=np.linspace(0,2*np.pi,2001)[:-1]
    S,T=np.meshgrid(s,t,indexing='ij'); X=px+S*np.cos(T); Y=py+S*np.sin(T)
    w=(X>=200)/W2(X,Y)
    I=(w/S**2*S*np.gradient(s)[:,None]*(t[1]-t[0])).sum()/(4*np.pi**2)
    best=max(best,np.sqrt(I)); print(px,py,'far part coeff %.4f'%np.sqrt(I))
print('sup far coeff',best)

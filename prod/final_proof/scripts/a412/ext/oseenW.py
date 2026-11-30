import numpy as np
from scipy.special import kve
nu=0.04; U=1.0; lam=U/(2*nu); Om=2*np.pi/16.398
W=lambda x,y: np.sqrt(1+np.hypot(x,y))*np.sqrt(1+np.hypot(x,y)-x)
def C(k,targets,R0=1.0):
  mu=np.sqrt(lam**2+1j*k*Om/nu+0j); b=mu.real; eps=b-lam
  L=min(60/max(eps,1e-9),20000); out=[]
  s=np.geomspace(1e-4,L,1800); th=np.linspace(-np.pi,np.pi,1537)[:-1]; dth=th[1]-th[0]
  S,TH=np.meshgrid(s,th,indexing='ij'); dx=S*np.cos(TH); dy=S*np.sin(TH)
  Kmaj=np.exp(lam*dx-b*S)*kve(0,b*S)/(2*np.pi*nu); wq=np.gradient(s)[:,None]*S*dth
  for (tx,ty) in targets:
    yx=tx-dx; yy=ty-dy; ok=np.hypot(yx,yy)>=R0
    out.append(W(tx,ty)*np.sum(np.where(ok,Kmaj/W(yx,yy),0)*wq))
  return eps,out
T=[(50,0),(200,0),(500,0),(1000,0),(3000,0),(200,10),(200,30),(0,200),(-200,0),(100,50)]
for k in (1,2,3,4):
  eps,o=C(k,T); print('k=%d 1/eps=%.0f  C^W: %s  max %.1f'%(k,1/eps,np.round(o,1),max(o)))

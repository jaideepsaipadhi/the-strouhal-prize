# C_k(beta,R0) = sup_x int_{|y|>=R0} |E_k(x-y)| (|x|/|y|)^beta dy, using majorant |K0(mu r)| <= K0(Re mu r)
import numpy as np
from scipy.special import kve
nu=0.04; U=1.0; lam=U/(2*nu); Om=2*np.pi/16.398
def C(k,beta,R0,targets):
  mu=np.sqrt(lam**2+1j*k*Om/nu+0j); b=mu.real; eps=b-lam
  L=min(60/eps,8000); n=1600
  out=[]
  for (tx,ty) in targets:
    s=np.geomspace(1e-4,L,n); th=np.linspace(-np.pi,np.pi,1025)[:-1]; dth=th[1]-th[0]
    S,TH=np.meshgrid(s,th,indexing='ij'); dx=S*np.cos(TH); dy=S*np.sin(TH)   # x - y = (dx,dy)
    yx=tx-dx; yy=ty-dy; ry=np.hypot(yx,yy); rx=np.hypot(tx,ty)
    Kmaj=np.exp(lam*dx-b*S)*kve(0,b*S)/(2*np.pi*nu)
    wgt=np.where(ry>=R0,(rx/np.maximum(ry,1e-9))**beta,0.0)
    out.append(np.sum(Kmaj*wgt*np.gradient(s)[:,None]*S*dth))
  return eps,out
T=[(200,0),(300,0),(500,0),(1000,0),(3000,0),(0,300),(-300,0),(200,30)]
for k in (1,2,3,4):
  for beta in (0.5,1.0):
    eps,o=C(k,beta,200,T); print('k=%d beta=%.1f eps=%.4f 1/eps=%.1f  C at targets %s  max %.1f'%(k,beta,eps,1/eps,np.round(o,1),max(o)))

import numpy as np; from scipy.special import kve
nu=0.04;U=1.;Om=2*np.pi/16.398;lam=U/(2*nu);k=1
def W(x,y): r=np.hypot(x,y); return np.sqrt(1+r)*np.sqrt(1+r-x)
mu=np.sqrt(lam**2+1j*k*Om/nu)
x=np.arange(-60,4000,0.5); y=np.arange(-80,80.01,0.125); X,Y=np.meshgrid(x,y,indexing='ij'); R=np.hypot(X,Y); R[R==0]=1e-3
E=np.abs(kve(0,mu*R))*np.exp(lam*X-(mu*R).real)/(2*np.pi*nu); dA=0.0625
pts=[(100,0),(100,5),(100,15),(150,0),(300,0),(1000,0),(1000,20),(300,-40),(2000,0)]
for a in [0,-0.25,-0.5,-0.75,-1.0]:
  h=lambda x,y: W(x,y)**a
  col=[(W(X+s[0],Y+s[1])*h(X+s[0],Y+s[1])*E).sum()*dA/W(*s)/h(*s) for s in pts]
  row=[(E*h(s[0]-X,s[1]-Y)/W(s[0]-X,s[1]-Y)).sum()*dA*W(*s)/h(*s) for s in pts]
  print('alpha=%.2f maxcol %.1f maxrow %.1f  schur %.1f'%(a,max(col),max(row),np.sqrt(max(col)*max(row))))

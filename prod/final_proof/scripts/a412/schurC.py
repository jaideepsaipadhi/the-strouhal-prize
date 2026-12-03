# 731: Schur test of 646 with the x>=100 domination factor c(x_src) = (1+eps(x))/(1-delta(x)), delta = centerline deficit ~1.68/sqrt(x)
import numpy as np; from scipy.special import kve
nu=0.04;U=1.;Om=2*np.pi/16.398;lam=U/(2*nu);k=1
def W(x,y): r=np.hypot(x,y); return np.sqrt(1+r)*np.sqrt(1+r-x)
def dl(x): return np.minimum(0.17,1.68/np.sqrt(np.maximum(x,100.)))
def eps(x):   # frozen variance sigma_t/t* + quadratic phase, t* = x/(1-delta)
  d=dl(x); ts=np.maximum(x,100.)/(1-d); st=np.sqrt(2*nu*ts)/(1-d); dp=d/(2*np.maximum(x,100.))
  return st/ts+k*Om*0.5*dp*st**2+np.exp(-4.5)   # window tail K=3 absolute, taken relative (conservative)
def c(x): return (1+eps(x))/(1-dl(x))
mu=np.sqrt(lam**2+1j*k*Om/nu)
x=np.arange(-60,4000,0.5); y=np.arange(-80,80.01,0.125); X,Y=np.meshgrid(x,y,indexing='ij'); R=np.hypot(X,Y); R[R==0]=1e-3
E=np.abs(kve(0,mu*R))*np.exp(lam*X-(mu*R).real)/(2*np.pi*nu); dA=0.0625
pts=[(100,0),(100,5),(100,15),(120,0),(150,0),(200,0),(300,0),(1000,0),(1000,20),(300,-40),(2000,0)]
print('c(100)=%.3f c(200)=%.3f c(1000)=%.3f c(2600)=%.3f'%(c(100.),c(200.),c(1000.),c(2600.)))
for a in [0,-0.25,-0.5]:
  h=lambda x,y: W(x,y)**a
  col=[(W(X+s[0],Y+s[1])*h(X+s[0],Y+s[1])*E).sum()*dA/W(*s)/h(*s)*c(s[0]) for s in pts]          # source s, factor c(src)
  row=[(E*c(s[0]-X)*h(s[0]-X,s[1]-Y)/W(s[0]-X,s[1]-Y)).sum()*dA*W(*s)/h(*s) for s in pts]      # target s, sources s-X
  print('alpha=%.2f maxcol %.1f maxrow %.1f  schur %.1f'%(a,max(col),max(row),np.sqrt(max(col)*max(row))),flush=True)

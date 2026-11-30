import numpy as np; from scipy.special import kve
nu=0.04;U=1.;Om=2*np.pi/16.398;lam=U/(2*nu)
def W(x,y): r=np.hypot(x,y); return np.sqrt(1+r)*np.sqrt(1+r-x)
for k in [1,2]:
 mu=np.sqrt(lam**2+1j*k*Om/nu)
 x=np.arange(-60,4000,0.5); y=np.arange(-80,80.01,0.125); X,Y=np.meshgrid(x,y,indexing='ij'); R=np.hypot(X,Y); R[R==0]=1e-3
 E=np.abs(kve(0,mu*R))*np.exp(lam*X-(mu*R).real)/(2*np.pi*nu); E[np.hypot(X,Y)<1e-2]=0
 dA=0.5*0.125; print('k=%d ||E||_L1=%.1f'%(k,E.sum()*dA))
 for s in [(100,0),(100,5),(1000,0),(1000,20),(300,-40)]:
   col=(W(X+s[0],Y+s[1])*E).sum()*dA/W(*s)      # column: sum over targets
   row=(E/W(s[0]-X,s[1]-Y)).sum()*dA*W(*s)       # row: sum over sources (target at s)
   print('  pt',s,' col %.1f row %.1f  sqrt %.1f'%(col,row,np.sqrt(col*row)))

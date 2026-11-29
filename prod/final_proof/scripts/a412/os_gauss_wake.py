# Temporal Orr-Sommerfeld for Gaussian wake deficit U=-exp(-y^2), lengths in b, velocity in u_d, Re=Re_w
import numpy as np, scipy.linalg as sl
def cheb(N):
  x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
  X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
N=120; L=8.0
D,x=cheb(N); y=L*np.arctanh(0.999*x)/np.arctanh(0.999)  # stretched
dydx=1/np.gradient(y,x); D1=np.diag(dydx)@D; D2=D1@D1; D4=D2@D2
U=-np.exp(-y**2); U2=D2@U
I=np.eye(N+1)
def ci(a,Re,sym):
  Lap=D2-a*a*I; A=(np.diag(U)@Lap-np.diag(U2))-(Lap@Lap)/(1j*a*Re); B=Lap.copy()
  # clamped BC psi=psi'=0 at both ends: replace rows
  for r,(row) in zip((0,1,N-1,N),(I[0],D1[0],D1[N],I[N])): A[r]=row; B[r]=0
  ev=sl.eigvals(A,B); ev=ev[np.isfinite(ev)&(abs(ev)<5)]; return ev[np.argmax(ev.imag)]
for Re in (5,10,20,40):
  best=max(((a,ci(a,Re,0)) for a in np.linspace(0.05,2.0,40)),key=lambda t:(t[0]*t[1].imag))
  band=[a for a in np.linspace(0.05,2.0,40) if ci(a,Re,0).imag>0]
  print('Re_w=%d  max omega_i=%.4f at alpha=%.2f (c_r=%.3f)  unstable alpha in [%s]'%(Re,best[0]*best[1].imag,best[0],best[1].real,('%.2f..%.2f'%(min(band),max(band))) if band else 'none'))

# 553: temporal Orr-Sommerfeld for Gaussian wake U(y) = -exp(-y^2) (deficit 1, width 1, frame moving with free stream), Re = d*b/nu
import numpy as np, scipy.linalg as sl
def cheb(N):
  x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
  X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def growth(alpha,Re,N=120,L=4.0):
  D,z=cheb(N); y=L*z/np.sqrt(1-z**2+1e-14); y[0],y[-1]=50,-50   # algebraic map
  dzdy=(1-z**2)**1.5/L; D1=np.diag(dzdy)@D; D2=D1@D1; D4=D2@D2
  U=-np.exp(-y**2); U2=(4*y**2-2)*np.exp(-y**2)*(-1)
  I=np.eye(N+1); Lap=D2-alpha**2*I
  A=(np.diag(U)@Lap-np.diag(U2)) - (Lap@Lap)/(1j*alpha*Re); B=Lap
  inner=slice(2,N-1)  # clamp: v=v'=0 at ends via row removal (crude)
  A=A[inner,inner]; B=B[inner,inner]
  c=sl.eigvals(A,B); c=c[np.isfinite(c)]; c=c[abs(c)<5]
  return (alpha*c.imag).max()
for Re in (5,10,20,40):
  g=max(growth(a,Re) for a in np.linspace(0.1,2.0,20)); print('Re=%g  max temporal growth (units d/b) %.4f'%(Re,g))
print('--- packet sliding through the band: total gain exponent = (d/b)*x * 2 * int g(s)/s ds, with (d/b)x = 4.9')
al=np.linspace(0.02,2.5,60); g=np.array([max(growth(a,19.7),0) for a in al])
I=np.trapezoid(g/al,al); print('int g(s)/s ds = %.3f  -> exponent %.2f, amplification %.1f'%(I,9.8*I,np.exp(9.8*I)))
print('unstable band upper s = %.2f'%al[g>1e-4].max())

# 220 §2: cylinder (no-penetration) correction to C_u^W.  u = H*g (whole plane, data on 1<=|y|<=R), H exact (ASM_N57V §1):
#   Psi11 = d1E + nu d1Phi, Psi12 = d2E + nu d2Phi, Psi22 = Phi - Psi11;  H = [[-Psi12,-Psi22],[Psi11,Psi12]]
# correction grad(phi): harmonic in r>1, d_r phi = -u.n on r=1, ->0.  On r=1: |grad phi| <= |f| + |Hilb f|, f = -xi.u(xi).
import numpy as np, sys
from scipy.special import k0e,k1e
nu=2/65; a=1/(2*nu); R=200.0
NT=int(sys.argv[1]) if len(sys.argv)>1 else 1024; r0=float(sys.argv[2]) if len(sys.argv)>2 else 1e-3
def Hmat(z1,z2):
    r=np.hypot(z1,z2); d=r-z1; ex=np.exp(-a*d)
    K0=k0e(a*r)*ex; K1=k1e(a*r)*ex          # e^{a z1} K_i(a r)
    c=1/(2*np.pi*nu)
    Phi=c*K0; P1=c*a*(K0-K1*z1/r); P2=-c*a*K1*z2/r
    E1=z1/(2*np.pi*r*r); E2=z2/(2*np.pi*r*r)
    p11=E1+nu*P1; p12=E2+nu*P2; p22=Phi-p11
    return -p12,-p22,p11,p12          # H11,H12,H21,H22
def W2(y1,y2):
    r=np.hypot(y1,y2); return (1+r)*(1+r-y1)
# y grid (polar about 0)
ry=1+np.concatenate([np.geomspace(r0,1,120),np.geomspace(1,R-1,260)[1:]])
ry=np.concatenate([[1+r0/3],ry]); ry=ry[ry<=R]
wr=np.zeros_like(ry); d=np.diff(ry); wr[:-1]+=d/2; wr[1:]+=d/2
NA=int(sys.argv[3]) if len(sys.argv)>3 else 720
ta=np.linspace(0,2*np.pi,NA,endpoint=False)+np.pi/NA*0.618; wa=2*np.pi/NA
th=np.linspace(0,2*np.pi,NT,endpoint=False); xi1=np.cos(th); xi2=np.sin(th)
msgn=-1j*np.sign(np.fft.fftfreq(NT))       # conjugate-function multiplier
accF=np.zeros(NT); accH=np.zeros(NT); accU=np.zeros(NT)
for i,rr in enumerate(ry):
    y1=rr*np.cos(ta); y2=rr*np.sin(ta); w=wr[i]*wa*rr/W2(y1,y2)   # quadrature weight * W^-2
    Z1=xi1[:,None]-y1[None,:]; Z2=xi2[:,None]-y2[None,:]
    H11,H12,H21,H22=Hmat(Z1,Z2)
    # f_y(theta) = xi.H(xi-y) (row vector in g-space): components fg1, fg2
    f1=xi1[:,None]*H11+xi2[:,None]*H21; f2=xi1[:,None]*H12+xi2[:,None]*H22
    t1=np.real(np.fft.ifft(msgn[:,None]*np.fft.fft(f1,axis=0),axis=0)); t2=np.real(np.fft.ifft(msgn[:,None]*np.fft.fft(f2,axis=0),axis=0))
    accF+=np.hypot(f1,f2)@w; accH+=np.hypot(t1,t2)@w
    # weight-1 |u| at xi (op-norm of H) for reference
    accU+=np.sqrt(0.5*(H11**2+H12**2+H21**2+H22**2)+0.5*np.sqrt(np.maximum(0,((H11**2+H12**2+H21**2+H22**2))**2-4*(H11*H22-H12*H21)**2)))@w
print('NT %d r0 %g NA %d'%(NT,r0,NA))
print('F = sup|u.n| on r=1 per G      : %.4f (at theta %.3f)'%(accF.max(),th[accF.argmax()]))
print('sup |Hilb f| on r=1 per G      : %.4f (at theta %.3f)'%(accH.max(),th[accH.argmax()]))
print('A = sup(|f|+|Hf|)               : %.4f'%((accF+accH).max()))
print('sup |u_wp| on r=1 (exact op) per G: %.4f'%accU.max())
np.save('cyl_%d.npy'%NT,np.array([accF,accH,accU]))

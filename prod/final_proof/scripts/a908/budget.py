"""908: the closing inequality with numbers.  F = |f| = 1, y = |z0|_+, s = |c| <= sqrt(y(1-y)).
 usage: budget.py bXX zeta4 R E [g6 g3 zeta4_0]    (g6, g3: bounds |v01|_6, |v02|_3 of the abstract steady part per unit y; parameters)"""
import sys,numpy as np
bXX,z4,R,E=map(float,sys.argv[1:5]);g6=float(sys.argv[5]) if len(sys.argv)>5 else 0.
import os;eta,nu,C0,Om=float(os.environ.get('ETA','.3')),.04,.002,.38316;T=2*np.pi/Om;j2,m,mu2=380**.5,120**.5,18.;cN=(4*eta*nu)**-.5
def osc(y):
    s=np.sqrt(y*(1-y));g=1+2*E*s;X=mu2*y*y
    for _ in range(200): X=mu2*y*y+g*np.sqrt(eta*X+C0*(j2*y)**2)
    dv=np.sqrt(X/nu);sup=np.sqrt((j2*y)**2+2*T*(m*y*dv+g*np.sqrt(eta*X+C0*(j2*y)**2)));return (.1709*sup**2*dv**2)**.25,dv,sup
Y=np.linspace(1e-4,1,2001);o=np.array([osc(y) for y in Y]);v4=o[:,0]+g6*Y;s=np.sqrt(Y*(1-Y));tot=4*bXX*s**2+2*cN*v4*2*s*z4+cN*v4**2;i=tot.argmax()
print('abstract part at y=1: |v~|_4 = %.1f, |grad v|_2 = %.1f, sup_t|v~|_2 = %.1f'%tuple(o[-1]));print('largest total at y=%.2f: explicit %.2e + mixed %.2e + abstract %.2e = b(1-R)^2 = %.2e'%(Y[i],4*bXX*s[i]**2,2*cN*v4[i]*2*s[i]*z4,cN*v4[i]**2,tot[i]));b=tot[i]/(1-R)**2;print('b = %.2e ; allowed |F(ubar)|_Z\' = 1/(4b) = %.2e'%(b,1/(4*b)))

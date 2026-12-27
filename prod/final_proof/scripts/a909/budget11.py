"""911: the closing inequality with the constants of the new multiplier.   F = |f| = 1, y = |z0|_+, s = |c| <= sqrt(y(1-y)).
   b (1-R)^2 = max_y [ 4 bXX s^2 + 4 cN cX y s + cN (v~4 + g4 y)^2 ] ,  cN = (4 eta nu)^(-1/2) ,  cX^2 = max int M |Jz|^2 / |z|_+^2 (const9.py) ,  g4 = bound of the steady abstract part per unit y (parameter)
 usage: budget11.py bXX R [g4 ...]"""
import sys,numpy as np
bXX,R=map(float,sys.argv[1:3]);G=[float(v) for v in sys.argv[3:]] or [0,60,120,200];eta,nu,C0,Om=.3,.04,.002,.38316;T=2*np.pi/Om;j2,m,mu2,cX,E,La=264**.5,120**.5,6.65,1664.,6.9,2.;cN=(4*eta*nu)**-.5
def osc(y):
    """Lemma V: gradient and L4 norm of the oscillating part of v = J z0 ;  La = |f| in the weak dual norm relative to the strong one"""
    s=np.sqrt(y*(1-y));g=La+2*E*s;X=mu2*y*y
    for _ in range(300): X=mu2*y*y+g*np.sqrt(eta*X+C0*(j2*y)**2)
    dv=np.sqrt(X/nu);sup=np.sqrt((j2*y)**2+2*T*(m*y*dv+g*np.sqrt(eta*X+C0*(j2*y)**2)));return (.1709*sup**2*dv**2)**.25,dv
Y=np.linspace(1e-4,1,2001);o=np.array([osc(y) for y in Y]);s=np.sqrt(Y*(1-Y));print('at y=1: |v~|_4 = %.1f, |grad v|_2 = %.1f'%tuple(o[-1]))
for g in G:
    v4=o[:,0]+g*Y;a,b_,c=4*bXX*s**2,4*cN*cX*Y*s,cN*v4**2;t=a+b_+c;i=t.argmax();b=t[i]/(1-R)**2;print('g4 = %4.0f : maximum at y=%.2f  explicit %.2e + mixed %.2e + abstract %.2e ; b = %.2e ; allowed |F| = 1/(4b) = %.2e'%(g,Y[i],a[i],b_[i],c[i],b,1/(4*b)))

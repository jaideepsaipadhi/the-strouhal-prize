"""907: constants for the steady part, energy norm -> L^{6/5} force.  Mean wake deficit D = U - e1 from the g6 orbit (r<48) and the outer solution / Gaussian wake (x>48).
 |D1 d1 v|_{6/5} <= |D1 x^-1/2|_3 |x^{1/2} d1 v|_2 ;  v2 = -int_0^y d1 v1 (odd in y) -> |v2 d2 D1|_{6/5} <= |x^-1/2 h|_{L^3_x} |x^{1/2} d1 v1|_2 , h(x) = | |y|^{1/2} d2 D1(x,.) |_{L^{6/5}_y(half) x2^{...}}
 |D2 d2 v|_{6/5} <= |D2|_3 |d2 v|_2 ;  |v1 d1 D|_{6/5} <= |d1 D |y||_{3} | v1/|y| |_2 not used: |d1D|_{3/2}|v|_6."""
import numpy as np
A,nu,F=2.02,.04,1.4
def wake(x0,x1=1e9,n=4000,ns=801):
    lx=np.linspace(np.log(x0),np.log(x1),n);x=np.exp(lx);s=np.linspace(-8,8,ns);ds=s[1]-s[0];w=np.sqrt(4*nu*x);d=A*x**-.5
    I=lambda f:(np.trapezoid(f*x,lx))
    g=np.exp(-s*s);D1=(I(d**3*x**-1.5*w)*(g**3).sum()*ds)**(1/3)                                        # |D1 x^-1/2|_3
    hs=((np.abs(s)**.6*(2*np.abs(s)*g)**1.2).sum()*ds)**(5/6)                                             # over both halves (l^{6/5} sum of halves <= full |d1v1|_{L2})
    h=d*w**(.5+5/6-1)*hs;H=(I(x**-1.5*h**3))**(1/3)
    D2=(I((d/(2*x)*w)**3*w)*(np.abs(s*g)**3).sum()*ds)**(1/3);src=F/(2*np.pi)*(2*np.pi/x0)**(1/3)*(3/8)**(1/3)     # wake part, source part s y/r^2 (angular mean of |sin|^3 ~ .42)
    d1D=(I((d/x*1.)**1.5*w)*(np.abs((s*s-.5)*g)**1.5).sum()*ds)**(2/3)
    return D1,H,D2+src,d1D
for x0 in (10,20,48,200): print('x > %3d: |D1 x^-1/2|_3 = %.3f ; |x^-1/2 h|_3 = %.3f ; |D2|_3 = %.3f ; |d1 D1|_{3/2} = %.3f'%((x0,)+wake(x0)))

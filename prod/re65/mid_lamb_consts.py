# mid_lamb_: evaluates the closed-form majorants of mid_lamb_CONST.md (float, <1 s). No grid, no quadrature.
from math import *
nu=0.04; a=1/(2*nu); b=a/4; rho=200.0; r0=1/a
def M(z0):  # mid_k0grad sec.1 hand formula
    return (sqrt(pi/2)*(16/(e**2*z0)+4/e+sqrt(2/z0)*(3/e)**1.5)
            +sqrt(pi/8)*(2+sqrt(2/(e*z0)))+(sqrt(pi/2)+z0**-0.5)*(2+2*sqrt(2/(e*z0))))
C2_1=a**1.5*M(1.0)/pi; C2_far=a**1.5*M(1250.0)/pi
c1=(a/pi)*sqrt(2/e)*(sqrt(pi/2)+1.0); c2=2*sqrt(2)*nu*C2_1
# near kernel
G1=0.30; G2=0.052; GQ=0.275
DS=(log(2)-0.5772156649)*4*e**2 + e*(GQ+2*2*G1+2*sqrt(2)*G1+4*G2)
Nint=(e**2*(4*pi/2+(4+2*sqrt(2))*2*pi)+DS*pi+2*pi*e)/pi
I=Nint*(1+r0/(1+rho-r0))*(1+2*r0)/sqrt(1+rho)
# Laplace
Wx=sqrt(2)*(1+rho)
II_out=(16+4/3)*rho**-1.5*Wx
II_2a=(2/sqrt(1+rho))*(2*log(a*rho/2)+4*sqrt(rho))
# wake |y|>=rho/2
S1=sum(2**(1-j)*sqrt(1+2**j) for j in range(200))
S2=sum(2**(1-j)*log((1+2**j)*rho/r0) for j in range(200))
pre=(1+1/rho)/sqrt(1+rho)
IIIa=pre*(c1*pi**1.5*sqrt(2*rho/b)*S1 + c2*pi**1.5*(2*b)**-0.5*S2)
# wake |y|<rho/2
A=6.13*sqrt(3*pi*rho/b)+8*sqrt(1+rho/2)
IIIb=sqrt(1+rho)*(2*c1/rho+c2*(2/rho)**1.5)*A
print("M(1)=%.4f C2(z>=1/a)=%.3f C2(z>=100)=%.3f c1=%.4f c2=%.4f"%(M(1),C2_1,C2_far,c1,c2))
print("N_near=%.2f I=%.3f II_out=%.3f II_2a=%.3f S1=%.4f S2=%.4f IIIa=%.2f A=%.2f IIIb=%.2f"%(Nint,I,II_out,II_2a,S1,S2,IIIa,A,IIIb))
print("C_Lamb(200) <= %.1f"%(I+II_out+II_2a+IIIa+IIIb))

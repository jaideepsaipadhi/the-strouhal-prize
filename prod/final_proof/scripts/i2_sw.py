# item 2: weighted cross-term integrals for the exact 2-D Oseenlet (float, IND)
import numpy as np, sys
from scipy.special import k0e,k1e
nu=2/65; D=1.3635; A=D/np.sqrt(4*np.pi*nu)
def E(r,t):
    x=r*np.cos(t); y=r*np.sin(t); z=r/(2*nu); ex=np.exp((x-r)/(2*nu))
    g=ex*k0e(z)/(2*np.pi*nu); g1=ex*k1e(z)/(2*np.pi*nu)
    gx=g/(2*nu)-g1/(2*nu)*x/r; gy=-g1/(2*nu)*y/r
    u1=D*(g - x/(2*np.pi*r*r) - nu*gx); u2=D*(-y/(2*np.pi*r*r)-nu*gy); return u1,u2
Nt=int(sys.argv[1]) if len(sys.argv)>1 else 40000
# theta grid clustered at 0: t = pi*s^3-ish mapping
s=(np.arange(Nt)+0.5)/Nt; t=np.pi*s**3; dt=3*np.pi*s**2/Nt   # t in (0,pi); symmetric -> x2
R0=200.
xi=np.linspace(0,np.log(R0),3001); hx=xi[1]-xi[0]; wq=np.full(xi.size,hx); wq[[0,-1]]*=0.5
IW=0; supWE=0; supr=0; Irows={}
for i,X in enumerate(xi):
    r=np.exp(X); u1,u2=E(r,t); e2=u1*u1+u2*u2; x=r*np.cos(t)
    W2=(1+r)*(1+r-x)
    IW+=wq[i]*r*r*2*np.sum(r*e2/W2*dt)
    supWE=max(supWE,np.max(np.sqrt(e2*W2))); supr=max(supr,np.max(np.sqrt(r*e2)))
    for Rc in (10,50,100):
        if r<=Rc: Irows[Rc]=IW
print("A",A,"sup_{r<=200} r^1/2|E|",supr,"sup W|E|",supWE)
print("I_W(R) = int r|E|^2/W^2 dA :",{k:v for k,v in Irows.items()},"R0=200:",IW)
# analytic majorant with |E|<=A r^-1/2: A^2 int_1^R 2 pi r/((1+r) sqrt(1+2r)) dr
from scipy.integrate import quad
for Rc in (10,50,100,200): print(Rc,"majorant",A*A*quad(lambda r:2*np.pi*r/((1+r)*np.sqrt(1+2*r)),1,Rc)[0])

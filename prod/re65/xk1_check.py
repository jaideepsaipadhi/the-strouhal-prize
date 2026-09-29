# xk1 tiny check (seconds): Fourier-plane formula for W_m(y)=int_{r>R} zeta_m(x) G_k(x-y) dA
import numpy as np, mpmath as mp
from scipy import integrate, special as sp
nu=0.5; lam=1/(2*nu); kOm=0.38249; le=1j*kOm; R=2.0
mu=np.sqrt(lam**2+2*lam*le)
def rho_w(s):
    a=nu*s*s+le; w=np.sqrt(a*a+s*s); r=(w-a)/(-1j*s)
    if abs(r)>1: w=-w; r=(w-a)/(-1j*s)
    return r,w
def What(m,j,r0):   # Fourier coeff j (in theta_y) of W_m at |y|=r0<=R
    M=abs(m)
    f=lambda s: (lambda rw: sp.jv(M-1,s*R)*sp.jv(j,s*r0)*rw[0]**abs(m+j)/rw[1])(rho_w(s))
    tot=0
    for a,b in [(0,0.38),(0.38,5),(5,50),(50,400)]:
        for part in (np.real,np.imag):
            v=integrate.quad(lambda s: part(f(s)),a,b,limit=2000,epsabs=1e-13)[0]
            tot+= v if part is np.real else 1j*v
    return (-1j)**M*1j**j*R**(1-M)*tot

def direct0(m):  # x0=0: (1/nu) int_R^inf r^{1-|m|} I_m(lam r) K_0(mu r) dr (scaled Bessels)
    M=abs(m)
    f=lambda r: r**(1-M)*sp.ive(M,lam*r)*sp.kve(0,mu*r)*np.exp(lam*r-mu*r)/nu
    return sum(integrate.quad(lambda r:p(f(r)),R,np.inf,limit=500,epsabs=1e-14)[0]*c for p,c in((np.real,1),(np.imag,1j)))
def direct(m,x0,rmax=400,nr=4000,nt=512):
    M=abs(m); x,wg=np.polynomial.legendre.leggauss(nr)
    # map r in [R,rmax] with log spacing via substitution r=R*exp(t)
    T=np.log(rmax/R); t=(x+1)/2*T; r=R*np.exp(t); wr=wg*T/2*r
    th=np.arange(nt)*2*np.pi/nt
    rr,tt=np.meshgrid(r,th,indexing='ij')
    z1=rr*np.cos(tt)-x0[0]; z2=rr*np.sin(tt)-x0[1]; d=np.hypot(z1,z2)
    Gv=np.exp(lam*z1-mu*d)*sp.kve(0,mu*d)/(2*np.pi*nu)
    I=(rr**(1-M)*np.exp(-1j*m*tt)*Gv).sum(1)*2*np.pi/nt
    return (I*wr).sum()
for m in (3,-3,4):
    print(m,'origin: formula',What(m,0,0.0),' radial',direct0(m), ' 2D',direct(m,(0,0)))
x0=(0.5,0.3); r0=np.hypot(*x0); t0=np.arctan2(x0[1],x0[0])
for m in (3,-4):
    fw=sum(What(m,j,r0)*np.exp(1j*j*t0) for j in range(-20,21))
    print(m,'x0: formula',fw,' 2D',direct(m,x0))

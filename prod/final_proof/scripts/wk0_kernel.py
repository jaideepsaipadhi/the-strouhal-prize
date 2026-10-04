# wk0_kernel.py -- k=0 steady Oseen tensor gradient dE (exact, closed form) + anisotropic-norm majorants.
# FLOAT / INDICATIVE. Usage: python wk0_kernel.py [R1]
import numpy as np, sys, json
from scipy.special import k0e, k1e
nu=2/65; a=1/(2*nu); c=1/(2*np.pi*nu); F=1.362  # drag plug-in (C_D=1.36, Re=65) ASSUMED
def dE(z1,z2):
    """returns D[i][j][l] = d_l E_ij (arrays).  E11=G-d1Phi-nu d1G, E12=E21=-d2Phi-nu d2G, E22=d1Phi+nu d1G"""
    r=np.maximum(np.hypot(z1,z2),1e-12); t=a*r; ex=np.exp(a*(z1-r))
    K0=k0e(t)*ex; K1=k1e(t)*ex           # e^{a z1} K_n(a r)
    x=(z1,z2); d=lambda i,l: 1.0 if i==l else 0.0
    g=lambda i: -a*K1*x[i]/r             # e^{a z1} d_i K0
    K1p=-K0-K1/t
    def gg(i,l): return -a*(K1p*a*x[i]*x[l]/r**2 + K1*(d(i,l)/r - x[i]*x[l]/r**3))
    G1=lambda i: c*(a*d(i,0)*K0+g(i))
    G2=lambda i,l: c*(a*a*d(i,0)*d(l,0)*K0 + a*d(i,0)*g(l) + a*d(l,0)*g(i) + gg(i,l))
    P2=lambda i,l: (d(i,l)*r**2-2*x[i]*x[l])/(2*np.pi*r**4)
    D=[[[None]*2 for _ in range(2)] for _ in range(2)]
    for l in range(2):
        D[0][0][l]=G1(l)-P2(0,l)-nu*G2(0,l)
        D[0][1][l]=D[1][0][l]=-P2(1,l)-nu*G2(1,l)
        D[1][1][l]=P2(0,l)+nu*G2(0,l)
    return D
def Eval(z1,z2):
    r=np.hypot(z1,z2); t=a*r; ex=np.exp(a*(z1-r)); K0=k0e(t)*ex; K1=k1e(t)*ex
    G=c*K0; G_1=c*(a*K0-a*K1*z1/r); G_2=c*(-a*K1*z2/r)
    P1=z1/(2*np.pi*r**2); P2=z2/(2*np.pi*r**2)
    return [[G-P1-nu*G_1, -P2-nu*G_2],[-P2-nu*G_2, P1+nu*G_1]]
def selftest():
    h=1e-5; err=0
    for (z1,z2) in [(3.,.4),(-2.,1.),(50.,1.),(0.3,-.2)]:
        D=dE(np.array(z1),np.array(z2))
        for i in range(2):
            for j in range(2):
                for l,(e1,e2) in enumerate([(h,0),(0,h)]):
                    fd=(Eval(z1+e1,z2+e2)[i][j]-Eval(z1-e1,z2-e2)[i][j])/(2*h)
                    err=max(err,abs(fd-D[i][j][l])/(abs(fd)+1e-8))
    # divergence-free and PDE check on column j: -nu Lap E + d1 E + grad q = delta e_j (only div checked)
    z1,z2=np.array(7.),np.array(.5); D=dE(z1,z2)
    div=max(abs(D[0][j][0]+D[1][j][1]) for j in range(2))
    return err,div
# weights
W =lambda y1,y2:np.sqrt((1+np.hypot(y1,y2))*(1+np.hypot(y1,y2)-y1))
def w2(y1,y2,g):   # anisotropic u2 weight: W*((1+r)/(1+s))^{g/2}/L ; g=1 -> (1+r)
    r=np.hypot(y1,y2); return W(y1,y2)*((1+r)/(1+r-y1))**(g/2)
def vbar(y1,y2):   # Oseen far wake, drag F: deficit+wake v2 (y1>0) + potential source. ASSUMED plug-in
    r=np.maximum(np.hypot(y1,y2),1e-9); p=y1>0; x=np.where(p,y1,1.)
    eta=y2/np.sqrt(4*nu*x); gs=np.exp(-eta**2)
    v1=np.where(p,-F/np.sqrt(4*np.pi*nu*x)*gs,0)+F*y1/(2*np.pi*r**2)
    v2=np.where(p,-F/(2*np.sqrt(np.pi))*eta*gs/x,0)+F*y2/(2*np.pi*r**2)
    return v1,v2
def grid(X1,X2,Rmax):
    rho=np.concatenate([np.geomspace(1e-3,Rmax,700)])
    u=np.linspace(-1,1,2401); th=np.pi*np.sign(u)*(1-np.cos(np.pi*u/2)**0.0)  # placeholder
    # angular grid dense near 0 and pi (wakes of kernel and of sources on the axis)
    s=np.linspace(0,1,1601)
    half=np.concatenate([1e-5*np.geomspace(1,1e5*np.pi/2,800), np.pi-1e-5*np.geomspace(1e5*np.pi/2,1,800)[1:]])
    half=np.concatenate([[0],half[half<np.pi],[np.pi]])
    th=np.concatenate([-half[::-1],half[1:]])
    return rho,th
def integrate(X1,X2,fun,Rmax):
    rho,th=grid(X1,X2,Rmax); P,T=np.meshgrid(rho,th,indexing='ij')
    z1=P*np.cos(T); z2=P*np.sin(T); y1=X1-z1; y2=X2-z2
    val=fun(z1,z2,y1,y2)*P
    return np.trapezoid(np.trapezoid(val,th,axis=1),rho)

"""373: nonlinear far-wake model (boundary-layer, k=0 deficit + k=1 street, Reynolds-stress coupling), marched x=60->300.
Reference: fine FD in eta. Test: same dynamics projected each RK stage onto 1 erf-free Hermite span (+const) of size n. Seconds."""
import numpy as np
from numpy.polynomial.hermite_e import hermevander
nu=2/65; Om=0.4392314457
eta=np.linspace(-30,30,1201); de=eta[1]-eta[0]
def d1(f): g=np.gradient(f,de); return g
def d2(f): g=np.zeros_like(f); g[1:-1]=(f[2:]-2*f[1:-1]+f[:-2])/de**2; return g
def cumint(f): c=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*de)]); return c-c[len(c)//2]
def rhs(x,u,w):
    s=np.sqrt(nu*x)                                   # d_y = d_eta/s ; d_x|y = d_x|eta - eta/(2x) d_eta
    uy=d1(u)/s; uyy=d2(u)/s**2; wy=d1(w)/s; wyy=d2(w)/s**2
    # deficit: (1-u) u_x - v u_y = nu u_yy - c d_y |w|^2 ; v = int_0^y u_x dy  (solve u_x by fixed point, 2 its)
    RS=-0.5*d1(np.abs(w)**2)/s
    ux=nu*uyy+RS
    for _ in range(3):
        v=cumint(ux)*s; ux=(nu*uyy+RS+v*uy)/(1-u)
    wx=(nu*wyy-1j*Om*w)/(1-u)
    # convert d_x at fixed y into d_x at fixed eta
    return ux+eta/(2*x)*d1(u), wx+eta/(2*x)*d1(w)
def march(P=None, x0=60., x1=300., N=4000):
    u=0.12*np.exp(-eta**2/4)*(1+0.2*eta**2/4); g=lambda a: np.exp(-(eta-a)**2/4)
    w=0.08*(g(1.5)-g(-1.5))+0.02j*eta*np.exp(-eta**2/3)
    if P is not None: u,w=P@u,P@w
    h=(x1-x0)/N; x=x0
    for i in range(N):
        k1=rhs(x,u,w); k2=rhs(x+h/2,u+h/2*k1[0],w+h/2*k1[1]); k3=rhs(x+h/2,u+h/2*k2[0],w+h/2*k2[1]); k4=rhs(x+h,u+h*k3[0],w+h*k3[1])
        u=u+h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); w=w+h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); x+=h
        if P is not None: u,w=P@u,P@w
    return u,w
ur,wr=march()
print("reference at x=300: |u|max %.3e |w|max %.3e" % (np.abs(ur).max(), np.abs(wr).max()))
for s in (1.0,0.8):
    for n in (10,20,30,40):
        V=hermevander(eta/s,n-1)*np.exp(-(eta/s)**2/4)[:,None]
        Q,_=np.linalg.qr(V); P=Q@Q.T
        u,w=march(P)
        print(f"s={s} n={n}: rel err u {np.abs(u-ur).max()/np.abs(ur).max():.1e}  w {np.abs(w-wr).max()/np.abs(wr).max():.1e}")

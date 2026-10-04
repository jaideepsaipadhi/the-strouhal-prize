# 242: size of the k=2 source J(psi_1,omega_1) for a k=1 mode e^{iax}f(y) (frozen-x, local-alpha BS), relative to the modulus bound
# |u_1|_sup * |grad omega_1|.  Profiles: flux mode G, and G + first odd/even Hermite mixes.  IND.
import numpy as np
nu=2/65; x=200.0; w=np.sqrt(nu*x); a=0.43639
y=np.linspace(-40,40,4001); h=y[1]-y[0]; eta=y/w
E=np.exp(-a*np.abs(y[:,None]-y[None,:]))/(2*a)*h
def src(f):
    psi=-E@f; dpsi=np.gradient(psi,h); df=np.gradient(f,h)
    J=1j*a*(dpsi*f-psi*df)             # e^{2iax} coefficient of u.grad omega (sign conv. irrelevant for modulus)
    u=np.sqrt(np.abs(dpsi)**2+a**2*np.abs(psi)**2); gw=np.sqrt(a**2*np.abs(f)**2+np.abs(df)**2)
    rho=np.exp(eta**2/4)
    H=lambda g: np.sqrt(np.sum(np.abs(g)**2*rho)*h/w)
    return np.max(np.abs(J)), u.max()*gw.max(), H(J), u.max()*H(np.sqrt(a**2*abs(f)**2+abs(df)**2))
G=np.exp(-eta**2/4)
for name,f in [('G',G),('(eta^2/2-1)G+0.3G^{1/2}',(eta**2/2-1)*G+0.3*np.exp(-eta**2/8)),('G*e^{0.5 i eta}',G*np.exp(0.5j*eta))]:
    s,m,hj,hm=src(f.astype(complex)); print(f"{name:28s} sup|J|/modulus {s/m:.3f}   ||J||_H/(sup|u| ||grad w||_H) {hj/hm:.3f}")

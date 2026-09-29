# mid_k0Fxs_lib.py -- cell-enclosure majorant for T_A, T_B of mid_k0Fx_EXTERIOR (item mid-k0Fx-supx)
# H(z) = Gam*(g1 + c*nu*g2)/(2 pi nu)  (c=1: T_A integrand, c=0: T_B integrand), hand majorants of FNORM (i)/(ii).
# Lemma C (mid_k0Fxs_SUPX.md): for |z'-z|<=eps,  H(z') <= Heps(z) := monotone enclosure with
#   rho in [rl, rho+eps], rl=max(rho-eps, rmin);  sqrt d in [sqrt d - eps/sqrt(2 rl), sqrt d + eps/sqrt(2 rl)] (clipped at 0).
# Lemma Q: T(x') <= sum_j ell * H_{ex+ey}(xc - y_j) for all x' with |x'-xc|<=ex (ey = ell/2 = half arc of panel j).
import numpy as np
nu=0.04; a=1/(2*nu); Om=0.38249
def pars(k):
    kap=k*Om; beta=np.sqrt(a*a+1j*kap/nu); b=beta.real
    return dict(b=b, dl=b-a, kp=abs(beta-a), B=abs(beta))
def Hmaj(rl, ru, dl_, du, R, P, c):
    """upper bound of H over rho in [rl,ru], d in [dl_,du]: every factor monotone (see SUPX §2)."""
    b,dl,kp,B=P['b'],P['dl'],P['kp'],P['B']
    tl=b*rl
    E=np.exp(-a*dl_-dl*rl)*np.sqrt(np.pi/(2*tl))      # decreasing in rho and d
    K0=E; K10=E/(2*tl); K1=E*(1+1/(2*tl))
    s=np.sqrt(2*du/rl)                                   # increasing in d, decreasing in rho
    g1=a*K10+a*(du/rl)*K0+kp*K1+B*s*K1
    g2=(kp+a*s)**2*K0+2*a*B*K10+2*B/rl*K1
    Gam=(1+ru/R)*(1+du)
    return Gam*(g1+c*nu*g2)/(2*np.pi*nu)
def Tcell(k, R, r, t, ex, N, c, rmin=None):
    """rigorous (modulo float rounding) upper bound of T over the disc |x-xc|<=ex, xc=(r cos t, r sin t)."""
    P=pars(k); Rb=R-1.0
    ph=(np.arange(N)+0.5)*2*np.pi/N; ell=2*np.pi*Rb/N; ey=ell/2   # chord <= arc: |y-y_j| <= ey
    eps=ex+ey
    if rmin is None: rmin=max(r-ex-Rb,1.0)
    z1=r*np.cos(t)-Rb*np.cos(ph); z2=r*np.sin(t)-Rb*np.sin(ph)
    rho=np.hypot(z1,z2); d=np.maximum(rho-z1,0.0)
    rl=np.maximum(rho-eps,rmin); ru=rho+eps
    sq=np.sqrt(d); w=eps/np.sqrt(2*rl)
    dlo=np.maximum(sq-w,0.0)**2; dhi=(sq+w)**2
    return float(np.sum(Hmaj(rl,ru,dlo,dhi,R,P,c))*ell)*(1+1e-9)
def Tpoint(k,R,r,t,N,c):   # float point value (same as mid_k0Fx_refine) for comparison
    P=pars(k); Rb=R-1.0; ph=(np.arange(N)+0.5)*2*np.pi/N; ell=2*np.pi*Rb/N
    z1=r*np.cos(t)-Rb*np.cos(ph); z2=r*np.sin(t)-Rb*np.sin(ph); rho=np.hypot(z1,z2); d=np.maximum(rho-z1,0)
    return float(np.sum(Hmaj(rho,rho,d,d,R,P,c))*ell)

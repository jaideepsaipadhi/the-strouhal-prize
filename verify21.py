"""Verify van Baalen's integral formulation (2.1)-(2.3) at n=0 numerically: build (u,v,ω) from the kernel formulas
for test R,S (P = ∂xR + ∂yS, Q = -∂yR + ∂xS, Fourier ∂y -> -ik), zero data at x0=0, and check the PDE residuals."""
import numpy as np
from scipy.integrate import cumulative_trapezoid as ct
x=np.linspace(0,40,80001); dx=x[1]-x[0]
def J1(Kt,f):   # ∫_0^x K(x-x~) f(x~) dx~  via direct convolution (FFT-free, small)
    out=np.zeros_like(x,dtype=complex)
    Kv=Kt(x)
    from scipy.signal import fftconvolve
    c=fftconvolve(Kv,f)[:len(x)]*dx
    return c - 0.5*dx*(Kv[0]*f + Kv*f[0])   # trapezoid endpoint correction
def J2(Kt,f):   # ∫_x^∞ K(x~-x) f(x~) dx~
    return J1(Kt,f[::-1])[::-1]
res={}
for k in [0.3,1.0,2.5]:
    L0=np.sqrt(1+4*k*k); Lm=(1-L0)/2; Lp=(1+L0)/2; s=np.sign(k)
    Rr=np.exp(-(x-3)**2)*np.exp(-k*k); Ss=0.7*np.exp(-(x-3.5)**2)*np.exp(-k*k)
    d=lambda f: np.gradient(f,dx,edge_order=2)
    P=d(Rr)-1j*k*Ss; Q=1j*k*Rr+d(Ss)
    K1=lambda t:np.exp(Lm*t); K2=lambda t:-1j*k*np.exp(Lm*t)/L0; K3=lambda t:k*k*np.exp(Lm*t)/(L0*Lp)
    K6=lambda t:Lm/L0*np.exp(Lm*t); K8=lambda t:k*k*np.exp(Lm*t)/(L0*Lm)
    K12=lambda t:np.exp(-abs(k)*t); K13=lambda t:abs(k)*np.exp(-abs(k)*t)/(1j*k)
    E=lambda K:(lambda t:np.exp(-t)*K(t))
    w=-J1(K2,Q)-J1(K6,P) - J2(E(lambda t:K1(t)+K6(t)),P)-J2(E(K2),Q)
    u=-J1(K8,Q)-J1(K12,Q)+J1(K2,P)+J2(K12,Q)+J2(E(K2),P)-J2(E(K3),Q)+Ss
    v= J1(K13,Q)-J2(K13,Q)-Rr + w
    q=d(P)-1j*k*Q
    i=slice(2000,60000)
    sc=np.abs(q[i]).max()
    cand={'vort: dx w - (dxx-k2)w + q':d(w)-(d(d(w))-k*k*w)+q, 'vort: ... - q':d(w)-(d(d(w))-k*k*w)-q,
          'div: dx u - ik v':d(u)-1j*k*v, 'curl A: w = -ik u... (w=∂yu-∂xv)':w-(-1j*k*u-d(v)), 'curl B: w=∂xv-∂yu':w-(d(v)+1j*k*u)}
    res[k]={n:np.abs(r[i]).max()/sc for n,r in cand.items()}
for k,r in res.items(): print(k, {n:f'{v:.1e}' for n,v in r.items()})

print('--- direct from ω±, u± (text formulas p.305-306) and S rows ---')
for k in [0.3,1.0,2.5]:
    L0=np.sqrt(1+4*k*k); Lm=(1-L0)/2; Lp=(1+L0)/2; s=np.sign(k); a=abs(k)
    Rr=np.exp(-(x-3)**2)*np.exp(-k*k); Ss=0.7*np.exp(-(x-3.5)**2)*np.exp(-k*k)
    d=lambda f: np.gradient(f,dx,edge_order=2)
    P=d(Rr)-1j*k*Ss; Q=1j*k*Rr+d(Ss); qp=Lp*P-1j*k*Q; qm=Lm*P-1j*k*Q
    wp= P/L0 - J2(lambda t:np.exp(-Lp*t),qp)/L0          # e^{Λ+(x-x~)} = e^{-Λ+ t}, t=x~-x
    wm= -P/L0 - J1(lambda t:np.exp(Lm*t),qm)/L0
    up=(P+1j*k*Ss+a*Rr)/(2j*k) + J2(lambda t:1j*k*np.exp(-a*t)/(1j*k),Q)
    um=(P+1j*k*Ss-a*Rr)/(2j*k) - J1(lambda t:1j*k*np.exp(-a*t)/(1j*k),Q)
    w=wp+wm; u=1j*k*wp/Lp+1j*k*wm/Lm+up+um; v=wp+wm-1j*s*up+1j*s*um
    q=d(P)-1j*k*Q; i=slice(2000,60000); sc=np.abs(q[i]).max()
    r1=d(w)-(d(d(w))-k*k*w)+q; r2=d(u)-1j*k*v; r3=w-(d(v)+1j*k*u)
    print(k, f'vort {np.abs(r1[i]).max()/sc:.1e}  div {np.abs(r2[i]).max()/sc:.1e}  curl {np.abs(r3[i]).max()/sc:.1e}')
    # compare with (2.2)-(2.3) assembled u, v used in the tally
    K2=lambda t:-1j*k*np.exp(Lm*t)/L0; K3=lambda t:k*k*np.exp(Lm*t)/(L0*Lp); K6=lambda t:Lm/L0*np.exp(Lm*t); K1=lambda t:np.exp(Lm*t)
    K8=lambda t:k*k*np.exp(Lm*t)/(L0*Lm); K12=lambda t:np.exp(-a*t); K13=lambda t:a*np.exp(-a*t)/(1j*k); E=lambda K:(lambda t:np.exp(-t)*K(t))
    u22=-J1(K8,Q)-J1(K12,Q)+J1(K2,P)+J2(K12,Q)+J2(E(K2),P)-J2(E(K3),Q)+Ss
    w22=-J1(K2,Q)-J1(K6,P)-J2(E(lambda t:K1(t)+K6(t)),P)-J2(E(K2),Q)
    v22=J1(K13,Q)+J2(K13,Q)-Rr+w22
    print('    (2.2) vs direct: u', f'{np.abs((u22-u)[i]).max()/np.abs(u[i]).max():.2e}', ' v', f'{np.abs((v22-v)[i]).max()/np.abs(v[i]).max():.2e}', ' w', f'{np.abs((w22-w)[i]).max()/np.abs(w[i]).max():.2e}')

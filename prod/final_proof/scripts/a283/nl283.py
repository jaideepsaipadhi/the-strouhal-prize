# 283 §1: Lemma NL audit. numpy float, IND. usage: python3 nl283.py   (< 30 s)
# (1) resolvent of the local kernel: min_xi |lam^2 - xi^2| vs |lam|^2 (274 Referee R4 mechanism)
# (2) exact identity psi = psi_loc + psi_B + psi_E (per y-Fourier mode) checked by quadrature
# (3) counterexample to the ball form of Lemma NL (non-oscillating h_k in the graded space)
# (4) envelope-class band bound delta(xi)
import numpy as np, os
nu=2/65; R=float(os.environ.get("R0","200"))
lam=lambda k,Om:(1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
print("(1) resolvent: Re lam^2, min_xi|lam^2-xi^2|/|lam|^2, R4's claimed |lam|^2/(2 kappa |Im lam|)")
xi=np.linspace(0,20,2000001)
for Om in (0.45660,0.4365432):
    for k in (1,2,3,5,8):
        l=lam(k,Om); m=np.min(np.abs(l*l-xi**2))
        print(f"  Om={Om} k={k}: lam={l:.5f} Re lam^2={(l*l).real:+.4f} ratio={m/abs(l)**2:.6f} R4-factor={abs(l)**2/(2*(-l.real)*abs(l.imag)):.1f}")
# (2) identity. F(x,xi) slowly varying; psi_hat(x) = -(1/2|xi|) int_R^inf e^{-|xi||x-x'|} e^{lam x'} F dx'
Om=0.45660; l=lam(1,Om); kap=-l.real; mu=1.66e-3
L=12000.0; n=1200001; xs=R+np.linspace(0,L,n); dx=xs[1]-xs[0]
Ff=lambda x:np.exp(mu*(x-R))*(1+0.3*np.sin(0.01*(x-R)))/x
dF=lambda x:np.exp(mu*(x-R))*(mu*(1+0.3*np.sin(0.01*(x-R)))/x+0.003*np.cos(0.01*(x-R))/x-(1+0.3*np.sin(0.01*(x-R)))/x**2)
def trap(y): return dx*(y.sum()-0.5*(y[0]+y[-1]))
print("(2) identity psi = loc + B + E (rel. error)")
for a in (0.05,0.3,1.0):
    for x in (R+50,R+700):
        ker=np.exp(-a*np.abs(x-xs)); w=np.exp(l*xs)
        ex=-trap(ker*w*Ff(xs))/(2*a)
        loc=np.exp(l*x)*Ff(x)/(l*l-a*a)
        B=np.exp(l*R)*np.exp(-a*(x-R))*Ff(R)/(2*a*(l+a))
        m1=xs<=x; m2=~m1
        Im=trap(np.where(m1,ker*w*dF(xs),0)); Ip=trap(np.where(m2,ker*w*dF(xs),0))
        E=(Im/(l+a)+Ip/(l-a))/(2*a)
        print(f"  xi={a} x={x:.0f}: |exact-(loc+B+E)|/|exact| = {abs(ex-(loc+B+E))/abs(ex):.2e}   |E|/|loc|={abs(E)/abs(loc):.3g}  |B|/|loc|={abs(B)/abs(loc):.3g}")
# (3) counterexample: omega_hat(x,xi) = e^{-sig s} (no e^{lam x} oscillation); in the graded space (A_k(s) = e^{-sig s})
print("(3) ball-form counterexample: omega_hat = e^{-sig s}; |u_exact-u_loc|/|u_loc| (u = i xi psi)")
sig=1e-3
for a in (0.05,0.1,0.3,0.5):
    x=R+1000; ker=np.exp(-a*np.abs(x-xs)); om=np.exp(-sig*(xs-R))
    ex=-trap(ker*om)/(2*a); loc=np.exp(-sig*(x-R))/(l*l-a*a)
    print(f"  xi={a}: ratio={abs(ex-loc)/abs(loc):.3g}   (formula |sig^2-lam^2|/|xi^2-sig^2| = {abs(sig**2-l*l)/abs(a*a-sig**2):.3g})")
# (4) envelope class band bound:  |u_E| <= eps*P*e^{-gam s} * 0.5*(1/(|Im lam|(xi-gam)) + 1/(|Im lam|(xi+gam)))
#     local majorant scale |xi| P/(xi^2+|lam|^2) ;  delta(xi) = ratio
print("(4) envelope-class relative band bound delta(xi), eps = mu_k + C_eta/R0 (C_eta = 2, IND)")
for k in (1,2,3,4):
    l=lam(k,Om); gam=4.75e-3 if k==1 else -l.real; eps=(1.66e-3 if k==1 else 0)+2/R
    xx=np.linspace(2*gam,3,200000)
    d=eps*0.5*(1/(abs(l.imag)*(xx-gam))+1/(abs(l.imag)*(xx+gam)))*(xx**2+abs(l)**2)/xx
    i=np.argmin(d); x01=xx[np.argmax(d<=0.1)]; x02=xx[np.argmax(d<=0.2)]
    print(f"  k={k}: min delta={d[i]:.4f} at xi={xx[i]:.3f} (274 value 2eps/|lam|={2*eps/abs(l):.4f}); delta<=0.1 for xi>={x01:.3f}; <=0.2 for xi>={x02:.3f}; delta(0.05)={np.interp(0.05,xx,d) if 0.05>xx[0] else float('nan'):.3g}")

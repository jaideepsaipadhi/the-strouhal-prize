# 37 §3: modes needed to resolve S=psi(D/Lam) output, psi=exp(-|eta|^4)  (FLOAT, INDICATIVE growth constant).
# Growth: |S w(x+iy)| <= ||w||_inf * Gm(Lam|y|), Gm(t) := (1/2pi) int_0^inf u (1+u^2)^2 exp(-u^4+u t) du * c_Sob,
#   (Fourier-side majorant; c_Sob=1 used -- INDICATIVE).  Chebyshev on element half-length a (Bernstein ellipse rho):
#   |c_n| <= 2 Gm(Lam a (rho-1/rho)/2) rho^-n ; angular Fourier at radius r: |w_m| <= Gm(Lam r sinh b) e^{-m b}.
#   Tail sum over n>N bounded geometrically. Report N/(Lam a) (resp. M/(Lam r)) for tolerance tol.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
def lGm(t):
    umax=max(3.0,(t/4)**(1/3)*1.6+3)
    f=lambda u: u*(1+u*u)**2*np.exp(-u**4+u*t-((t/4)**(4/3))*3)   # scaled to avoid overflow
    v,_=quad(f,0,umax,limit=400); return np.log(v/(2*np.pi))+3*(t/4)**(4/3)
def need(X,tol,kind):
    for N in range(1,100000):
        if kind=="cheb":
            g=lambda lr: lGm(X*(np.exp(lr)-np.exp(-lr))/2)+np.log(2)-(N+1)*lr-np.log(1-np.exp(-lr))
        else:
            g=lambda b: lGm(X*np.sinh(b))-(N+1)*b-np.log(1-np.exp(-b))+np.log(2)
        res=minimize_scalar(g,bounds=(1e-3,8),method='bounded')
        if res.fun<np.log(tol): return N
print("# tol   X=Lam*a or Lam*r   N_cheb  N/X   M_four  M/X")
for tol in [1e-8,1e-12]:
    for X in [2,5,10,20,50,100,300]:
        Nc=need(X,tol,"cheb"); Mf=need(X,tol,"four")
        print(f"{tol:.0e} {X:6} {Nc:6} {Nc/X:5.2f} {Mf:6} {Mf/X:5.2f}",flush=True)

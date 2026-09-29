"""C_B: periodic sector (n != 0) coupling to the Oseen wake, Gronwall/Volterra criterion (quadrature, MEASURED).
Mode n: ω_n = e^{Λ-(n)(x-x0)}ω_n(x0) + J1[K6_n, P_n] + J1[K2_n, Q_n] + ..., P_n ⊃ u_a ω_n + u_n ω_a.
In the norm sup_x e^{γ(x-x0)}||ω_n(x)||_1 (γ = |b(nτ)|/2), the coupling map has norm
   <= ||u_a(x0)||_∞ ∫_0^∞ ||K6_n(t)||_1 e^{γt} dt + ||v_a(x0)||_∞ ∫_0^∞ ||K2_n(t)||_1 e^{γt} dt  (+ u_n ω_a, smaller order x0^{-1}).
Need < 1/2  =>  x0 threshold.  τ = 2π/(λT), λ = 30, T = 14.0245 (radius units)."""
import numpy as np, math
from scipy.integrate import quad
lam=30.; T=14.0245; tau=2*math.pi/(lam*T); a1=42.7
def b(al): return .25*(1-math.sqrt((1+math.sqrt(1+16*al*al))/2))
def L1norm(sym,dsym,t):
    A=2*quad(lambda k:abs(sym(k,t))**2,0,np.inf,limit=400)[0]; B=2*quad(lambda k:abs(dsym(k,t))**2,0,np.inf,limit=400)[0]
    return math.sqrt(math.sqrt(A*B))
for n in [1,2,3]:
    nt=n*tau; g=abs(b(nt))/2
    def parts(k):
        L0=np.sqrt(1+4*(k*k+1j*nt)); Lm=(1-L0)/2; return L0,Lm
    def s6(k,t): L0,Lm=parts(k); return Lm.real/L0*np.exp(Lm*t)
    def s2(k,t): L0,Lm=parts(k); return k/L0*np.exp(Lm*t)
    d=lambda s:(lambda k,t,h=1e-6:(s(k+h,t)-s(k-h,t))/(2*h))
    ts=np.logspace(-4,math.log10(40/g),120)
    I6=np.trapezoid([L1norm(s6,d(s6),t)*math.exp(g*t) for t in ts],ts)
    I2=np.trapezoid([L1norm(s2,d(s2),t)*math.exp(g*t) for t in ts],ts)
    # threshold: 0.282 a1 x0^{-1/2} I6 + 0.121 a1 x0^{-1} I2 < 1/2
    x0=(2*0.282*a1*I6)**2
    print(f"n={n}: b(nτ)={b(nt):.3e} (e-fold {1/abs(b(nt))/lam:.0f} radii), I6={I6:.3g}, I2={I2:.3g}, C_B=0.282a1·I6={0.282*a1*I6:.3g}, x0 > {x0:.2e} paper = {x0/lam:.2e} radii")

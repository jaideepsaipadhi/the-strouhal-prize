# D1 (47 §3): bridge constants for the energy tail.  FLOAT (INDICATIVE) unless noted; <30 s.
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
from scipy import integrate
print("== Agmon (R^2, Fourier split, PROVED formula): |f|_inf <= (1/sqrt(pi)) |f|^1/2 |Lap f|^1/2 ; 1/sqrt(pi) =",1/np.sqrt(np.pi))
def Calpha(a):
    # [f]_a <= 2^{1-a}(2pi)^-2 Int|xi|^a|fhat| ; split at R, Plancherel |fhat|=2pi|f|
    # low: sqrt(2pi R^{2a+2}/(2a+2)) 2pi|f| ; high: sqrt(2pi R^{2a-2}/(2-2a)) 2pi|Lap f|
    A=np.sqrt(2*np.pi/(2*a+2)); B=np.sqrt(2*np.pi/(2-2*a))
    # minimise A R^{a+1} x + B R^{a-1} y over R, x=|f|, y=|Lap f|: R^2=(1-a)B y/((1+a)A x)
    # result = c * x^{(1-a)/2} y^{(1+a)/2}
    x,y=1.0,1.0; R=np.sqrt((1-a)*B/((1+a)*A)); val=A*R**(a+1)+B*R**(a-1)
    return 2**(1-a)/(2*np.pi)*val
for a in [0.5,0.75]:
    print(f"  Hoelder a={a}: [f]_a <= {Calpha(a):.4f} |f|^((1-a)/2)|Lap f|^((1+a)/2); with Poincare |f|<=|Lap f|/Lam^2: <= {Calpha(a):.4f} Lam^-(1-a) |Lap f|")
print("== Ladyzhenskaya (vector, H1_0, PROVED): |u|_4^2 <= sqrt2 |u||grad u|; tail: |u|_4^2 <= sqrt2 |grad u|^2/Lam")
# I_W = || W^-2 ||_{L2(D)}, W^2=(1+r)(1+s), s=r-x1=r(1-cos th), D = 1<=r<=100
f=lambda th,r: r/((1+r)**2*(1+r*(1-np.cos(th)))**2)
IW2=2*integrate.dblquad(f,1,100,0,np.pi,epsabs=1e-10)[0]
print(f"== I_W = ||W^-2||_L2(D) = {np.sqrt(IW2):.4f}   (sup W^2|f| -> L2 data);  |D|^1/2 = {np.sqrt(np.pi*(100**2-1)):.1f}")
IW1=2*integrate.dblquad(lambda th,r: r/((1+r)*(1+r*(1-np.cos(th)))),1,100,0,np.pi)[0]
print(f"   ||W^-1||_L2(D) = {np.sqrt(IW1):.3f} (sup W|f| -> L2)")
# radial Legendre tails on [-1,1]: lam1 = min |u'|/|u| over u perp P_N; lam2 = min |u''|/|u'| over u perp P_N
def legmats(K,q=400):
    x,w=Lg.leggauss(q); V=np.array([Lg.legval(x,np.eye(K)[n]) for n in range(K)])
    D1=np.array([Lg.legval(x,Lg.legder(np.eye(K)[n])) for n in range(K)])
    D2=np.array([Lg.legval(x,Lg.legder(np.eye(K)[n],2)) for n in range(K)])
    G=lambda A: (A*w)@A.T
    return G(V),G(D1),G(D2)
K=140; M0,M1,M2=legmats(K)
print("== radial tail Poincare on [-1,1] (truncation K=140; the true inf is <= these, check vs K)")
for N in [5,10,20,40]:
    sl=slice(N+1,K)
    l1=np.sqrt(eigh(M1[sl,sl],M0[sl,sl],eigvals_only=True)[0])
    l2=np.sqrt(eigh(M2[sl,sl],M1[sl,sl],eigvals_only=True)[0])
    print(f"  N={N:3d}: lam1={l1:.3f}  sqrt((N+1)(N+2))={np.sqrt((N+1)*(N+2)):.3f} | lam2={l2:.3f}  lam2/lam1={l2/l1:.3f}")
print("== time bridge: tail supported |k|<K_GP, rows |k|>=K_GP: C_t <= (1+K_GP) rho^K_GP * sum_d (rho*r_U)^d, r_U~0.3 decay/harmonic")
for rho in [1.0,1.01]:
    print(f"  rho={rho}: C_t ~ {(1+287)*rho**287*sum((rho*0.3)**d for d in range(1,40)):.3g}")
print("== GP kernel L2 (no drift): |K|_2 = 1/(2 sqrt(2 nu Om k)) -> k=287:",1/(2*np.sqrt(2*(2/65)*0.42*287)))

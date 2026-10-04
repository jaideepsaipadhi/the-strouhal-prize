# 133: (a) Reynolds-stress bridge counterexample (L2 harmonics -> k=0 sup-W row); (b) weighted vs unweighted
# scalar Oseen L1 constants at lambda=ik Om (Young: L2->L2 and W-weighted L2->L2); (c) sup|grad log W|;
# (d) ring commutator coefficients with H^1 output.  float, IND.
import numpy as np
from scipy.special import k0e, k1e
from scipy import integrate
nu=2/65; Om=0.436271; a=1/(2*nu)
W=lambda x1,x2: np.sqrt((1+np.hypot(x1,x2))*(1+np.hypot(x1,x2)-x1))
print("(a) k=0 row fed by an L2-normalised harmonic bump: G0 = |phi(.-x0)|^2, ||phi||_2=1, width sig=2")
# scalar k=0 Oseen kernel grad: G0(z)=(2pi nu)^-1 e^{a z1} K0(a r); u0 = grad G0 * G  (proxy for the tensor)
sig=2.0; h=0.1; t=np.arange(-8*sig,8*sig+h,h); Z1,Z2=np.meshgrid(t,t,indexing='ij')
phi2=np.exp(-(Z1**2+Z2**2)/sig**2)/(np.pi*sig**2/1)  # |phi|^2 with ||phi||_2=1 -> integral of phi2 =1
phi2/= phi2.sum()*h*h
R=np.hypot(Z1,Z2)+1e-9
# d/dz1 of e^{a z1}K0(a r): a e^{az1}[K0 - (z1/r)K1]; use exp-scaled: e^{a(z1-r)}
g=(a*np.exp(a*(Z1-R))*(k0e(a*R)-(Z1/R)*k1e(a*R)))/(2*np.pi*nu)
g[R<h/2]=0
c=abs((g*phi2).sum()*h*h)   # |u0(x0)| from one flux component (centered evaluation)
for x0 in [(0,100),(0,1000),(0,1e4),(1e3,0),(1e4,0),(-1e3,0)]:
    print(f"   x0={x0}: W(x0)={W(*x0):9.1f}   W|u0(x0)| ~ {W(*x0)*c:10.3f}   (H1 norm of phi fixed; grows ~ W(x0) -> unbounded)")
print("   => no bound sup W|u0| <= C ||u_j||_{H^s}||u_-j||_{H^s} for UNWEIGHTED Sobolev harmonics; W^1-weight on each factor is necessary.")

print("\n(b) scalar Oseen kernel majorant |G_l| <= (2pi nu)^-1 sqrt(pi/(2 al r)) e^{-kap r - a s} (12 Lemma M)")
for k in [1,2,4,8,16,64]:
    lam=1j*k*Om; q=np.sqrt(a*a+lam/nu); al=q.real; kap=al-a
    def f(th,r,wt):
        s=r*(1-np.cos(th))
        base=np.sqrt(np.pi/(2*al*r))*np.exp(-kap*r-a*s)/(2*np.pi*nu)*r
        return base*(np.sqrt((1+r)*(1+s)) if wt else 1.0)
    I0=integrate.dblquad(lambda th,r:f(th,r,0),0,np.inf,-np.pi,np.pi,epsabs=1e-6,epsrel=1e-6)[0]
    I1=integrate.dblquad(lambda th,r:f(th,r,1),0,np.inf,-np.pi,np.pi,epsabs=1e-6,epsrel=1e-6)[0]
    print(f"   k={k:3d}: kappa={kap:.4g}  int|G| (L2->L2 Young, unweighted) <= {I0:9.3f}  [1/sigma_k exact symbol = {1/np.sqrt((nu*(k*Om)**2)**2+0)*0+0:.0f}->see el2_symbols]   int|G|W (W-weighted L2->L2) <= {I1:10.2f}   ratio {I1/I0:6.1f}")

print("\n(c) sup_{r>=R} |grad log W|  (|grad s|^2 = 2s/r)")
for Rr in [30,60,100,300,1000]:
    r=np.geomspace(Rr,1e6,400)[:,None]; s=np.linspace(0,2,4001)[None,:]*r
    gl=0.5*(1/(1+r)+np.sqrt(2*s/r)/(1+s))
    print(f"   R={Rr:5d}: {gl.max():.4f}   (bound 0.5/(1+R)+0.5/sqrt(2R)*... = {0.5/(1+Rr)+0.5*np.sqrt(2/Rr)/2:.4f})")

print("\n(d) ring commutator [L,C_chi]u + p grad chi with H^1 output (septic smoothstep); coefficients a|u|+b|grad u|")
x=np.linspace(0,1,200001); S=lambda y: 35*y**4-84*y**5+70*y**6-20*y**7
d1=np.gradient(S(x),x); d2=np.gradient(d1,x); d3=np.gradient(d2,x)
c1,c2,c3=abs(d1).max(),abs(d2).max(),abs(d3[50:-50]).max()
print(f"   c1={c1:.3f} c2={c2:.3f} c3={c3:.3f}")
U=1.2; Gw=0.05; wsup=0.3  # plug-ins: sup|Ubar|, sup|grad Ubar|, sup|w| on the ring (ASSUMED)
for rho,dl in [(60,30),(80,20),(100,50)]:
  for k in [1,2,4,8]:
    A=(U*c1/dl + nu*c2/dl**2 + k*Om*c1*rho/dl + U*(c1/dl+c2*rho/dl**2) + Gw*c1*rho/dl + nu*(2*c2/dl**2+c3*rho/dl**3) + Gw)
    B=(2*nu*c1/dl + nu*np.sqrt(2)*c1/dl + wsup)
    for beta in [0.3,1.0]:
        coef=np.sqrt((A/beta)**2+B**2)
        print(f"   rho={rho} delta={dl} k={k} beta={beta}: a={A:.3f} b={B:.3f}  ||comm+wake||_L2 <= {coef:.3f} ||u||_H1b  (+ pressure {c1/dl:.3f}||G|| exact Riesz)")

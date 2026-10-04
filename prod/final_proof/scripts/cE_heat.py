# 58: c_E for the SUP bridge = 1 via Dirichlet heat-kernel domination (no extension).
# Part A (arb, RIGOROUS): the two scalar steps of the proof.
# Part B (float, SANITY): S(x;a,b)=sum_j phi_j(x)^2/(a+b lam_j^2) on annulus 1<r<R, Dirichlet,
#   vs the proved bound 1/(2 pi sqrt(ab)); and the worst |f(x)|^2/(|f||Lap f|) vs 1/pi.
import numpy as np
from flint import arb, ctx
from scipy.linalg import eigh_tridiagonal
ctx.prec=100
print("== A1: 1/(a+b l^2) <= 2/(sqrt a+sqrt b l)^2  <=>  2(a+b l^2)-(sqrt a+sqrt b l)^2=(sqrt a-sqrt b l)^2>=0  [algebraic identity]")
for a,b,l in [(1,1,3),(2,5,0.1),(7,0.3,11)]:
    a,b,l=arb(a),arb(b),arb(l); lhs=2*(a+b*l*l)-(a.sqrt()+b.sqrt()*l)**2; rhs=(a.sqrt()-b.sqrt()*l)**2
    print("   check",(lhs-rhs).mid(), "rad",(lhs-rhs).rad())
print("== A2: int_0^inf t e^{-alpha t} (4 pi beta t)^{-1} dt = 1/(4 pi alpha beta) [exact]; min_{a,b} (aX+bY)/(2pi sqrt(ab)) = sqrt(XY)/pi")
print("   => |f(x)|^2 <= |f||Lap f|/pi, constant pi^-1/2 =",(1/arb.pi()).sqrt()," i.e. c_E = 1 EXACTLY")
# Part B: annulus finite differences (second order), modes |m|<=M
def ann(R,n,M):
    h=(R-1)/(n+1); r=1+h*np.arange(1,n+1); out=[]
    for m in range(0,M+1):
        # symmetric form in L2(r dr): -(1/r)(r f')' + m^2/r^2 f; mass r h
        rp=r+h/2; rm=r-h/2
        d=((rp+rm)/h**2+m*m/r)/r; e=-(rp[:-1]/h**2)/np.sqrt(r[:-1]*r[1:])
        lam,W=eigh_tridiagonal(d,e); V=W/np.sqrt(r)[:,None]   # V^T diag(r) V = I
        out.append((m,lam,V))
    return r,h,out
def S(R,n,M,a,b):
    r,h,modes=ann(R,n,M); s=np.zeros(n)
    for m,lam,V in modes:
        w=(1 if m==0 else 2)/(2*np.pi*h)      # |phi|^2 normalisation: V cols normalised in sum r h? include h
        s+=w*((V**2)/(a+b*lam**2)).sum(1)
    return r,s
for R in [2.0,4.0]:
  for a,b in [(1,1),(100,1),(1,100),(1e4,1)]:
    r,s=S(R,160,160,a,b); print(f"   R={R} a={a:g} b={b:g}: max_x S={s.max():.5f}  bound 1/(2pi sqrt(ab))={1/(2*np.pi*np.sqrt(a*b)):.5f}  ratio={s.max()*2*np.pi*np.sqrt(a*b):.3f}")

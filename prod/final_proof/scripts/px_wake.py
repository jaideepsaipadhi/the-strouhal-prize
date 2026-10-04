# 105 parametrix: indicative size of the exterior wake perturbation E_wake = chi2 (U-e1).grad L_ext^{-1}
# (a) frozen-coefficient symbol ratio r_k(w)=sup_xi |w xi1|/|i(kW+xi1)+nu|xi|^2|  (closed form sup over xi2=0)
# (b) 1-D wake-axis model: spectral radius of K = w(x) d/dx (i kW + d/dx - nu d2/dx2)^{-1}, w = w0 sqrt(R1/x)
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
nu=2/65; Om=0.45; CD=1.4
def wdef(R): return CD/np.sqrt(4*np.pi*nu*R)
def symratio(k,w):
    x=np.linspace(-kOm(k)-50,50,400001) if False else None
    xi=np.concatenate([np.linspace(-3*k*Om-5,5,200001)])
    return np.max(np.abs(w*xi)/np.abs(1j*(k*Om+xi)+nu*xi**2))
def kOm(k): return k*Om
print("(a) symbol ratio, w = on-axis Oseen deficit C_D/sqrt(4 pi nu R1), C_D=1.4")
for R in [100,300,1e3,1e4,1e5]:
    w=wdef(R); row=[symratio(k,w) for k in [0,1,2,4,8,16,32,64,128,290]]
    print(f"R1={R:8.0f} w={w:.3f} ", " ".join(f"{v:7.3g}" for v in row))
print("   (columns k=0,1,2,4,8,16,32,64,128,290)")
print("(b) 1-D axis model spectral radius of K (Neumann series for wake term)")
def rho1d(k,R,L=1200.,h=0.6):
    n=int(L/h); x=R+h*np.arange(1,n+1)
    lam=1j*k*Om
    e=np.ones(n)
    D1=sp.diags([-e[:-1],e[1:]],[-1,1],shape=(n,n))/(2*h)
    D2=sp.diags([e[:-1],-2*e,e[1:]],[-1,0,1],shape=(n,n))/h**2
    Lo=(lam*sp.eye(n)+D1-nu*D2).tocsc()
    w=wdef(R)*np.sqrt(R/x)
    lu=sla.splu(Lo)
    Kop=sla.LinearOperator((n,n),matvec=lambda v: w*(D1@lu.solve(v.astype(complex))),dtype=complex)
    M=w[:,None]*(D1@lu.solve(np.eye(n,dtype=complex))); ev=np.linalg.eigvals(M)
    return max(abs(ev))
for R in [100,1e3,1e4]:
    print(f"R1={R:6.0f}", " ".join(f"k={k}:{rho1d(k,R):.3g}" for k in [0,1,4,16]))

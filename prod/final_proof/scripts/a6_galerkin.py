# A6 / doc 71 sanity check (FLOAT, not part of the proof).
# Per angular mode m, 1-D generalized eigenproblem on the 61 layout r in [1,100]:
#   R_m(g) = sup_psi  sum_e g_e int_e |D^2 psi|^2 r dr  /  int (|phi'|^2 + m^2|phi|^2/r^2) r dr,  phi = psi''+psi'/r-m^2 psi/r^2
# over psi in H^3 with psi=psi'=0 at r=1, psi=psi'=psi''=0 at r=100 (C1(b)).  Galerkin (C^2 quintic Hermite) => LOWER bound on R_m.
# Compared with Theorem 71-L2 (per-mode form): R_m <= max_e g_e b_e^2 / m^2 * (m-1)/(m-3).
# Also: element-local ratio for the P5 harmonic counterexample (g = indicator of one interior element): finite globally.
import numpy as np, sys, time
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import eigsh
edges=[1,1.5,2.5,4]+list(range(12,101,8))
def Gsym(b): return 5.5 if b<=1.5 else 2.5 if b<=4 else 0.6 if b<=30 else 0.07   # etail_sizes.py ASSUMED sups
# quintic Hermite shape functions on [0,1]: dofs (f,f',f'') at 0 and 1
V=np.zeros((6,6))
for j,(x,dk) in enumerate([(0,0),(0,1),(0,2),(1,0),(1,1),(1,2)]):
    for k in range(6):
        c=np.prod(range(k-dk+1,k+1)) if k>=dk else 0
        V[j,k]=c*x**(k-dk) if k>=dk else 0
C=np.linalg.inv(V)          # columns: monomial coeffs of each shape fn
gx,gw=np.polynomial.legendre.leggauss(10); gx=(gx+1)/2; gw=gw/2
def shp(t,d):               # d-th derivative of the 6 shape fns at points t (ref)
    out=np.zeros((len(t),6))
    for k in range(d,6):
        out+=np.outer(np.prod(range(k-d+1,k+1))*t**(k-d),C[k])
    return out
S=[shp(gx,d) for d in range(4)]
def mesh(m,fac):
    nodes=[1.0]
    for a,b in zip(edges[:-1],edges[1:]):
        r=a
        while r<b-1e-12:
            dr=min(r/(fac*m),(b-a)); r=min(r+dr,b)
            if b-r<0.3*dr: r=b
            nodes.append(r)
    return np.array(nodes)
def run(m,wfun,fac=3.0):
    x=mesh(m,fac); n=len(x); N=3*n
    A=lil_matrix((N,N)); B=lil_matrix((N,N))
    for i in range(n-1):
        a,b=x[i],x[i+1]; h=b-a; r=a+h*gx; w=gw*h*r
        sc=np.array([1,h,h*h,1,h,h*h])
        P=[S[d]*sc/h**d for d in range(4)]
        p0,p1,p2,p3=P
        H1=p2; H2=p1/r[:,None]-m*m*p0/r[:,None]**2; H3=np.sqrt(2)*m*(p1/r[:,None]-p0/r[:,None]**2)
        phi=p2+p1/r[:,None]-m*m*p0/r[:,None]**2
        dphi=p3+p2/r[:,None]-p1/r[:,None]**2-m*m*p1/r[:,None]**2+2*m*m*p0/r[:,None]**3
        g=wfun(0.5*(a+b))
        Ae=g*sum((Hk*w[:,None]).T@Hk for Hk in (H1,H2,H3))
        Be=(dphi*w[:,None]).T@dphi+m*m*((phi*w[:,None]/r[:,None]**2).T@phi)
        idx=list(range(3*i,3*i+6))
        for p in range(6):
            for q in range(6):
                A[idx[p],idx[q]]+=Ae[p,q]; B[idx[p],idx[q]]+=Be[p,q]
    keep=[k for k in range(N) if k not in (0,1,N-3,N-2,N-1)]
    A=csr_matrix(A)[keep][:,keep]; B=csr_matrix(B)[keep][:,keep]
    lam=eigsh(A,k=1,M=B,which='LA',return_eigenvectors=False,tol=1e-10)[0]
    return lam,n
def elw(fn):
    return lambda r: next(fn(b) for a,b in zip(edges[:-1],edges[1:]) if a<=r<=b)
t0=time.time()
print("Galerkin LOWER bound on R_m vs Theorem 71-L2 bound  max_e g_e b_e^2/m^2 * (m-1)/(m-3)")
print(" weight            m     nodes   R_m(Galerkin)   bound        ratio")
ms=[int(a) for a in sys.argv[1:]] or [21,51,101,264,604]
tests=[('G_sym (ASSUMED)',Gsym)]
for e0 in [(1,1.5),(4,12),(52,60)]:
    tests.append((f'1_[{e0[0]},{e0[1]}]',(lambda e0: (lambda b: 1.0 if b==e0[1] else 0.0))(e0)))
for name,fn in tests:
    for m in ms:
        lam,n=run(m,elw(fn))
        bd=max(fn(b)*b*b for b in edges[1:])/m**2*(m-1)/(m-3)
        print(f" {name:16s} {m:5d} {n:7d}   {lam:.6e}   {bd:.6e}   {lam/bd:.4f}",flush=True)
# mesh-convergence spot check
lam1,_=run(101,elw(Gsym),3.0); lam2,_=run(101,elw(Gsym),6.0)
print(f"mesh check m=101: fac3 {lam1:.8e}  fac6 {lam2:.8e}  rel {abs(lam1-lam2)/lam2:.1e}")
print(f"time {time.time()-t0:.0f}s")

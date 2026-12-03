# 736: m~ restricted to consistent states: sup ||U(T,s) S_{s-1} y||_E / ||S_{s-1} y||_E  (generalized problem, LOBPCG, no inverse)
import numpy as np, sys, os, time
s0=int(sys.argv[1]); nst=int(sys.argv[2]); pre=s0-1 if s0>0 else 163
sys.argv=['mT.py',str(s0),str(nst)]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'mT.py')).read().split("cnt=[0]")[0])
from scipy.sparse.linalg import lobpcg
def S1(Y): D.begin(Y); D.set(Y); D.step(pre); return D.get()
def S1T(Y):
  r=np.ascontiguousarray(Y.real.ravel()); i=np.ascontiguousarray(Y.imag.ravel()); L.disc_stepT(pre,r.ctypes.data_as(P),i.ctypes.data_as(P)); return (r+1j*i).reshape(nb,NM)
cnt=[0]
def Amul(X):
  X=np.atleast_2d(X.T).T; out=np.empty_like(X)
  for j in range(X.shape[1]): cnt[0]+=1; out[:,j]=PfT(S1T(adj(Gm(fwd(S1(Pf(X[:,j])))))))
  return out
def Bmul(X):
  X=np.atleast_2d(X.T).T; out=np.empty_like(X)
  for j in range(X.shape[1]): Z=S1(Pf(X[:,j])); out[:,j]=PfT(S1T(Gm(Z)))
  return out
from scipy.sparse.linalg import LinearOperator as LO
A=LO((2*nr,2*nr),matmat=Amul,matvec=lambda x: Amul(x[:,None])[:,0],dtype=float); B=LO((2*nr,2*nr),matmat=Bmul,matvec=lambda x: Bmul(x[:,None])[:,0],dtype=float)
rng=np.random.default_rng(0); X0=rng.standard_normal((2*nr,4)); t0=time.time()
lam,V=lobpcg(A,X0,B=B,largest=True,maxiter=int(os.environ.get('IT','25')),tol=1e-5,verbosityLevel=0)
print('s0=%d nst=%d consistent-input gains: %s  (%d matvecs, %.0fs)'%(s0,nst,np.sqrt(np.sort(lam)[::-1]),cnt[0],time.time()-t0),flush=True)

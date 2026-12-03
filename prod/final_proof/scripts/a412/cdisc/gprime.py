# norm G' = G + S0^T G S0 (one-step-augmented energy); sup gain of U(s0+n, s0) in G'
import numpy as np, sys, os, time
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc'); __file__='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc/mT.py'
n=int(sys.argv[1]); sys.argv=['mT.py','1',str(n)]
exec(open(__file__).read().split("cnt=[0]")[0])
from scipy.sparse.linalg import lobpcg, LinearOperator as LO
def st(Y,k): D.begin(Y); D.set(Y); D.step(k); return D.get()
def stT(Y,k):
  r=np.ascontiguousarray(Y.real.ravel()); i=np.ascontiguousarray(Y.imag.ravel()); L.disc_stepT(k,r.ctypes.data_as(P),i.ctypes.data_as(P)); return (r+1j*i).reshape(nb,NM)
def Gp(Y,k):  # G' at time step k: G + S_k^T G S_k
  return Gm(Y)+stT(Gm(st(Y,k)),k)
def mk(f): g=colwise(f); return LO((2*nr,2*nr),matmat=g,matvec=lambda x: g(x[:,None])[:,0],dtype=float)
def colwise(f):
  def g(X):
    X=np.atleast_2d(X.T).T; return np.stack([f(X[:,j]) for j in range(X.shape[1])],1)
  return g
U=lambda Y: fwd(Y)                      # steps 1..n
UT=lambda Y: adj(Y)
A=mk(lambda x: PfT(UT(Gp(U(Pf(x)),1+n))))
B=mk(lambda x: PfT(Gp(Pf(x),1)))

from scipy.sparse.linalg import eigsh, cg
Gi=LO((2*nr,2*nr),matvec=Ninv,dtype=float)
def Bsolve(r):
  x,info=cg(B,r,M=Gi,rtol=1e-9,maxiter=300); return x
Bi=LO((2*nr,2*nr),matvec=Bsolve,dtype=float)
t0=time.time(); vals=eigsh(A,k=2,M=B,Minv=Bi,which='LA',tol=1e-6,ncv=12)[0]
print('n=%d  gains in G-prime: %s (%.0fs)'%(n,np.sqrt(np.sort(vals)[::-1]),time.time()-t0),flush=True)

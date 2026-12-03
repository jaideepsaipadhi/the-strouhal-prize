# 730: grid norms for the production transfer: a_h = ||L_h^-1 M_|gradOm| ||_W,  c_h = ||grad_phys L_h^-1||_W,  ||L_h^-1||_W
exec(open('/home/claude/work/ext/tneum.py').read().split("rng=np.random")[0])
import scipy.sparse.linalg as spl
import os
if os.environ.get('PSIPHYS'):
  LP=(sp.kron(D2g(x),J1)+sp.kron(I1,D2g(y))).tocsc(); FP=spl.splu(LP); FPh=spl.splu(LP.T.tocsc()); ph=np.exp(1j*kap*Xg).ravel()
  class _FP:
    def __init__(s,F): s.F=F
    def solve(s,w): v=ph*w; return np.conj(ph)*(s.F.solve(np.ascontiguousarray(v.real))+1j*s.F.solve(np.ascontiguousarray(v.imag)))
  FL=_FP(FP); FLh=_FP(FPh)
else: FLh=spl.splu(Lap.conj().T.tocsc().astype(complex))
CyH=Cy.conj().T.tocsr()
def Tu(z): return FA.solve(Cy@(-FL.solve(z)))
def TuH(z): return -FLh.solve(CyH@FAh.solve(z))
Mop=spl.LinearOperator((N,N),matvec=lambda z: z+Tu(z),dtype=complex); MopH=spl.LinearOperator((N,N),matvec=lambda z: z+TuH(z),dtype=complex)
def Li(w): u,info=spl.gmres(Mop,FA.solve(w),rtol=1e-10,restart=100,maxiter=50); return u
def LiH(w): u,info=spl.gmres(MopH,w,rtol=1e-10,restart=100,maxiter=50); return FAh.solve(u)
gab=np.hypot(dOx,dOy).ravel()
def pw(F,FH,n=14,nout=None):
  rng=np.random.default_rng(4); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
  for it in range(n): u=FH(F(v)); s=np.linalg.norm(u); v=u/s
  return np.sqrt(s)
def nrm(): return pw(lambda v: Wt*Li(Wi*v), lambda v: Wi*LiH(Wt*v))
def a_h(): return pw(lambda v: Wt*Li(Wi*gab*v), lambda v: gab*Wi*LiH(Wt*v))
def c_h(D): return pw(lambda v: Wt*(D@Li(Wi*v)), lambda v: Wi*LiH(D.conj().T@(Wt*v)))
import time; t=time.time()
print('||L_h^-1||_W %.1f'%nrm(),flush=True)
print('a_h=||L_h^-1 M_|gradOm|||_W %.3f   (158*sup g = %.2f)'%(a_h(),158*gab.max()),flush=True)
print('||Dx_env L_h^-1|| %.2f  ||Dy L_h^-1|| %.2f'%(c_h(Dx),c_h(Dy)),flush=True)
print('%.0fs'%(time.time()-t))

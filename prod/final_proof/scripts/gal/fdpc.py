"""855: theta-FD Galerkin surrogate of the k-block of J0 (time-mean base) -- prototype at one k.
Unknowns a(theta_j, radial j); exact radial element basis; d/dtheta -> periodic centred FD; base products pointwise.
Drops: closure rows (compare against jac_array(bc_rows=False)), pressure-harmonic test parts (pa/pb), zone mask."""
import os; os.environ.update(GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as spl,time,resource,gal_core as gc,gal_jac as GJ
S=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96');x=np.load('/tmp/R48M176d/orbit.npz')['x']
C,c,Om=GJ._ctx(x,S);K,M,n=C.K,C.M,C.n;NT=2*M+1;kk=int(os.environ.get('KK',5));nu=C.nu
c0=np.zeros_like(c);c0[K]=c[K]
rq,wq=C.rq,C.wq;nq=len(rq);th=2*np.pi*np.arange(NT)/NT;mv=np.arange(-M,M+1)
Syn=np.exp(1j*np.outer(th,mv))                                   # grid = Syn @ coeffs (along m)
ur,ut,z,_=C.fields(c0,rq);br,bt,bz,_=C.bg_fields(rq)
def grid(a,Kb=K): return np.real(Syn@a[Kb]) if a.shape[1]==NT else np.real(np.exp(1j*np.outer(th,np.arange(-(a.shape[1]//2),a.shape[1]//2+1)))@a[a.shape[0]//2])
U_r,U_t,Z0=grid(ur)+grid(br),grid(ut)+grid(bt),grid(z)+grid(bz)   # (NT, nq)
h=2*np.pi/NT;e=np.ones(NT)
D1t=sp.diags([e[:-1],-e[:-1]],[1,-1],format='lil');D1t[0,NT-1]=-1;D1t[NT-1,0]=1;D1t=(D1t.tocsr()/(2*h))
D2t=sp.diags([e[:-1],-2*e,e[:-1]],[1,0,-1],format='lil');D2t[0,NT-1]=1;D2t[NT-1,0]=1;D2t=D2t.tocsr()/h**2
Iq=sp.identity(nq);It=sp.identity(NT)
B=[sp.csr_matrix(np.where(abs(C.basis.eval(rq,d))>0,C.basis.eval(rq,d),0)) for d in range(4)]
Ph=[sp.kron(It,b,format='csr') for b in B]                       # (NT*nq, NT*n)
D1=sp.kron(D1t,Iq,format='csr');D2=sp.kron(D2t,Iq,format='csr')
dg=lambda v: sp.diags(np.ravel(v))
ri=dg(np.tile(1/rq,NT));W=dg(np.tile(2*np.pi*wq*rq,NT))
p0,p1,p2,p3=Ph
uR=ri@D1@p0; uT=-p1
Zo=-(p2+ri@p1+ri@ri@D2@p0)
Z1=-(p3+ri@p2-ri@ri@p1+ri@ri@D2@p1-2*ri@ri@ri@D2@p0)
ik=1j*kk*Om
Fr=ik*uR+nu*ri@D1@Zo-(dg(Z0)@uT+dg(U_t)@Zo)
Ft=ik*uT-nu*Z1+(dg(Z0)@uR+dg(U_r)@Zo)
A=(-(p0.T@W@ri@D1@Fr)-(p1.T@W@Ft)).tocsc()
print('A',A.shape,'nnz %.2e'%A.nnz,flush=True)
# rows/cols outside any support (all-zero) -> identity
dead=np.flatnonzero(abs(A).sum(1).A.ravel()==0);A=A+sp.csc_matrix((np.ones(len(dead)),(dead,dead)),shape=A.shape)
import pypardiso
Ar=sp.bmat([[A.real,-A.imag],[A.imag,A.real]],format='csr');Nn=A.shape[0]
ps=pypardiso.PyPardisoSolver(mtype=11);t=time.time();ps.factorize(Ar)
print('pardiso factor %.0fs RSS %.2f GB'%(time.time()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
class _LU:
    def solve(self,v):
        y=ps.solve(Ar,np.r_[v.real,v.imag]);return y[:Nn]+1j*y[Nn:]
LU=_LU()
iS=np.linalg.inv(Syn)
def Pk(R): return iS@LU.solve(np.ascontiguousarray(Syn@R.reshape(NT,n)).ravel()).reshape(NT,n)
def Dk(a,bc=False):
    dc=np.zeros((2*K+1,NT,n),complex);dc[K+kk]=a.reshape(NT,n);return GJ.jac_array(C,c0,Om,dc,real=False,bc_rows=bc)[K+kk]
# consistency: grid surrogate vs exact on a smooth vector (low m, interior radial)
rng=np.random.default_rng(0);a=np.zeros((NT,n),complex);a[M-5:M+6,10:150]=rng.standard_normal((11,140))+1j*rng.standard_normal((11,140))
ex=Dk(a);sg=iS@(A@(Syn@a).ravel()).reshape(NT,n)
print('smooth-vector rel diff |A_FD - D_k| %.3e'%(np.linalg.norm(sg-ex)/np.linalg.norm(ex)),flush=True)
import gal_newton as gn
b=(rng.standard_normal((NT,n))+1j*rng.standard_normal((NT,n))).ravel();b/=np.linalg.norm(b)
for name,PC in [('FD',lambda v:Pk(v).ravel())]:
  t=time.time();s,its,est=gn.gmres_defl(lambda v: Dk(PC(v)).ravel(),b,1e-8,restart=80,maxiter=80)
  print(name,'its',its,'true rel %.2e'%np.linalg.norm(Dk(PC(s)).ravel()-b),'%.0fs'%(time.time()-t),flush=True)

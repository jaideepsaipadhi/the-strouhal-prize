# 747: matrix-free NK pieces on the extended map E: deflated Neumann inverse and Lanczos estimates of Z1 = ||(E Q)^N Q|| and b = ||A||.
# Uses right/left Floquet vectors from floqc.py / floqcT.py. Real-field restriction: Im(m=0) of Y is projected out.
import numpy as np, sys, os, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.argv=['x']; import floqc as F
from scipy.sparse.linalg import LinearOperator, eigsh
n=337592; nY=F.nY; nbm=F.nb-1
im0=slice(nY, nY+nbm)                          # Im(m=0) block of packed Y
# 754: strip lateral-boundary rows (i=1..nx-2, j=0,ny-1) are frozen Dirichlet data (libstrip rhs sets r=0 there):
# identity on those dofs -> ~510 spurious mu=1 modes. Perturbations must vanish there; restrict exactly (invariant subspace).
_o=2*nY; _Z=np.zeros(F.SH,bool); _Z[1:-1,0]=True; _Z[1:-1,-1]=True; bdz=_o+np.flatnonzero(_Z.ravel())
def Rp(v): v=v.copy(); v[im0]=0; v[bdz]=0; return v       # orthogonal projector onto admissible real fields (self-transpose)
mu=np.load('/tmp/floqc_vals.npy'); V=np.load('/tmp/floqc_vecs.npy')
muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
rho=float(os.environ.get('RHO','0.6')); N=int(os.environ.get('NN','8'))
def physical(vec): return np.linalg.norm(vec[im0])/np.linalg.norm(vec) < 0.5
keep=[j for j in range(len(mu)) if abs(mu[j])>rho and physical(V[:,j]) and abs(mu[j]-1)>1e-6]
# match left vectors to right eigenvalues (E^T has the same spectrum)
kl=[int(np.argmin(abs(muT-mu[j]))) for j in keep]
Vr=V[:,keep]; Wl=W[:,kl]; lam=mu[keep]
phase=[j for j in range(len(mu)) if abs(mu[j]-1)<1e-6]
Vp=V[:,phase]; Wp=W[:,[int(np.argmin(abs(muT-mu[j]))) for j in phase]]
VV=np.c_[Vr,Vp]
# 795: E is real, so an unpaired complex mode's partner is the conjugate vector (right and left)
_add=[i for i,j in enumerate(keep) if abs(mu[j].imag)>1e-9 and not any(abs(mu[i2]-np.conj(mu[j]))<1e-8 for i2 in keep)]
# 795: unique left matching (duplicates for the mu=1 pair made W^T V singular)
_used=set(); _kk=[]
for _m in np.r_[lam,mu[phase]]:
  _o=[int(i) for i in np.argsort(abs(muT-_m)) if int(i) not in _used]; _used.add(_o[0]); _kk.append(_o[0])
WW=W[:,_kk]
if _add:
  VV=np.c_[VV,np.conj(Vr[:,_add])]; WW=np.c_[WW,np.conj(WW[:,_add])]; print('added conjugates of',np.round(lam[_add],4),flush=True)
# 795: left eigvecs satisfy E^T w = mu w, so biorthogonality is w^T v (no conjugate). Default fixed.
if os.environ.get('CONJBUG')=='1': WW=WW.conj()
Gm=np.linalg.inv(WW.T@VV); print('|Gm| = %.3e  cond(W^T V) = %.3e'%(np.linalg.norm(Gm,2),np.linalg.cond(WW.T@VV)),flush=True)
print('deflated (|mu|>%.2f, physical, non-phase):'%rho, np.array2string(abs(lam),precision=4), ' + phase block', len(phase), flush=True)
# 748: spectral projectors are ill-conditioned here (eigenvalue condition 1e3-3e4, |w^T v| ~ 3e-5..9e-3), so use the ORTHOGONAL
# projector onto the right invariant subspace (Schur form): P = U U^T, U orthonormal real basis of span(Re V, Im V) for the deflated set.
if os.environ.get('ORTHO','1')=='1':
  B=np.c_[VV.real,VV.imag]; U_,sv,_=np.linalg.svd(B,full_matrices=False); U=U_[:,sv>1e-8*sv[0]]
  for j in range(U.shape[1]): U[im0,j]=0; U[bdz,j]=0
  U,_=np.linalg.qr(U); print('orthonormal deflation basis dim',U.shape[1],flush=True)
  def Pi(x): return U@(U.T@x)
  PiT=Pi
else:
  def Pi(x):  return np.real(VV@(Gm@(WW.T@x)))
  def PiT(x): return np.real(WW@(Gm.T@(VV.T@x)))
def Q(x):  return Rp(x-Pi(x))
def QT(x): x=Rp(x); return x-PiT(x)
def EQn(x,k):
  for _ in range(k): x=F.Emv(Q(x))
  return x
def EQnT(x,k):
  for _ in range(k): x=QT(F.EmvT(x))
  return x
def top_sv(fwd,adj,tag,ncv=12):
  t0=time.time(); op=LinearOperator((n,n),matvec=lambda x: adj(fwd(x)),dtype=float)
  s=np.sqrt(eigsh(op,k=1,which='LA',ncv=ncv,tol=1e-3,maxiter=30)[0][0]); print('%s = %.4f  (%.0fs)'%(tag,s,time.time()-t0),flush=True); return s
if __name__=='__main__':
  F.DC.tables(F.NT,F.NT)
  what=os.environ.get('WHAT','Z1')
  if what=='Z1': top_sv(lambda x: Q(EQn(x,N)), lambda x: EQnT(QT(x),N), '||(EQ)^%d Q||'%N)
  if what=='SN':
    for k in [int(a) for a in os.environ.get('KS','1,2,4').split(',')]: top_sv(lambda x: EQn(x,k), lambda x: EQnT(x,k), '||(EQ)^%d||'%k)

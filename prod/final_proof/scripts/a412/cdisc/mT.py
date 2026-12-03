# 735: m~(s) = ||U~(T,s)||_{E->E} exactly (disc only, zero tables, production SDC) by Lanczos on P^T S^* G S P x = lam P^T G P x,
#      using the discrete adjoint disc_stepT (727).  E = sum_m w_m a^H Mb_m a (disc_norms), w = 1 (m=0), 2 (m>0).
import numpy as np, os, sys, ctypes as C, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc, P
from scipy.sparse.linalg import LinearOperator, eigsh
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST,KB=h[0],h[2]+1,h[7],h[9]; ny=nb*NM
D=LDisc(f,dict(CVEC=cv) if os.environ.get('NOOSE') else dict(CVEC=cv,OSEEN='48')); D._step_api(); D.tables(NST+1,NST+1); L=D.L; L.disc_stepT.argtypes=[C.c_long,P,P]
CVf=open(cv,'rb'); PIV=np.fromfile(CVf,np.int64,NM); SV=np.fromfile(CVf,np.float64,NM*nb).reshape(NM,nb)
# mass matrices: read from c48U.bin export (dense Ms per m) -- same as libdisc reads; offset as in disc_init
d=np.memmap(f,np.float64,'r'); M_,ND=h[5],h[8]; o=10+3+M_+3*M_*M_+ND; nq=h[1]; o+=nq+4*nq*nb+nb*nq; o+= NM  # CID (longs, same width)
Ms=[]; 
for m in range(NM): Ms.append(np.array(d[o+(nb*nb if os.environ.get('NORM')=='V' else 0):o+nb*nb+(nb*nb if os.environ.get('NORM')=='V' else 0)]).reshape(nb,nb)); o+=2*nb*nb
# P_m: R^{nb-1} -> R^nb, insert pivot = sv . x (fill)
v0p=np.fromfile(open(cv,'rb'),np.float64)[NM+2*NM*nb]
if os.environ.get('ADDKE'):
  for m in range(1,NM): Ms[m]=Ms[m].copy(); Ms[m][PIV[m],PIV[m]]+=float(os.environ['ADDKE'])*m*v0p**2
if os.environ.get('NORM')=='V':
  o2=10+3+M_+3*M_*M_+ND+nq+4*nq*nb+nb*nq+NM
  for m in range(NM): Ms[m]=Ms[m]+1e-6*np.array(d[o2+2*m*nb*nb:o2+2*m*nb*nb+nb*nb]).reshape(nb,nb)
if os.environ.get('NORM')=='W':   # 740: vorticity L^2 (enstrophy) Gram from the exported quadrature
  _o=10+3+M_+3*M_*M_+ND; _ri=np.array(d[_o:_o+nq]); _o+=nq; _Bd=[np.array(d[_o+k*nq*nb:_o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(4)]; _wq=np.load('/tmp/quadw.npy')
  for m in range(NM):
    Om=-(_Bd[2]+_ri[:,None]*_Bd[1]-(m*m)*(_ri**2)[:,None]*_Bd[0]); w_=1.0 if m==0 else 2.0
    Ms[m]=w_*(Om.T@(_wq[:,None]*Om))+1e-10*Ms[m]
Pm=[]; Nf=[]
for m in range(NM):
  p=PIV[m]; idx=np.r_[0:p,p+1:nb]; Pmat=np.zeros((nb,nb-1)); Pmat[idx,np.arange(nb-1)]=1; Pmat[p,:]=SV[m][idx]+SV[m][p]*0
  w=1.0 if m==0 else 2.0; G=w*0.5*(Ms[m]+Ms[m].T); Pm.append(Pmat); Nf.append(np.linalg.cholesky(Pmat.T@G@Pmat)); Ms[m]=G
nr=NM*(nb-1)
def Pf(xr):   # real (2*nr) -> complex (nb,NM)
  x=xr[:nr]+1j*xr[nr:]; X=x.reshape(NM,nb-1); return np.stack([Pm[m]@X[m] for m in range(NM)],1)
def PfT(Y):   # complex (nb,NM) -> real 2nr
  Z=np.stack([Pm[m].T@Y[:,m] for m in range(NM)]).ravel(); return np.r_[Z.real,Z.imag]
def Gm(Y): return np.stack([Ms[m]@Y[:,m] for m in range(NM)],1)
def Ninv(zr):
  z=(zr[:nr]+1j*zr[nr:]).reshape(NM,nb-1); out=np.stack([np.linalg.solve(Nf[m].T,np.linalg.solve(Nf[m],z[m])) for m in range(NM)]).ravel(); return np.r_[out.real,out.imag]
def check_fill():   # P x must equal fill(P x)
  x=np.random.default_rng(0).standard_normal(2*nr); Y=Pf(x); Z=Y.copy()
  for m in range(NM): Z[PIV[m],m]=SV[m]@Z[:,m]
  return np.abs(Z-Y).max()
s0=int(sys.argv[1]) if len(sys.argv)>1 else 0; nst=int(sys.argv[2]) if len(sys.argv)>2 else NST
def fwd(Y):
  D.begin(Y); D.set(Y)
  for st in range(s0,s0+nst): D.step(st)
  return D.get()
def adj(Y):
  r=np.ascontiguousarray(Y.real.ravel()); i=np.ascontiguousarray(Y.imag.ravel())
  for st in range(s0+nst-1,s0-1,-1): L.disc_stepT(st,r.ctypes.data_as(P),i.ctypes.data_as(P))
  return (r+1j*i).reshape(nb,NM)
cnt=[0]; t0=time.time()
def Aop(xr):
  cnt[0]+=1; Y=Pf(xr); Z=fwd(Y); R=PfT(adj(Gm(Z)))
  if cnt[0]%3==0: print('  matvec %d  %.0fs'%(cnt[0],time.time()-t0),flush=True)
  return Ninv(R)
print('fill consistency %.1e; dims real %d'%(check_fill(),2*nr),flush=True)
# generalized symmetric problem A x = lam N x with A = P^T S^* G S P; use eigsh on N^{-1}A (self-adjoint in N-inner product) via M=N form
Nop=lambda xr: (lambda z: np.r_[z.real,z.imag])(np.stack([ (Pm[m].T@Ms[m]@Pm[m])@ ( (xr[:nr]+1j*xr[nr:]).reshape(NM,nb-1)[m]) for m in range(NM)]).ravel())
Afull=LinearOperator((2*nr,2*nr),matvec=lambda x: PfT(adj(Gm(fwd(Pf(x))))),dtype=float)
Nl=LinearOperator((2*nr,2*nr),matvec=Nop,dtype=float); Ni=LinearOperator((2*nr,2*nr),matvec=Ninv,dtype=float)
vals=eigsh(Afull,k=2,M=Nl,Minv=Ni,which='LA',tol=1e-6,ncv=12)[0]
print('s0=%d nst=%d  top sing. values of U~ in E: %s   (%.0fs)'%(s0,nst,np.sqrt(np.sort(vals)[::-1]),time.time()-t0),flush=True)
if os.environ.get('DIAG'):
  vals,vecs=eigsh(Afull,k=1,M=Nl,Minv=Ni,which='LA',tol=1e-6,ncv=12); Y=Pf(vecs[:,0]); Z=fwd(Y)
  Ei=np.array([np.real(np.vdot(Y[:,m],Ms[m]@Y[:,m])) for m in range(NM)]); Eo=np.array([np.real(np.vdot(Z[:,m],Ms[m]@Z[:,m])) for m in range(NM)])
  print('gain^2 %.2f; input E by m (top):'%(Eo.sum()/Ei.sum()), [(m,round(Ei[m]/Ei.sum(),3)) for m in np.argsort(Ei)[::-1][:5]])
  print('output E by m (top):', [(m,round(Eo[m]/Eo.sum(),3)) for m in np.argsort(Eo)[::-1][:5]])
  ai=np.abs(Y).sum(1); ao=np.abs(Z).sum(1); print('input coeff mass top dofs',np.argsort(ai)[::-1][:8],' output',np.argsort(ao)[::-1][:8]); np.save('/tmp/mTvec.npy',Y)

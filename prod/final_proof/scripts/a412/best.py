# 794: power estimate of b = ||(I-M)^{-1}||_D, M = D QE D^-1 (NK norm), via Neumann solves forward and adjoint.
import os, numpy as np, time; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
def neu(op,x,tol=2e-3,kmax=70):
  y=x.copy(); t=x.copy()
  for k in range(1,kmax):
    t=op(t); y+=t; nt=np.linalg.norm(t)
    if k%5==0: print('    k %d |t| %.2e |y| %.3e'%(k,nt,np.linalg.norm(y)),flush=True)
    if nt<tol*np.linalg.norm(y) and k>10: break
  return y
ck=os.environ.get('CK','/tmp/best_x.npy')
if os.environ.get('RANGEQ')=='1':
  # 795b: range(Q) in D-coords = {u : WW^T D^-1 u = 0, Rp-admissible}; orthogonal projector Pp onto it (norm 1)
  _L=np.c_[np.real(np.stack([DiT(K_.WW[:,i]) for i in range(K_.WW.shape[1])],1)),np.imag(np.stack([DiT(K_.WW[:,i]) for i in range(K_.WW.shape[1])],1))]
  _ex=np.zeros(K_.n,bool); _ex[K_.im0]=True; _ex[K_.bdz]=True
  _L[_ex]=0; _Lq=np.linalg.qr(_L[:,np.linalg.svd(_L,compute_uv=False)>1e-10*np.linalg.norm(_L)])[0]
  def Pp(u): u=u.copy(); u[_ex]=0; return u-_Lq@(_Lq.T@u)
  _neu0=neu; neu=lambda op,v: Pp(_neu0(op,Pp(v)))
  print('RANGEQ: constraints',_Lq.shape[1],flush=True)
if os.environ.get('PROJ')=='1':
  _V=np.load('/tmp/floqc_vecs.npy'); _mu=np.load('/tmp/floqc_vals.npy'); _muT=np.load('/tmp/floqcT_vals.npy'); _W=np.load('/tmp/floqcT_vecs.npy')
  _j=np.argmin(abs(_mu-0.9574)); _k=np.argmin(abs(_muT-_mu[_j]))
  pv=np.real(Dm(_V[:,_j])); pw=np.real(DiT(_W[:,_k])); pd=pw@pv
  P=lambda u: u-pv*(pw@u)/pd; PT=lambda u: u-pw*(pv@u)/pd
  M0,MT0=M,MT; M=lambda u: P(M0(P(u))); MT=lambda u: PT(MT0(PT(u)))
  print('phase-projected (spectral complement), 1/cos g = %.0f'%(np.linalg.norm(pv)*np.linalg.norm(pw)/abs(pd)),flush=True)
if os.path.exists(ck): x=np.load(ck); print('resume',flush=True)
else:
  V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy')
  x=np.zeros(K_.n)
  for target in (0.792+0.099j,0.584-0.569j,-0.738+0.625j):
    j=np.argmin(abs(mu-target)); x+=Dm(K_.Q(np.real(V[:,j])))/np.linalg.norm(Dm(K_.Q(np.real(V[:,j]))))
x=P(x) if os.environ.get('PROJ')=='1' else x
if os.environ.get('YONLY')=='1':
  PY=lambda u: np.concatenate([u[:2*F.nY],0*u[2*F.nY:]])
  if not os.path.exists(ck): x=np.load(os.environ['YSEED'])
  _neu=neu; neu=lambda op,v: PY(_neu(op,PY(v)))
  x=PY(x); print('Y-only: b_Psi = ||[(I-M)^-1]_YY|| (Schur complement)',flush=True)
x/=np.linalg.norm(x); t0=time.time()
for it in range(int(os.environ.get('NIT','5'))):
  y=neu(M,x); b_lo=np.linalg.norm(y); print('it %d forward ||A x|| = %.3f  (%.0fs)'%(it,b_lo,time.time()-t0),flush=True)
  z=neu(MT,y/np.linalg.norm(y)); est=np.sqrt(np.linalg.norm(z)*b_lo)
  print('it %d  b >= %.3f   power est sqrt(|A^T A x|) %.3f  (%.0fs)'%(it,b_lo,est,time.time()-t0),flush=True)
  x=z/np.linalg.norm(z); np.save(ck,x)
  if os.environ.get('RENQ')=='1': x=Dm(K_.Q(Di(x))); print('    |Qx| %.3f'%np.linalg.norm(x),flush=True); x/=np.linalg.norm(x)
  if os.environ.get('PROJ')=='1': print('    |P x| = %.1f'%np.linalg.norm(P(x)),flush=True); x=P(x); x/=np.linalg.norm(x)

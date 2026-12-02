import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, os, sys, time
exec(open('/tmp/strip_op.py').read())
Om_,K_,Nd=np.load('/tmp/mono_meta.npy'); Nd=int(Nd.real)
Md=sp.load_npz('/tmp/mono_M.npz').tocsr(); Ad={q:sp.load_npz('/tmp/mono_A%d.npz'%q).tocsr() for q in range(-K,K+1)}
C3=np.load('/tmp/cpl4.npz'); S=C3['S']; Ein=sp.csr_matrix(C3['Ein']); hard=C3['hard']; n=43; mv=np.arange(-80,81)
Ns=N; NZ=Nd+2*Ns
inflow=np.zeros(nx*ny,bool); inflow[hard]=True; inflow=inflow.reshape(nx,ny); side=np.zeros((nx,ny),bool); side[:,0]=side[:,-1]=True; side[inflow]=False
inflow=inflow.ravel(); side=side.ravel(); pb=np.zeros((nx,ny),bool); pb[0,:]=pb[-1,:]=pb[:,0]=pb[:,-1]=True; pb=pb.ravel()
interior=~(inflow|side)
rowA=np.array([(im)*n+16 for im,m in enumerate(mv) if m!=0])
C_dw=sp.lil_matrix((Nd,Ns),dtype=complex); 
for im,m in enumerate(mv):
  if m!=0: C_dw[im*n+19,:]=-S[im,:]
_cb=np.load('/tmp/rowB_Cw.npy')
for im in range(len(mv)): C_dw[im*n+20,:]=_cb[im]
C_dw=C_dw.tocsr()
Iw=sp.identity(Ns,format='csr')
_bc=C3; HB=sp.lil_matrix((Ns,Nd),dtype=complex); HB[_bc['ib'],:]=_bc['H']; HB=HB.tocsr(); GBW=sp.lil_matrix((Ns,Ns),dtype=complex); GBW[_bc['ib'],:]=_bc['Gb']; GBW=GBW.tocsr()
def Abig(t,qs=None):
  e={q:(np.exp(1j*q*Om*t) if (qs is None or q in qs) else 0.0) for q in range(-K,K+1)}
  A_d=sum(Ad[q]*e[q] for q in Ad)
  Aw=sum(OPS[q][0]*e[q] for q in OPS)-nu*Lap
  Ap=sum((sp.diags(OPS[q][1])@Dy-sp.diags(OPS[q][2])@Dx)*e[q] for q in OPS)
  Dw=sp.diags(interior.astype(float)); Db=sp.diags((~interior).astype(float))
  Aw=Dw@Aw+Db@Iw; Ap=Dw@Ap
  Ein_full=sp.lil_matrix((Ns,Nd),dtype=complex); Ein_full[np.where(inflow)[0],:]=-Ein; 
  Dp=sp.diags((~pb).astype(float)); Pp=Dp@Lap+sp.diags(pb.astype(float)); Pw=(Dp-GBW).tocsr()
  return sp.bmat([[A_d,C_dw,None],[Ein_full.tocsr(),Aw,Ap],[-HB,Pw,Pp]],format='csc')
Mbig=sp.block_diag([Md,sp.diags(interior.astype(float)),sp.csr_matrix((Ns,Ns))],format='csr')
diff=np.asarray(abs(Mbig).sum(1)).ravel()>0; alg=~diff
NT=int(os.environ.get('NT','128')); h=2*np.pi/Om/NT; NP=int(os.environ.get('NP','5')); nb=int(os.environ.get('NB','8'))
A0m=Abig(0.0,{0}); ia=np.where(alg)[0]
L=(Mbig+0.5*h*A0m).tolil(); L[ia,:]=A0m.tolil()[ia,:]; F=spl.splu(L.tocsc()); Ma=(Mbig-0.5*h*A0m).tocsr()
rng=np.random.default_rng(3); X=np.zeros((NZ,nb),complex); X[diff]=rng.standard_normal((diff.sum(),nb)); Xs=[X.copy()]
if os.environ.get('RES'): Xs=list(np.load('/tmp/cplI_X.npy')); X=Xs[-1].copy()
t=0.0; Ep=None; t0=time.time()
for p in range(len(Xs)-1,NP):
  for n in range(NT):
    En=Abig(t)@X-A0m@X; En[alg]=0; Ee=En if Ep is None else 1.5*En-0.5*Ep
    R=Ma@X-h*Ee; R[alg]=0; X=F.solve(R); Ep=En; t+=h
  Xs.append(X.copy()); np.save('/tmp/cplI_X.npy',np.array(Xs)); print('period',p+1,'%.0fs'%(time.time()-t0),flush=True)

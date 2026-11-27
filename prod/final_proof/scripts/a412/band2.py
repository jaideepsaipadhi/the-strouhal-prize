# 544: adaptive band S = (radial cubic B-splines on adaptive knots, LSQ into gal basis) x (periodic Gaussian bumps in theta), on N u W.
# Check: lambda_min of q(y) = nu y*Ay - y*Wy over y G-orthogonal to S (LOBPCG with constraints). Need lambda_min >= 0.
import numpy as np, scipy.sparse.linalg as spla, scipy.interpolate as si, sys, time
import os
f=os.environ.get('BFILE','/tmp/y048M.bin'); h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND))//8; ri=np.array(d[o:o+nq]); o+=nq
B0=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=nq*nb; B1=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=3*nq*nb
Pw=np.array(d[o:o+nb*nq]).reshape(nb,nq); o+=nb*nq+NM
rq=1/ri; S2=nb*nb; Ms=np.zeros((NM,nb,nb)); As=np.zeros((NM,nb,nb))
for m in range(NM): Ms[m]=np.array(d[o:o+S2]).reshape(nb,nb); As[m]=np.array(d[o+S2:o+2*S2]).reshape(nb,nb); o+=2*S2
wq=np.array([Pw[np.argmax(abs(B0[q])),q]/B0[q,np.argmax(abs(B0[q]))] for q in range(nq)])
rho0=float(sys.argv[1]); cov=float(sys.argv[2]); nu=0.04; RN=10.0; YW=8.0; NT=512
cm=np.ones(NM)*2; cm[0]=1; mv=np.arange(NM)
g=np.load('/tmp/gradU.npz'); gr,gth,G=g['r'],g['th'],g['G']
th=2*np.pi*np.arange(NT)/NT
ip=si.RegularGridInterpolator((gr,np.r_[gth,2*np.pi]),np.c_[G,G[:,:1]],bounds_error=False,fill_value=None)
R,TH=np.meshgrid(np.clip(rq,gr[0],gr[-1]),th,indexing='ij'); e=ip(np.stack([R,TH],-1))/2
X=R*np.cos(TH); Y=R*np.sin(TH); inNW=(R<=RN)|((X>=0)&(abs(Y)<=YW)); wpot=np.where(inNW,e+rho0,0.0)
import os
if os.environ.get('ENV'):   # 545: envelope w (max over cell) for the bump spacing; wpot (the form) stays the point value
  Ev=np.load(os.environ['ENV']); ipE=si.RegularGridInterpolator((gr,np.r_[gth,2*np.pi]),np.c_[Ev,Ev[:,:1]],bounds_error=False,fill_value=None)
  wdes=np.where(inNW,np.maximum(ipE(np.stack([R,TH],-1)),wpot),0.0)
else: wdes=wpot
kap=np.sqrt(2*wdes/nu)
# ---- operators on y (nb, NM) complex; real field u = sum_m c_m Re(C_m e^{im th})
def Gop(y): return 2*np.pi*cm[None,:]*np.einsum('mij,jm->im',Ms,y)
def Aop(y): return 2*np.pi*cm[None,:]*np.einsum('mij,jm->im',As,y)
def topx(C): return np.fft.irfft(np.pad(C,((0,0),(0,NT//2+1-NM))),n=NT,axis=1)*NT   # = C0 + 2 Re sum C_m e^{im th}
def vel(y):
  return topx(1j*mv[None,:]*(B0@y)*ri[:,None]), topx(-(B1@y))
def Wop(y):
  ur,ut=vel(y); ah=np.fft.rfft(wpot*ur,axis=1)[:,:NM]/NT; bh=np.fft.rfft(wpot*ut,axis=1)[:,:NM]/NT
  dq=wq[:,None]*2*np.pi*cm[None,:]
  return B0.T@(dq*(-1j*mv[None,:]*ri[:,None])*ah) + B1.T@(dq*(-1)*bh)
def wform(y):
  ur,ut=vel(y); return (wq[:,None]*(2*np.pi/NT)*wpot*(ur**2+ut**2)).sum()
def gform(y):
  ur,ut=vel(y); return (wq[:,None]*(2*np.pi/NT)*(ur**2+ut**2)).sum()
if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='test':
  rng=np.random.default_rng(0); y=(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)))*np.exp(-mv/10)[None,:]; y[:,0]=y[:,0].real
  print('G: coef %.6e phys %.6e'%(np.real(np.vdot(y,Gop(y))),gform(y)))
  print('W: coef %.6e phys %.6e'%(np.real(np.vdot(y,Wop(y))),wform(y)))
def build_band():
  kr=kap.max(1)   # per quad radius, max over theta in N u W
  ikr=si.interp1d(rq,kr,bounds_error=False,fill_value=(kr[np.argmin(rq)],0.0))
  # radial knots: from r=1, spacing pi/(cov*kappa_r), only where kappa_r>0
  knots=[1.0]; r=1.0
  while r<rq.max():
    k=max(ikr(r),1e-9); dr=np.pi/(cov*k)
    if k<1e-6: break
    r+=min(dr,4.0); knots.append(r)
  knots=np.array(knots); nk=len(knots)
  cols=[]
  Wfit=np.sqrt(wq)[:,None]*B0; Q,Rr=np.linalg.qr(Wfit)
  for i in range(1,nk-1):
    a,c,b=knots[i-1],knots[i],knots[i+1]
    prof=np.where(rq<c,np.clip((rq-a)/(c-a),0,1),np.clip((b-rq)/(b-c),0,1))**3*0+np.clip(1-np.abs(rq-c)/np.where(rq<c,c-a,b-c),0,1)**2*(3-2*np.clip(1-np.abs(rq-c)/np.where(rq<c,c-a,b-c),0,1))
    coef=np.linalg.solve(Rr,Q.T@(np.sqrt(wq)*prof))   # LSQ radial profile in gal basis
    qi=np.argmin(abs(rq-c)); krow=kap[qi]
    if krow.max()==0: continue
    t=0.0
    while t<2*np.pi-1e-12:
      kk=krow[int(t/(2*np.pi)*NT)%NT]
      if kk>0:
        dt=np.pi/(cov*kk*c); sg=0.6*dt
        Cm=np.exp(-0.5*(mv*sg)**2)*np.exp(-1j*mv*t)/cm; cols.append(np.outer(coef,Cm)); t+=dt
      else: t+=2*np.pi/NT
  return knots,cols
if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='band':
  t0=time.time(); knots,cols=build_band(); print('knots',len(knots),'band dim',len(cols),'%.0fs'%(time.time()-t0),flush=True)
  print('first knots',np.round(knots[:12],3),'last',np.round(knots[-5:],2))
if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='check':
  import scipy.sparse as sp
  knots,cols=build_band(); ns=len(cols); n=nb*NM; print('band dim',ns,flush=True)
  for c in cols: c[abs(c)<1e-10*abs(c).max()]=0
  S=sp.csc_matrix(np.array([c.ravel() for c in cols]).T) if ns<2500 else sp.hstack([sp.csc_matrix(c.ravel()[:,None]) for c in cols]).tocsc()
  print('S nnz %.2e'%S.nnz,flush=True)
  sh=lambda x: x.reshape(nb,NM)
  GS=np.column_stack([Gop(sh(S[:,j].toarray().ravel())).ravel() for j in range(ns)]); C=(S.conj().T@GS); Cf=np.linalg.cholesky((C+C.conj().T)/2)
  def P(x):  # x (n,k)
    c=np.linalg.solve(Cf.conj().T,np.linalg.solve(Cf,GS.conj().T@x)); return x-S@c
  def Kx(x):
    x=P(x); out=np.column_stack([ (nu*Aop(sh(x[:,i]))-Wop(sh(x[:,i]))).ravel() for i in range(x.shape[1])]); return P_adj(out)
  def P_adj(z):  # P^H z = z - G S C^-1 S^H z
    c=np.linalg.solve(Cf.conj().T,np.linalg.solve(Cf,S.conj().T@z)); return z-GS@c
  Gx=lambda x: np.column_stack([Gop(sh(x[:,i])).ravel() for i in range(x.shape[1])])
  Ko=spla.LinearOperator((n,n),matvec=lambda v:Kx(v.reshape(-1,1)).ravel(),matmat=Kx,dtype=complex)
  Go=spla.LinearOperator((n,n),matvec=lambda v:Gx(v.reshape(-1,1)).ravel(),matmat=Gx,dtype=complex)
  Tinv=np.linalg.inv(2*np.pi*cm[:,None,None]*(nu*As+Ms))
  Tx=lambda x: np.column_stack([P(np.einsum('mij,jm->im',Tinv,sh(x[:,i])).ravel().reshape(-1,1)).ravel() for i in range(x.shape[1])])
  To=spla.LinearOperator((n,n),matvec=lambda v:Tx(v.reshape(-1,1)).ravel(),matmat=Tx,dtype=complex)
  rng=np.random.default_rng(1); X0=P((rng.standard_normal((n,12))+1j*rng.standard_normal((n,12)))*np.tile(np.exp(-mv/20),nb)[:,None])
  t0=time.time(); w,V=spla.lobpcg(Ko,X0,B=Go,M=To,largest=False,maxiter=int(sys.argv[4]) if len(sys.argv)>4 else 150,tol=1e-6,verbosityLevel=0)
  print('smallest eigenvalues of q on band complement (need >= 0):',np.round(np.sort(w),4),'%.0fs'%(time.time()-t0))
  np.save('/tmp/band_vecs.npy',V)
def band_meta(cov_):
  # recompute placement metadata (center r, theta, radial half-width, angular sigma) consistent with build_band
  kr=kap.max(1); ikr=si.interp1d(rq,kr,bounds_error=False,fill_value=(kr[np.argmin(rq)],0.0))
  knots=[1.0]; r=1.0
  while r<rq.max():
    k=max(ikr(r),1e-9)
    if k<1e-6: break
    r+=min(np.pi/(cov_*k),4.0); knots.append(r)
  meta=[]
  for i in range(1,len(knots)-1):
    a,c,b=knots[i-1],knots[i],knots[i+1]; qi=np.argmin(abs(rq-c)); krow=kap[qi]
    if krow.max()==0: continue
    t=0.0
    while t<2*np.pi-1e-12:
      kk=krow[int(t/(2*np.pi)*NT)%NT]
      if kk>0: dt=np.pi/(cov_*kk*c); meta.append((c,t,max(c-a,b-c),0.6*dt)); t+=dt
      else: t+=2*np.pi/NT
  return np.array(meta)
if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='colour':
  mt=band_meta(cov); n=len(mt); print('band',n)
  xc=mt[:,0]*np.cos(mt[:,1]); yc=mt[:,0]*np.sin(mt[:,1])
  for dt_ in (0.1,0.25):
    rf=6*np.sqrt(nu*dt_)+1.0*dt_   # transport |U|<=1 (fine near wall where U small)
    rad=np.maximum(mt[:,2],3*mt[:,3]*mt[:,0])+rf
    D=np.hypot(xc[:,None]-xc[None,:],yc[:,None]-yc[None,:]); conf=D<(rad[:,None]+rad[None,:])
    order=np.argsort(-conf.sum(1)); col=-np.ones(n,int)
    for i in order:
      used=set(col[conf[i]&(col>=0)]); c=0
      while c in used: c+=1
      col[i]=c
    print('dt %.2f footprint %.2f: colours %d (max degree %d)'%(dt_,rf,col.max()+1,conf.sum(1).max()))

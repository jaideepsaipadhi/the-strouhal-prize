# 625: certified lower bound on sigma_min of scaled block operator B_w = Dout B Din^{-1}, via LDL^T inertia (splu, no pivoting) on real embedding of B_w^* B_w - s^2 I
import numpy as np, sys, os, time
exec(open('tneum.py').read().split("rng=np.random")[0])
gi=float(os.environ.get('GI','1.0')); go=float(os.environ.get('GO','1.0')); g=gi
if os.environ.get('PSIPHYS'):   # 730: stream function in physical variables
  _ph=np.exp(1j*kap*Xg).ravel(); Lap=(sp.diags(np.conj(_ph))@(sp.kron(D2g(x),J1)+sp.kron(I1,D2g(y)))@sp.diags(_ph)).tocsc()
B=sp.bmat([[A0,Cy],[sp.identity(N),Lap]],format='csc')
Dout=sp.diags(np.r_[Wt,go*Wt]); Din_inv=sp.diags(np.r_[Wi,Wi/gi])
Bw=(Dout@B@Din_inv).tocsc()
# estimate sigma_min by inverse power on Bw^* Bw
F=spl.splu(Bw); Fh=spl.splu(Bw.conj().T.tocsc())
rng=np.random.default_rng(0); v=rng.standard_normal(2*N)+0j; v/=np.linalg.norm(v)
for it in range(12): u=Fh.solve(F.solve(v)); lam=np.linalg.norm(u); v=u/lam
smin=1/np.sqrt(lam); print('gi=%g go=%g  sigma_min(B_w) ~ %.5f  -> ||B_w^-1|| ~ %.1f'%(gi,go,smin,1/smin),flush=True)
if os.environ.get('CERT'):
  import gc; del F,Fh,FA,FAh,FL0; gc.collect()
  eps=2**-53; cn=float(os.environ.get('CN','6e-11'))
  H0=(Bw.conj().T@Bw).tocsc(); del Bw,B; gc.collect(); dimr=2*H0.shape[0]; assert (dimr+2)*eps<=cn
  def negs(s):
    H=(H0-sp.diags(s*s+cn*np.abs(H0.diagonal().real-s*s))).tocsc()
    H2=sp.bmat([[H.real,-H.imag],[H.imag,H.real]],format='csc'); del H
    lu=spl.splu(H2,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.0,options=dict(SymmetricMode=True))
    d=lu.U.diagonal(); mm=(lu.perm_r!=lu.perm_c).sum(); del lu,H2; gc.collect()
    return int((d<=0).sum()),int(mm)
  s=float(os.environ['CERT'])*smin; best=None
  if os.environ.get('LO'): lo,hi=1/float(os.environ['HI_INV']),1/float(os.environ['LO_INV'])
  else: lo,hi=None,None
  if lo is None:
    for it in range(6):
      n,mm=negs(s); print('  s=%.5f (1/s=%.1f): neg %d'%(s,1/s,n),flush=True)
      if n==0 and mm==0: best=s; lo=s; hi=s/0.7; break
      s*=0.7
  for it in range(int(os.environ.get('NBIS','3'))):
    m=0.5*(lo+hi); n,mm=negs(m); print('  bisect s=%.5f (1/s=%.1f): neg %d'%(m,1/m,n),flush=True)
    if n==0 and mm==0: lo=m
    else: hi=m
  n,mm=negs(lo); best=lo if (n==0 and mm==0) else None
  print('  verify lo s=%.5f: neg %d'%(lo,n))
  print('RESULT k=%d: %s'%(k,('CERTIFIED ||L^-1|| <= %.1f'%(1/best)) if best else 'not certified'))

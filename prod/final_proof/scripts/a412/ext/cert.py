# 625: certified lower bound on sigma_min of scaled block operator B_w = Dout B Din^{-1}, via LDL^T inertia (splu, no pivoting) on real embedding of B_w^* B_w - s^2 I
import numpy as np, sys, os, time
exec(open('tneum.py').read().split("rng=np.random")[0])
gi=float(os.environ.get('GI','1.0')); go=float(os.environ.get('GO','1.0')); g=gi
B=sp.bmat([[A0,Cy],[sp.identity(N),Lap]],format='csc')
Dout=sp.diags(np.r_[Wt,go*Wt]); Din_inv=sp.diags(np.r_[Wi,Wi/gi])
Bw=(Dout@B@Din_inv).tocsc()
# estimate sigma_min by inverse power on Bw^* Bw
F=spl.splu(Bw); Fh=spl.splu(Bw.conj().T.tocsc())
rng=np.random.default_rng(0); v=rng.standard_normal(2*N)+0j; v/=np.linalg.norm(v)
for it in range(12): u=Fh.solve(F.solve(v)); lam=np.linalg.norm(u); v=u/lam
smin=1/np.sqrt(lam); print('gi=%g go=%g  sigma_min(B_w) ~ %.5f  -> ||B_w^-1|| ~ %.1f'%(gi,go,smin,1/smin),flush=True)
if os.environ.get('CERT'):
  s=float(os.environ['CERT'])*smin
  H=(Bw.conj().T@Bw).tocsc()-s*s*sp.identity(2*N,format='csc')
  Hr=sp.bmat([[H.real,-H.imag],[H.imag,H.real]],format='csc')
  t=time.time(); lu=spl.splu(Hr,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.0,options=dict(SymmetricMode=True))
  dU=lu.U.diagonal(); npiv=(lu.perm_r!=lu.perm_c).sum()
  print('inertia test at s=%.5f (1/s=%.1f): min pivot %.3e, negative pivots %d, row/col perm mismatch %d, %.0fs'%(s,1/s,dU.min(),(dU<=0).sum(),npiv,time.time()-t))
if os.environ.get('CERT'):
  Lf=lu.L.tocsc(); colcnt=np.diff(Lf.indptr).max(); dmax=Hr.diagonal().max(); eps=2**-53
  c=(colcnt+2)*eps*dmax; margin=smin**2-s*s
  print('Rump: max col count %d, max diag H %.3e, c=%.3e, margin sigma^2-s^2=%.3e  -> %s'%(colcnt,dmax,c,margin,'OK' if c<margin else 'FAIL'))
  del lu,Lf,F,Fh,FA,FAh,FL0; import gc; gc.collect()
  Dg=Hr.diagonal(); cn=(colcnt+2)*eps*1.01
  H2=(Hr-sp.diags(cn*np.abs(Dg))).tocsc()
  lu2=spl.splu(H2,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.0,options=dict(SymmetricMode=True))
  d2=lu2.U.diagonal(); print('scaled-Rump test (shift %.2e*diag): min pivot %.3e, negative pivots %d, perm mismatch %d -> %s'%(cn,d2.min(),(d2<=0).sum(),(lu2.perm_r!=lu2.perm_c).sum(),'CERTIFIED sigma_min>=%.5f, ||L^-1||<=%.1f'%(s,1/s) if (d2>0).all() and (lu2.perm_r==lu2.perm_c).all() else 'not certified'))

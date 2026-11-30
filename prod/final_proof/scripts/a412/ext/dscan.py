import numpy as np, os, sys
exec(open('tneum.py').read().split("rng=np.random")[0])
B=sp.bmat([[A0,Cy],[sp.identity(N),Lap]],format='csc')
for gi,go in tuple(tuple(float(t) for t in p.split(':')) for p in os.environ.get('GP','0.03:3,0.05:2,0.03:1,0.05:5').split(',')):
  Bw=(sp.diags(np.r_[Wt,go*Wt])@B@sp.diags(np.r_[Wi,Wi/gi])).tocsc()
  dg=np.asarray(abs(Bw).power(2).sum(0)).ravel()
  F=spl.splu(Bw); Fh=spl.splu(Bw.conj().T.tocsc()); rng=np.random.default_rng(0); v=rng.standard_normal(2*N)+0j; v/=np.linalg.norm(v)
  for it in range(20): u=Fh.solve(F.solve(v)); lam=np.linalg.norm(u); v=u/lam
  sm=1/np.sqrt(lam); print('gi=%g go=%g  ||Bw^-1||~%.1f  diag(H) range %.1e..%.1e  margin(5%%)=%.1e  shift need 6e-11*max=%.1e'%(gi,go,1/sm,dg.min(),dg.max(),sm**2*0.0975,6e-11*dg.max()),flush=True)
  del F,Fh

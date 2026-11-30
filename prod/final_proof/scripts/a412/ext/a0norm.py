import numpy as np, sys
exec(open('tneum.py').read().split("rng=np.random")[0])
A0f=(1j*k*Om*sp.identity(N)+Dx-nu*Lap+sp.diags(sponge.ravel())).tocsc(); Ff=spl.splu(A0f); Ffh=spl.splu(A0f.conj().T.tocsc())
def nrm(F,Fh):
  rng=np.random.default_rng(1); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
  for it in range(15): u=Wt*F.solve(Wi*v); u=Wi*Fh.solve(Wt*u); s=np.sqrt(np.linalg.norm(u)); v=u/np.linalg.norm(u)
  return s
print('k=%d ||A0^-1||_W,L2 wake-transport %.1f   free Oseen %.1f   (1/eps_k=%.0f)'%(k,nrm(FA,FAh),nrm(Ff,Ffh),1/(np.sqrt(12.5**2+1j*k*Om/nu).real-12.5)))

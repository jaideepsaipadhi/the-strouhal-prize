import numpy as np, sys
exec(open('tneum.py').read().split("rng=np.random")[0])
# full coupled operator in (w,psi): [A0, Cy; I, Lap] ; norm of w-response to w-forcing, W-weighted
Z=sp.csr_matrix((N,N)); M=sp.bmat([[A0,Cy],[sp.identity(N),Lap]],format='csc'); FM=spl.splu(M); FMh=spl.splu(M.conj().T.tocsc())
def L(v): s=FM.solve(np.r_[Wi*v,np.zeros(N)]); return Wt*s[:N]
def Lh(v): s=FMh.solve(np.r_[Wt*v,np.zeros(N)]); return Wi*s[:N]
rng=np.random.default_rng(3); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(15): u=Lh(L(v)); s=np.sqrt(np.linalg.norm(u)); v=u/np.linalg.norm(u)
print('k=%d ||L_k^-1||_W,L2 (wake, full coupling) = %.1f'%(k,s))

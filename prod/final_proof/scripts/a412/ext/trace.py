import os
exec(open('tneum.py').read().split("rng=np.random")[0])
FLh=spl.splu(Lap.conj().T.tocsc().astype(complex))
DL=float(os.environ.get('DL','2'))
tr=(Xg.ravel()<=R0+DL)   # trace strip
q=Qw.copy()
M=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
def Op(g):  # weighted forcing -> psi on strip (discrete L2)
  w=Wt*FA.solve(Wi*g); u,_=spl.gmres(M,w,rtol=1e-10,restart=200,maxiter=50); om=Wi*u
  psi=-FL.solve(om); return (q*psi)[tr]
def Oph(z):
  y=np.zeros(N,complex); y[tr]=q[tr]*z; om=-FLh.solve(y); u=Wi*om
  w,_=spl.gmres(Mh,u,rtol=1e-10,restart=200,maxiter=50); return Wi*FAh.solve(Wt*w)
rng=np.random.default_rng(4); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(10): u=Oph(Op(v)); s=np.linalg.norm(u); v=u/s
print('k=%d strip x in [%g,%g]: ||psi_trace|| / ||W f|| ~ %.2f'%(k,R0,R0+DL,np.sqrt(s)))
z=Op(v); print('  |psi| max on strip %.3f, width of strip cells %d'%(np.abs(z/q[tr]).max(),tr.sum()))
